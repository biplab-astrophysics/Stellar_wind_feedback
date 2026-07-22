#include "sink_deposit.h"

PsiCorr Psi(Data *data, Grid *grid, Weights *W, InjRates *R){
    /* Necessary quantities are needed to further go through*/
    double xpp = R->xp[0];
    double ypp = R->xp[1];
    double zpp = R->xp[2];

    double vxp = R->vp[0];
    double vyp = R->vp[1];
    double vzp = R->vp[2];

    /*------------LATER introduce the PARTICLE_LOOP to cover all particles-----------------*/

    /*---------------------*Calculate dp_b for each b-th cell inside the stencil-------------------------*/

    //Call the weight function and define the dpb_cap
    int ns = W->ns;
    double dpb_cap[ns][ns][ns][3];


    double (*wt)[ns][ns] = (double (*)[ns][ns])W->wt;
    double (*vect_wt)[ns][ns][3] = (double (*)[ns][ns][3])W->vect_wt;
    double fh = R->f_host;
    double m_ej = (1.0-fh)*(R->dm_dt)*g_dt; 
    double dE_step = (R->dE_dt)*g_dt;

    if (m_ej <= 1.e-300 || dE_step <= 1.e-300){
        PsiCorr out = {0};
        out.psi = 1.0;                 /* dm = dE = dp_ej = 0 → caller deposits nothing */
        return out;
    }

    for(int nk = 0; nk < ns; nk++){
        for(int nj = 0; nj < ns; nj++){
            for(int ni = 0; ni < ns; ni++){
                double wx = vect_wt[nk][nj][ni][0];
                double wy = vect_wt[nk][nj][ni][1];
                double wz = vect_wt[nk][nj][ni][2];

                double wt_tol = 1.e-20;
                if(wt[nk][nj][ni] <= wt_tol){
                    dpb_cap[nk][nj][ni][0] = 0.0;
                    dpb_cap[nk][nj][ni][1] = 0.0;
                    dpb_cap[nk][nj][ni][2] = 0.0;
                }
                else{
                    dpb_cap[nk][nj][ni][0] = wx/wt[nk][nj][ni];
                    dpb_cap[nk][nj][ni][1] = wy/wt[nk][nj][ni];
                    dpb_cap[nk][nj][ni][2] = wz/wt[nk][nj][ni];
                }
            }
        }
    }
    //Defined the dpb_cap 

    /*----------------------- Define Epsilon here ----------------------------*/
    double dmb[ns][ns][ns];
    double wb_prime[ns][ns][ns];
    double mub[ns][ns][ns];
    
    double dx = grid->dx[IDIR][IBEG];
    double dy = grid->dx[JDIR][JBEG];
    double dz = grid->dx[KDIR][KBEG];
    
    int global_i = floor((xpp-grid->xbeg_glob[IDIR])/dx);
    int global_j = floor((ypp-grid->xbeg_glob[JDIR])/dy);
    int global_k = floor((zpp-grid->xbeg_glob[KDIR])/dz);

    int owner = (global_i >= grid->beg[IDIR] && global_i <= grid->end[IDIR] &&
             global_j >= grid->beg[JDIR] && global_j <= grid->end[JDIR] &&
             global_k >= grid->beg[KDIR] && global_k <= grid->end[KDIR]);

    double relative_sum = 0.0;
    double psi = 1.0, Epsilon = 0.0;
    double B = 0.0;
    double A = 0.0, beta = 0.0;


    double cos_theta_ba[ns][ns][ns];


    int loc = (int)(ns/2.0);

    if (loc > grid->nghost[IDIR]) {
        /* fall back to pattern (a): per-cell guards + Allreduce of accumulators,
        or QUIT with a clear message until you need ns>5 */
        printLog("! p_depo: ns=%d exceeds ghost width, use guarded-Allreduce path\n", ns);
        QUIT_PLUTO(1);
    }

    if(owner){
        for(int kdx = -loc; kdx <= loc; kdx++){
            for(int jdx = -loc; jdx <= loc; jdx++){
                for(int idx = -loc; idx <= loc; idx++){
                    int global_ii = global_i + idx;
                    int global_jj = global_j + jdx;
                    int global_kk = global_k + kdx;

                    int ib_loc = global_ii-grid->beg[IDIR]+IBEG;
                    int jb_loc = global_jj-grid->beg[JDIR]+JBEG;
                    int kb_loc = global_kk-grid->beg[KDIR]+KBEG;

                    int rel_idx = idx+loc;
                    int rel_jdx = jdx+loc;
                    int rel_kdx = kdx+loc;
                    double dv = dx*dy*dz;
                    double mb = (data->Vc[RHO][kb_loc][jb_loc][ib_loc])*dv;

                    int is_host = (idx==0 && jdx==0 && kdx==0);
                    double wt_nb = 1.0 - wt[loc][loc][loc];        /* compute once before the loop; guard <1e-12 */
                    if (wt_nb < 1.e-12) wt_nb = 1.0;
                    double share = is_host ? 0.0 : wt[rel_kdx][rel_jdx][rel_idx]/wt_nb;

                    dmb[rel_kdx][rel_jdx][rel_idx]      = share*m_ej;
                    mub[rel_kdx][rel_jdx][rel_idx]      = dmb[rel_kdx][rel_jdx][rel_idx]/mb;
                    wb_prime[rel_kdx][rel_jdx][rel_idx] = 1/(1+mub[rel_kdx][rel_jdx][rel_idx])*(dmb[rel_kdx][rel_jdx][rel_idx]/m_ej);       
                    
                    double vx_rel = data->Vc[VX1][kb_loc][jb_loc][ib_loc] - vxp;
                    double vy_rel = data->Vc[VX2][kb_loc][jb_loc][ib_loc] - vyp;
                    double vz_rel = data->Vc[VX3][kb_loc][jb_loc][ib_loc] - vzp;
                    double v2_rel = (vx_rel*vx_rel + vy_rel*vy_rel + vz_rel*vz_rel);

                    double v_tol = 1.e-15;
                    double cthx = 0.0, cthy = 0.0, cthz = 0.0;   /* before the if */
                    if(v2_rel > v_tol){
                        double inv_v = 1.0/sqrt(v2_rel);
                        cthx = vx_rel*dpb_cap[rel_kdx][rel_jdx][rel_idx][0]*inv_v;
                        cthy = vy_rel*dpb_cap[rel_kdx][rel_jdx][rel_idx][1]*inv_v;
                        cthz = vz_rel*dpb_cap[rel_kdx][rel_jdx][rel_idx][2]*inv_v;
                    }
                    cos_theta_ba[rel_kdx][rel_jdx][rel_idx] = cthx + cthy + cthz;
                    relative_sum += (wb_prime[rel_kdx][rel_jdx][rel_idx])*v2_rel;

                    A += wb_prime[rel_kdx][rel_jdx][rel_idx]*mub[rel_kdx][rel_jdx][rel_idx];
                    beta += wb_prime[rel_kdx][rel_jdx][rel_idx]*cos_theta_ba[rel_kdx][rel_jdx][rel_idx]*sqrt(v2_rel);
                }
            }
        }

        
        Epsilon = (R->fkin)*(1.0-fh)*(R->dE_dt)*g_dt + 0.5*m_ej*relative_sum;
        if(Epsilon > 1.e-300){
            B   = sqrt(2.0*m_ej/Epsilon)*beta;
            psi = MIN(1.0, 2.0/(B + sqrt(B*B + 4.0*A)));
        } 
        else{
            psi = 1.0;                        /* no kinetic budget -> nothing to throttle */
        }
        // Epsilon = (R->fkin)*(R->dE_dt)*g_dt + 0.5*m_ej*relative_sum;
        // beta_psi = (Epsilon > 1.e-300) ? S_beta/sqrt(2.0*Epsilon) : 0.0;
        // psi = sqrt(1+beta_psi*beta_psi) - beta_psi;

    }  
    
    double buf[3] = {0.0, 0.0, 0.0};
    if(owner){ buf[0]=psi; buf[1]=B; buf[2]=Epsilon; }
    #ifdef PARALLEL
    MPI_Allreduce(MPI_IN_PLACE, buf, 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif
    psi = buf[0]; B = buf[1]; Epsilon = buf[2];


    PsiCorr out = {0};
    out.psi = psi;  
    out.B = B;
    out.dm = (R->dm_dt)*g_dt;  
    out.dE = (R->dE_dt)*g_dt;
    out.dp_ej = sqrt(2.0*Epsilon*m_ej);
    out.dKE = Epsilon;
    out.v_sink[0]=vxp; 
    out.v_sink[1]=vyp; 
    out.v_sink[2]=vzp;

    #if SINK_DEPOSIT_DEBUG == YES
    if (owner){
        FILE *fp = fopen("psi_evolution.txt", g_stepNumber == 0 ? "w":"a");
        fprintf(fp, "%ld %.8e %.8e %.8e %.8e %.8e\n",
                g_stepNumber, g_time, psi, B, Epsilon, out.dp_ej);
        fclose(fp);
    }
    #endif

    return out;
}