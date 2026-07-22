// This module is to calculate weight functions first and then associate them into the feedback module 


#include "pluto.h"
#include "sink_deposit.h"
// #include <stdio.h>
// #include <math.h>
// #include <stddef.h>         // size_t is already defined in this header file(in built from C)
#define MAXTAB 100000

static double t_tab[MAXTAB];
static double fkin_tab[MAXTAB];

static int n_tab = 0;
static int table_loaded = 0;


double bisect_sinkfinder(Grid *grid, double xp, int start, int end, int dir, int counter){

    // SAFETY CHECKS
    if(grid == NULL){
        printLog("ERROR: Grid is NULL in bisection!\n");
        return -1;
    }
    
    if(grid->x[dir] == NULL){
        printLog("ERROR: Grid x-array NULL for dir=%d\n", dir);
        return -1;
    }
    
    // Check bounds
    int max_idx = grid->np_tot[dir] - 1;
    if(start < 0 || end > max_idx){
        printLog("ERROR: Invalid range [%d,%d], max=%d\n", start, end, max_idx);
        return -1;
    }
    
    printLog("Bisection: dir=%d, start=%d, end=%d, xp=%f\n", dir, start, end, xp);
    

    int counter_limit = 1000;
    if(counter > counter_limit){
        printLog("ERROR: Bisection has exceeded limit!\n");
        return -1;  
    }

    double *xcell = grid->x[dir];
    int Pmid = (start+end)/2;

    double *left_edge  = grid->xl[dir];
    double *right_edge = grid->xr[dir];
    
    
    if(xp >= left_edge[Pmid] && xp <= right_edge[Pmid]){
        printf("particle is inside the box is reached!\n");
        return Pmid;
    }
    if(start==end){
        return start;
    }

    if(xp < xcell[start] || xp > xcell[end]){
        printLog("Particle is not in the domain\n");
        return -1;
    }
    
    if(xp > xcell[Pmid]){
        start = Pmid;
        return bisect_sinkfinder(grid, xp, start, end, dir, counter+1);
    }
    else if(xp < xcell[Pmid]){
        end = Pmid;
        return bisect_sinkfinder(grid, xp, start, end, dir, counter+1);
    }
    else{
        return Pmid;
    }
    

}

double fkin_lin(double t_myr){
    int i;
    double alpha;

    /* Before first table point */
    if (t_myr <= t_tab[0])
        return fkin_tab[0];

    /* After last table point */
    if (t_myr >= t_tab[n_tab-1])
        return fkin_tab[n_tab-1];

    /* Find interval */
    for (i = 0; i < n_tab-1; i++){

        if (t_tab[i] <= t_myr &&
            t_myr < t_tab[i+1]){

            alpha =
                (t_myr - t_tab[i])/
                (t_tab[i+1] - t_tab[i]);

            return fkin_tab[i]
                 + alpha*(fkin_tab[i+1] - fkin_tab[i]);
        }
    }

    /* Should never reach here */
    return fkin_tab[n_tab-1];

}

void sink_depo(Data *data, Grid *grid){

    // printLog("DEBUG 1: Entered sink_depo\n");
    // if(prank == 0){
    //     FILE *fp = fopen("stage_check.txt","a");
    //     fprintf(fp, "step=%ld g_intStage=%d\n", g_stepNumber, g_intStage);
    //     fclose(fp);
    // }
    printLog(">> sink_depo entered, step=%ld\n", g_stepNumber);
    Particle *p, *allP, *p_loc;
    particleNode *curr;
    double *x1 = grid->x[IDIR];
    double *x2 = grid->x[JDIR];
    double *x3 = grid->x[KDIR];

    double *del_x = grid->dx[IDIR];

    int rel_idx, rel_jdx, rel_kdx;

    double xc, yc, zc;
    double dx, dy, dz;
    int i, j, k;
    // int i_cell, j_cell, k_cell;
    double dvol;
    double pmass = 0.0; 
    int p_id = 0;
    double r;
    double xp, yp, zp;
    int prank;
    
    double mass_del;
    
    double UNIT_MASS = UNIT_DENSITY*pow(UNIT_LENGTH, 3.0);  
    double UNIT_MOMENTUM = UNIT_MASS*UNIT_VELOCITY;
    double UNIT_ENERGY = UNIT_MASS*UNIT_VELOCITY*UNIT_VELOCITY;
    double UNIT_TIME = UNIT_LENGTH/UNIT_VELOCITY;
    long int nglob = 0;

    #ifdef PARALLEL
        MPI_Allreduce(&p_nparticles, &nglob, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
    #else
        nglob = p_nparticles;
    #endif
    
    if (nglob == 0) return;  // No particles anywhere, exit safely
    printLog(">> nglob = %ld\n", nglob);

    #ifdef PARALLEL
        MPI_Barrier(MPI_COMM_WORLD);
    #endif
    allP = GatherAllParticles(data, grid);
    xp = 0.0, yp = 0.0, zp = 0.0; 
    // i_cell = 0, j_cell = 0, k_cell = 0;
    double vxp = 0.0, vyp = 0.0, vzp = 0.0;
    double tinj;

    if(allP != NULL){
        p = &(allP[0]);
        xp = p->coord[IDIR];
        yp = p->coord[JDIR];
        zp = p->coord[KDIR];
        vxp = p->speed[IDIR];
        vyp = p->speed[JDIR];
        vzp = p->speed[KDIR];

        // i_cell = p->cell[IDIR];
        // j_cell = p->cell[JDIR];
        // k_cell = p->cell[KDIR];
        pmass = p->mass;
        p_id = p->id;
        tinj = p->tinj;
    }

    if(prank == 0){
        FILE *fp = fopen("stage_check.txt","a");
        fprintf(fp, "step=%ld g_intStage=%d\n", g_stepNumber, g_intStage);
        fclose(fp);
    }


    // printLog("DEBUG: rank %d, allP is %s\n", prank, allP == NULL ? "NULL" : "NOT NULL");
    // printLog("DEBUG : rank %d s domain : (%lf,%lf)\n", prank, grid->xbeg[IDIR], grid->xend[IDIR]);
    // if(allP != NULL){
    //     printLog("DEBUG: rank %d has particle at (%lf, %lf, %lf)\n",
    //             prank, p->coord[IDIR], p->coord[JDIR], p->coord[KDIR]);
    // }


    double myr = 1.e+6;
    double myr_2sec = myr*3.15*1.e+7;
    
    /* Compute global cell indices directly from the particle's physical
       position. The p->cell[] field inside allP[] is the owning rank's
       local cell index and is meaningless on any other rank, so we do not
       read it here. The same global_i/j/k are recomputed again later in
       the rank==0 block for the actual injection stencil.                  */

    
    double dm;
    double dp_dt, dE_dt, dm_dt;
    double tau_p, tau_E, tau_m;
    double msun = 2.e+33; // in g

    double cluster_mass_msun = pmass*UNIT_MASS/msun;  // = 10.0 for my particle

    double p0 = 2.42e+40*cluster_mass_msun/UNIT_MOMENTUM;//3.032e-6*cluster_mass_msun*1.e48*1.e+3/UNIT_MOMENTUM;  
    double E0 = 2.52e+48*cluster_mass_msun/UNIT_ENERGY;//3.369e+1*cluster_mass_msun*1.e48*1.e+3/UNIT_ENERGY;    
    double m0 = 9.34e-2*cluster_mass_msun*msun/UNIT_MASS;//1.03e+0*cluster_mass_msun*msun*1.e+3/UNIT_MASS;      
    // printLog("DEBUG 6: p0=%e, E0=%e, m0=%e\n", p0, E0, m0);
    // double rescaling_f = 1.e+4;
    tau_p = 2.897*myr_2sec/UNIT_TIME;
    tau_E = 2.58*myr_2sec/UNIT_TIME;
    tau_m = 3.93*myr_2sec/UNIT_TIME;


    double t_offset = tau_m;
    double cluster_age = g_time; //in case of forming sinks with time it should be g_time-tinj but as the particle is already formed so it will only be g_time
    // I'm making it general !
    // I think it can be tage too! the print below ensures that 
    if(cluster_age < 0){
        return;
    }
    if(prank == 0){
        printLog("DEBUG age: g_time=%e tinj=%e cluster_age=%e\n", g_time, tinj, cluster_age);
    }
    // printLog("DEBUG 5: cluster_age = %f\n", cluster_age);
    // printLog("DEBUG 7: tau_p=%e, tau_E=%e, tau_m=%e\n", tau_p, tau_E, tau_m);
    // printLog("Value of the UNIT_TIME : %g\n", UNIT_TIME);
    // printLog("cluster_age/tau_p = %g\n", cluster_age/tau_p);
    // printLog("cluster_age/tau_m = %g\n", cluster_age/tau_m);
    // printLog("cluster_age/tau_E = %g\n", cluster_age/tau_E);


    double tanh_p   = tanh(cluster_age/tau_p);
    double sech_p   = 1.0/cosh(cluster_age/tau_p);
    double tanh_E   = tanh(cluster_age/tau_E);
    double sech_E   = 1.0/cosh(cluster_age/tau_E);
    double tanh_m   = tanh(cluster_age/tau_m);
    double sech_m   = 1.0/cosh(cluster_age/tau_m);

    /*-------Reading data from f_kin fraction---------*/

    char line[256];

    if(!table_loaded){

        FILE *fkin_file = fopen("f_kin_fraction.dat", "r");

        if(fkin_file == NULL){
            printf("Error: cannot open f_kin_fraction.dat\n");
            QUIT_PLUTO(1);
        }

        fgets(line, sizeof(line), fkin_file);  /* skip header */

        while(n_tab < MAXTAB &&
            fscanf(fkin_file, "%lf %lf",
                    &t_tab[n_tab],
                    &fkin_tab[n_tab]) == 2){

            n_tab++;
        }

        fclose(fkin_file);

        table_loaded = 1;

        printf("Read %d entries from f_kin_fraction.dat\n", n_tab);
    }

    double t_myr = g_time*UNIT_TIME/myr_2sec;
    double fkin_val = fkin_lin(t_myr);

    if(fkin_val < 0.0) fkin_val = 0.0;
    if(fkin_val > 1.0) fkin_val = 1.0;  

    dE_dt = (3.0*E0/tau_E)*tanh_E*tanh_E*sech_E*sech_E;
    dm_dt = (3.0*m0/tau_m)*tanh_m*tanh_m*sech_m*sech_m;
    dp_dt = sqrt(2.0*fkin_val*dm_dt*dE_dt);

    // dE_dt = 5.62e+37*UNIT_TIME/UNIT_ENERGY;
    // dm_dt = 1.04e+21*UNIT_TIME/UNIT_MASS;

    /*----------New Machinary---------------*/
    int ns_req = 3;
    InjRates R = {0};
    R.dE_dt = dE_dt;  R.dm_dt = dm_dt;  R.fkin = fkin_val;
    R.cluster_age = cluster_age;
    R.f_host = 1.0/(double)(ns_req*ns_req*ns_req);
    R.xp[0]=xp; R.xp[1]=yp; R.xp[2]=zp;
    R.vp[0]=vxp; R.vp[1]=vyp; R.vp[2]=vzp;

    Weights W = SinkWeight(data, grid, ns_req, &R);
    PsiCorr pc = Psi(data, grid, &W, &R);



    /*-----------------------------------------------------------------*/

    if(prank == 0){
        FILE *frate = fopen("injection_rates.txt", g_stepNumber == 0 ? "w" : "a");
        if(g_stepNumber == 0){
            fprintf(frate, "# %-8s %-15s %-15s %-15s %-15s %-15s %-15s %-15s\n",
                    "step", "cluster_age", "dp_dt", "dE_dt", "dm_dt", "dp_step", "dE_step", "dm_step");
        }
        fprintf(frate, "%-8ld %-15.6e %-15.6e %-15.6e %-15.6e %-15.6e %-15.6e %-15.6e\n",
                g_stepNumber, cluster_age, dp_dt, dE_dt, dm_dt, dp_dt*g_dt, dE_dt*g_dt, dm_dt*g_dt);
        fclose(frate);
    }
    

    // printLog("DEBUG 8: dp_dt=%e, dE_dt=%e, dm_dt=%e\n", dp_dt, dE_dt, dm_dt);
    dm = dm_dt*g_dt;
    mass_del = 0.0;
    // printLog("DEBUG 11: Before DOM_LOOP\n");
    int ns = W.ns;
    int n = ns*ns*ns;

    double inj[n][8];
    double (*wt)[ns][ns]         = (double (*)[ns][ns])W.wt;
    double (*vec_wt)[ns][ns][3]  = (double (*)[ns][ns][3])W.vect_wt;



    double dx0 = grid->dx[IDIR][IBEG];
    double dy0 = grid->dx[JDIR][JBEG];
    double dz0 = grid->dx[KDIR][KBEG];

    int global_i = floor((xp - grid->xbeg_glob[IDIR])/dx0);
    int global_j = floor((yp - grid->xbeg_glob[JDIR])/dy0);
    int global_k = floor((zp - grid->xbeg_glob[KDIR])/dz0);

    int owner = (global_i >= grid->beg[IDIR] && global_i <= grid->end[IDIR] &&
                global_j >= grid->beg[JDIR] && global_j <= grid->end[JDIR] &&
                global_k >= grid->beg[KDIR] && global_k <= grid->end[KDIR]);


    memset(inj, 0, sizeof(inj));
    
    int loc = (int)(ns/2.0);
    double fh     = R.f_host;
    double dm_tot = dm_dt*g_dt, dE_tot = dE_dt*g_dt;
    double wt_hostv = wt[loc][loc][loc];       /* not wt[1][1][1] */
    double wt_nb    = 1.0 - wt_hostv;
    if (wt_nb < 1.e-12) wt_nb = 1.0;

    if(prank == 0 && dm_tot > 0.0 && dE_tot > 0.0){
        double m_sum = 0.0, e_sum = 0.0;
        for(int m = 0; m < n; m++){ m_sum += inj[m][3]; e_sum += inj[m][7]; }
        FILE *fa = fopen("inj_budget_check.txt", g_stepNumber == 0 ? "w" : "a");
        if(g_stepNumber == 0) fprintf(fa, "# step m_relerr e_relerr psi B\n");
        fprintf(fa, "%-8ld %-15.6e %-15.6e %-15.6e %-15.6e\n", g_stepNumber,
                (m_sum - dm_tot)/dm_tot, (e_sum - dE_tot)/dE_tot, pc.psi, pc.B);
        fclose(fa);
    }

    if(owner){
        for(int kdx = -loc; kdx <= loc; kdx++){
            for(int jdx = -loc; jdx <= loc; jdx++){
                for(int idx = -loc; idx <= loc; idx++){
                    int global_ii = global_i + idx;
                    int global_jj = global_j + jdx;
                    int global_kk = global_k + kdx;


                    int i_loc = global_ii - grid->beg[IDIR] + IBEG;
                    int j_loc = global_jj - grid->beg[JDIR] + JBEG;
                    int k_loc = global_kk - grid->beg[KDIR] + KBEG;
                    xc = grid->xbeg_glob[IDIR] + (global_ii+0.5)*dx0;
                    yc = grid->xbeg_glob[JDIR] + (global_jj+0.5)*dy0;
                    zc = grid->xbeg_glob[KDIR] + (global_kk+0.5)*dz0;
                    
                    dx = xc-xp;
                    dy = yc-yp;
                    dz = zc-zp;

                    #if SINK_BOUNDARY == PERIODIC
                    CorrectForPeriodicBC(&dx, &dy, &dz);
                    #endif
                    // double r = sqrt(dx*dx + dy*dy + dz*dz);
                    // if(r < 1e-12) r = 1e-12;

                    // double xcomp = dx/r;
                    // double ycomp = dy/r;
                    // double zcomp = dz/r;

                    rel_idx = idx+loc;
                    rel_jdx = jdx+loc;
                    rel_kdx = kdx+loc;
                    dvol = grid->dV[k_loc][j_loc][i_loc];
                    // double mb = data->Vc[RHO][k_loc][j_loc][i_loc]*dvol;
                        

                    double vp2 = sqrt(vxp*vxp+vyp*vyp+vzp*vzp);

                    int m = ns*ns*rel_kdx + ns*rel_jdx + rel_idx;
                    inj[m][0] = global_ii;
                    inj[m][1] = global_jj;
                    inj[m][2] = global_kk;

                    int    is_host = (idx==0 && jdx==0 && kdx==0);
                    double share   = is_host ? 0.0 : wt[rel_kdx][rel_jdx][rel_idx]/wt_nb;

                    /* ---- mass: host takes fh, neighbours split (1-fh) ---- */
                    inj[m][3] = is_host ? fh*dm_tot : (1.0-fh)*dm_tot*share;

                    /* ---- wind momentum: zero for host ---- */
                    double kick = is_host ? 0.0 : pc.psi*pc.dp_ej/wt_nb;
                    inj[m][4] = kick*vec_wt[rel_kdx][rel_jdx][rel_idx][0] + inj[m][3]*vxp;
                    inj[m][5] = kick*vec_wt[rel_kdx][rel_jdx][rel_idx][1] + inj[m][3]*vyp;
                    inj[m][6] = kick*vec_wt[rel_kdx][rel_jdx][rel_idx][2] + inj[m][3]*vzp;

                    /* ---- energy: same split, plus lab-frame KE of the advected mass ---- */
                    double dE_cell = is_host ? fh*dE_tot : (1.0-fh)*dE_tot*share;

                    double px_sink = inj[m][4] - vxp*inj[m][3];
                    double py_sink = inj[m][5] - vyp*inj[m][3];
                    double pz_sink = inj[m][6] - vzp*inj[m][3];
                    double p_lab2  = inj[m][4]*inj[m][4] + inj[m][5]*inj[m][5] + inj[m][6]*inj[m][6];
                    double p_snk2  = px_sink*px_sink + py_sink*py_sink + pz_sink*pz_sink;
                    double ke_lab  = (inj[m][3] > 1.e-30) ? (p_lab2 - p_snk2)/(2.0*inj[m][3]) : 0.0;

                    inj[m][7] = dE_cell + ke_lab;

                    mass_del += inj[m][3];      /* accumulate what is actually deposited */


                    // double nb_fact   = 1.0 - fhost;
                    // double wt_renorm = wt[rel_kdx][rel_jdx][rel_idx] / wt_denom;

                //     inj[m][3] = dm*wt[rel_kdx][rel_jdx][rel_idx];
                //     double dmb_c = inj[m][3];                          /* this cell's mass share      */
                //     // double boost = (dmb_c > 1.e-100) ? sqrt(1.0 + mb/dmb_c) : 0.0;

                //     inj[m][4] = pc.psi*pc.dp_ej*vec_wt[rel_kdx][rel_jdx][rel_idx][0] + inj[m][3]*vxp;
                //     inj[m][5] = pc.psi*pc.dp_ej*vec_wt[rel_kdx][rel_jdx][rel_idx][1] + inj[m][3]*vyp;
                //     inj[m][6] = pc.psi*pc.dp_ej*vec_wt[rel_kdx][rel_jdx][rel_idx][2] + inj[m][3]*vzp;

                //     double dE_total_cell = wt[rel_kdx][rel_jdx][rel_idx]*dE_dt*g_dt;

                //    /* after the new kick lines fill inj[m][4..6] */
                //     double px_sink = inj[m][4] - vxp*inj[m][3];
                //     double py_sink = inj[m][5] - vyp*inj[m][3];
                //     double pz_sink = inj[m][6] - vzp*inj[m][3];
                //     double p_lab2  = inj[m][4]*inj[m][4] + inj[m][5]*inj[m][5] + inj[m][6]*inj[m][6];
                //     double p_snk2  = px_sink*px_sink + py_sink*py_sink + pz_sink*pz_sink;
                //     double ke_lab  = (inj[m][3] > 1.e-30) ? (p_lab2 - p_snk2)/(2.0*inj[m][3]) : 0.0;

                //     inj[m][7] = dE_total_cell + ke_lab;
                }
            }
        }
    }


    // #ifdef PARALLEL
    //     MPI_Bcast(&inj[0][0], 27*8, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    // #endif 
    #ifdef PARALLEL
        MPI_Allreduce(MPI_IN_PLACE, &inj[0][0], n*8, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(MPI_IN_PLACE, &mass_del, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #endif   
   
    /*-----------------------------------------------------------------------------------------*/
    /*Local conservation chcek method */


    //now we will check for the momentum conservation of the 27 cell system 
    // before injection 
    double mxb_glob = 0.0, myb_glob = 0.0, mzb_glob = 0.0;
    double mgas_bef_glob = 0.0;
    double eb_glob = 0.0;
    double mx1b_loc = 0.0, mx2b_loc = 0.0, mx3b_loc = 0.0;
    double mx1b = 0.0, mx2b = 0.0, mx3b = 0.0;
    // convert the global arrays into the local ones 
    // add the check for mass conservation too here
    // double mgas_bef_glob = 0.0;
    // double eb_glob = 0.0;
    for(int m = 0; m < n; m++){
        int ib_loc = (int)inj[m][0]-grid->beg[IDIR]+IBEG;
        int jb_loc = (int)inj[m][1]-grid->beg[JDIR]+JBEG;
        int kb_loc = (int)inj[m][2]-grid->beg[KDIR]+KBEG;

        if(ib_loc < IBEG || ib_loc > IEND) continue;
        if(jb_loc < JBEG || jb_loc > JEND) continue;
        if(kb_loc < KBEG || kb_loc > KEND) continue;
        double dv_bef = grid->dV[kb_loc][jb_loc][ib_loc];

        mx1b_loc += data->Uc[kb_loc][jb_loc][ib_loc][MX1]*dv_bef;
        mx2b_loc += data->Uc[kb_loc][jb_loc][ib_loc][MX2]*dv_bef;
        mx3b_loc += data->Uc[kb_loc][jb_loc][ib_loc][MX3]*dv_bef;

    }
    #ifdef PARALLEL
        MPI_Allreduce(&mx1b_loc, &mx1b, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&mx2b_loc, &mx2b, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce(&mx3b_loc, &mx3b, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    // MPI_Allreduce(&mgas_bef_glob, &mgas_bef, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    #else 
        mx1b = mx1b_loc;       mxb = mxb_glob;        dt_min_glob = dt_min;
        mx2b = mx2b_loc;       myb = myb_glob;      #endif
        mx3b = mx3b_loc;       mzb = mzb_glob;
    #endif




    /*------------------------------------------------------------------------------------*/
    /* Global conservation check method */

    double inj_mass_ssum = 0.0;
    double inj_xmom_sum = 0.0;
    double inj_ymom_sum = 0.0;
    double inj_zmom_sum = 0.0;
    double inj_esum = 0.0;
    DOM_LOOP(k,j,i){
        double dv_before = grid->dV[k][j][i];
        mgas_bef_glob += data->Uc[k][j][i][RHO]*dv_before;
        mxb_glob += data->Uc[k][j][i][MX1]*dv_before;
        myb_glob += data->Uc[k][j][i][MX2]*dv_before;
        mzb_glob += data->Uc[k][j][i][MX3]*dv_before;
        eb_glob += data->Uc[k][j][i][ENG]*dv_before;
    }

    for(int m = 0; m < n; m++){
        inj_mass_ssum += inj[m][3];
        inj_xmom_sum += inj[m][4];
        inj_ymom_sum += inj[m][5];
        inj_zmom_sum += inj[m][6];
        inj_esum += inj[m][7];
    }


    static double cum_inj_mass = 0.0;
    static double cum_inj_px   = 0.0;
    static double cum_inj_py   = 0.0;
    static double cum_inj_pz   = 0.0;
    static double cum_inj_E    = 0.0;

    // if(g_intStage == 1){
    //     cum_inj_mass += inj_mass_ssum;
    //     cum_inj_px   += inj_xmom_sum;
    //     cum_inj_py   += inj_ymom_sum;
    //     cum_inj_pz   += inj_zmom_sum;
    //     cum_inj_E    += inj_esum;
    // }    
    double mxb = 0.0, myb = 0.0, mzb = 0.0, mgas_bef = 0.0, eb = 0.0;
    MPI_Allreduce(&mxb_glob, &mxb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&myb_glob, &myb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mzb_glob, &mzb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mgas_bef_glob, &mgas_bef, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&eb_glob, &eb, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    double inj_mom_sum = sqrt(inj_xmom_sum*inj_xmom_sum+inj_ymom_sum*inj_ymom_sum+inj_zmom_sum*inj_zmom_sum);
    double sigma_V = 8.e5/UNIT_VELOCITY;

    /*-------------Global values------------------------*/
    if(prank == 0){
        FILE *fxb = fopen("x_momentum_before.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fxb, "# %-8s %-15s\n","step", "mxb");
        }
        fprintf(fxb, "%-8ld %-15.6e\n", g_stepNumber, mxb);
        fclose(fxb);
        
        FILE *fyb = fopen("y_momentum_before.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fyb, "# %-8s %-15s\n","step", "myb");
        }
        fprintf(fyb, "%-8ld %-15.6e\n", g_stepNumber, myb);
        fclose(fyb);

        FILE *fzb = fopen("z_momentum_before.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fzb, "# %-8s %-15s\n","step", "mzb");
        }
        fprintf(fzb, "%-8ld %-15.6e\n", g_stepNumber, mzb);
        fclose(fzb);
        
        FILE *fmb = fopen("mass_before.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fmb, "# %-8s %-15s\n","step", "mgas_bef");
        }
        fprintf(fmb, "%-8ld %-15.6e\n", g_stepNumber, mgas_bef);
        fclose(fmb);

        FILE *feb = fopen("energy_before.txt", "a");
        if(g_stepNumber == 0){
            fprintf(feb, "# %-8s %-15s\n","step", "energy_bef");
        }
        fprintf(feb, "%-8ld %-15.6e\n", g_stepNumber, eb);
        fclose(feb);
    }


    // //new injection loop: 
    FILE *per = NULL;
    FILE *flog = NULL;
    if(prank == 0){
        per = fopen("error_an_vect.txt", "a");
        char fname[64];
        sprintf(fname, "rank_%03d.log", prank);
        flog = fopen(fname, "a");
    }


    for(int m = 0; m < n; m++){
        int nglobal_ii = (int)inj[m][0];
        int nglobal_jj = (int)inj[m][1];
        int nglobal_kk = (int)inj[m][2];

        // Convert to local index
        int i_loc = nglobal_ii - grid->beg[IDIR]+IBEG;
        int j_loc = nglobal_jj - grid->beg[JDIR]+JBEG;
        int k_loc = nglobal_kk - grid->beg[KDIR]+KBEG;

        // Now safe (optional but fine)
        if(i_loc < IBEG || i_loc > IEND) continue;
        if(j_loc < JBEG || j_loc > JEND) continue;
        if(k_loc < KBEG || k_loc > KEND) continue;

        double dv = grid->dV[k_loc][j_loc][i_loc];

        // if(m == 13){   // host cell
        //     char fname[64]; sprintf(fname, "host_rank%d.txt", prank);
        //     FILE *fp = fopen(fname, "a");
        //     fprintf(fp, "step=%ld rho=%e prs=%e inj_rho=%e inj_E=%e inj_px=%e\n",
        //             g_stepNumber,
        //             data->Vc[RHO][k_loc][j_loc][i_loc],
        //             data->Vc[PRS][k_loc][j_loc][i_loc],
        //             inj[m][3]/dv, inj[m][7]/dv, inj[m][4]/dv);
        //     fclose(fp);
        // }

        double xmom_bef = data->Uc[k_loc][j_loc][i_loc][MX1];
        double ymom_bef = data->Uc[k_loc][j_loc][i_loc][MX2];
        double zmom_bef = data->Uc[k_loc][j_loc][i_loc][MX3];
        double e_bef = data->Uc[k_loc][j_loc][i_loc][ENG];
        double m_bef = data->Uc[k_loc][j_loc][i_loc][RHO];

        double drho_inj = inj[m][3]/dv;

        data->Uc[k_loc][j_loc][i_loc][RHO] += drho_inj;
        data->Uc[k_loc][j_loc][i_loc][TRC] += drho_inj;
        data->Uc[k_loc][j_loc][i_loc][MX1] += inj[m][4]/dv;
        data->Uc[k_loc][j_loc][i_loc][MX2] += inj[m][5]/dv;
        data->Uc[k_loc][j_loc][i_loc][MX3] += inj[m][6]/dv;
        data->Uc[k_loc][j_loc][i_loc][ENG] += inj[m][7]/dv;

        // double cs27 = sqrt(g_gamma*(data->Vc[PRS][k_loc][j_loc][i_loc])/(data->Vc[RHO][k_loc][j_loc][i_loc]));
        // double prs_max = MAX(data->Vc[PRS][k_loc][j_loc][i_loc]);
        // double cs_max = MAX(cs27);
        double xmom_aft = data->Uc[k_loc][j_loc][i_loc][MX1];
        double ymom_aft = data->Uc[k_loc][j_loc][i_loc][MX2];
        double zmom_aft = data->Uc[k_loc][j_loc][i_loc][MX3];
        double e_aft = data->Uc[k_loc][j_loc][i_loc][ENG];
        double m_aft = data->Uc[k_loc][j_loc][i_loc][RHO];

        if(m == 14 && prank == 0 && per != NULL && flog != NULL){
            double px_diff = (xmom_aft-xmom_bef)-(inj[m][4]/dv);
            double py_diff = (ymom_aft-ymom_bef)-(inj[m][5]/dv);
            double pz_diff = (zmom_aft-zmom_bef)-(inj[m][6]/dv);

            double p_diff = sqrt(px_diff*px_diff+py_diff*py_diff+pz_diff*pz_diff);
            if(g_stepNumber == 0){
                fprintf(per, "# %-8s %-15s\n","step", "p_rel_err");
            }
            fprintf(per, "%-8ld %-15.6e\n", g_stepNumber, p_diff/(m_aft*sigma_V));
            // fclose(per); 

            fprintf(flog, "step=%ld rank %d cell (%d,%d,%d): BEFORE=%e AFTER=%e, INJ=%e\n",
                    g_stepNumber, prank, i_loc, j_loc, k_loc, xmom_bef, xmom_aft, inj[m][4]/dv);
            fprintf(flog, "step=%ld rank %d cell (%d,%d,%d): E_bef=%e E_aft=%e, INJ=%e\n",
                    g_stepNumber, prank, i_loc, j_loc, k_loc, e_bef, e_aft, inj[m][7]/dv);   
            fprintf(flog, "step=%ld rank %d cell (%d,%d,%d): m_bef=%e m_aft=%e, INJ=%e\n",
                    g_stepNumber, prank, i_loc, j_loc, k_loc, m_bef, m_aft, inj[m][3]/dv);
            fprintf(flog, "rank %d, cell=(%d,%d,%d), px_diff=%e, py_diff=%e, pz_diff=%e, inj[14][4]=%e, inj[14][5]=%e, inj[14][6]=%e\n",
                    prank, i_loc, j_loc, k_loc, px_diff, py_diff, pz_diff, inj[m][4]/dv, inj[m][5]/dv, inj[m][6]/dv);
            fprintf(flog, "rank=%d, cell=(%d,%d,%d), mcell(aft)=%e, sigma_V=%e, mcell*sigma_V=%e\n", prank, i_loc, j_loc, k_loc,
                    m_aft, sigma_V, m_aft*sigma_V);                
            fprintf(flog, "step=%ld rank %d cell (%d,%d,%d): p_err/m*sigma_V=%e\n",
                    g_stepNumber, prank, i_loc, j_loc, k_loc, p_diff/(m_aft*sigma_V));        
            int check_global_i = i_loc + grid->beg[IDIR] - IBEG;
            int check_global_j = j_loc + grid->beg[JDIR] - JBEG;
            int check_global_k = k_loc + grid->beg[KDIR] - KBEG;
            fprintf(flog, "  -> global index = (%d,%d,%d), stored in inj[14] = (%d,%d,%d)\n",
                    check_global_i, check_global_j, check_global_k,
                    (int)inj[14][0], (int)inj[14][1], (int)inj[14][2]);
            fprintf(flog, "  -> sink global cell = (%d,%d,%d), +x neighbour should be (%d,%d,%d)\n",
                    (int)inj[13][0], (int)inj[13][1], (int)inj[13][2],
                    (int)inj[13][0]+1, (int)inj[13][1], (int)inj[13][2]);
            fflush(flog);
        }
    }
    if(per!=NULL) fclose(per);
    if(flog!=NULL) fclose(flog);

    /* ---- reconvert Vc from the injected Uc ---- */
    RBox inj_box;
    RBoxDefine(IBEG, IEND, JBEG, JEND, KBEG, KEND, CENTER, &inj_box);
    ConsToPrim3D(data->Uc, data->Vc, data->flag, &inj_box, grid);
    /* ------------------------------------------- */

    double mxa_glob = 0.0, mya_glob = 0.0, mza_glob = 0.0;
    // convert the global arrays into the local ones 
    double mx1a_loc = 0.0, mx2a_loc = 0.0, mx3a_loc = 0.0;
    double mx1a = 0.0, mx2a = 0.0, mx3a = 0.0;
    double mgas_aft_glob = 0.0;
    double ea_glob = 0.0;
    for(int m = 0; m < 27; m++){
        int ia_loc = (int)inj[m][0]-grid->beg[IDIR]+IBEG;
        int ja_loc = (int)inj[m][1]-grid->beg[JDIR]+JBEG;
        int ka_loc = (int)inj[m][2]-grid->beg[KDIR]+KBEG;


        if(ia_loc < IBEG || ia_loc > IEND) continue;
        if(ja_loc < JBEG || ja_loc > JEND) continue;
        if(ka_loc < KBEG || ka_loc > KEND) continue;

        double dv_aft = grid->dV[ka_loc][ja_loc][ia_loc];
        // mgas_aft_loc += data->Uc[ka_loc][ja_loc][ia_loc][RHO]*dv_aft;
        mx1a_loc += data->Uc[ka_loc][ja_loc][ia_loc][MX1]*dv_aft;
        mx2a_loc += data->Uc[ka_loc][ja_loc][ia_loc][MX2]*dv_aft;
        mx3a_loc += data->Uc[ka_loc][ja_loc][ia_loc][MX3]*dv_aft;

    }
    // double mxa = 0.0, mya = 0.0, mza = 0.0, mgas_aft = 0.0;
    MPI_Allreduce(&mx1a_loc, &mx1a, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mx2a_loc, &mx2a, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mx3a_loc, &mx3a, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    // MPI_Allreduce(&mgas_aft_loc, &mgas_aft, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // double p_tot_inj = sqrt((mx1b-mx1a)*(mx1b-mx1a)+(mx2b-mx2a)*(mx2b-mx2a)+(mx3b-mx3a)*(mx3b-mx3a));
    DOM_LOOP(k,j,i){
        double dv_after = grid->dV[k][j][i];
        mgas_aft_glob += data->Uc[k][j][i][RHO]*dv_after;
        mxa_glob += data->Uc[k][j][i][MX1]*dv_after;
        mya_glob += data->Uc[k][j][i][MX2]*dv_after;
        mza_glob += data->Uc[k][j][i][MX3]*dv_after;
        ea_glob += data->Uc[k][j][i][ENG]*dv_after;
    }
    double mxa = 0.0, mya = 0.0, mza = 0.0, mgas_aft = 0.0, ea = 0.0;
    MPI_Allreduce(&mxa_glob, &mxa, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mya_glob, &mya, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mza_glob, &mza, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&mgas_aft_glob, &mgas_aft, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&ea_glob, &ea, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // // now for wrinting : 
    if(prank == 0){
        FILE *fxa = fopen("x_momentum_after.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fxa, "# %-8s %-15s\n","step", "mxa");
        }
        fprintf(fxa, "%-8ld %-15.6e\n", g_stepNumber, mxa);
        fclose(fxa);
        
        FILE *fya = fopen("y_momentum_after.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fya, "# %-8s %-15s\n","step", "mya");
        }
        fprintf(fya, "%-8ld %-15.6e\n", g_stepNumber, mya);
        fclose(fya);

        FILE *fza = fopen("z_momentum_after.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fza, "# %-8s %-15s\n","step", "mza");
        }
        fprintf(fza, "%-8ld %-15.6e\n", g_stepNumber, mza);
        fclose(fza);

        FILE *fma = fopen("mass_after.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fma, "# %-8s %-15s\n","step", "mgas_aft");
        }
        fprintf(fma, "%-8ld %-15.6e\n", g_stepNumber, mgas_aft);
        fclose(fma);

        FILE *fea = fopen("energy_after.txt", "a");
        if(g_stepNumber == 0){
            fprintf(fea, "# %-8s %-15s\n","step", "energy_after");
        }
        fprintf(fea, "%-8ld %-15.6e\n", g_stepNumber, ea);
        fclose(fea);

        double merr_glob  =  (mgas_aft-mgas_bef)-inj_mass_ssum;
        double pxerr_glob = (mxa-mxb)-inj_xmom_sum;
        double pyerr_glob = (mya-myb)-inj_ymom_sum;
        double pzerr_glob = (mza-mzb)-inj_zmom_sum;
        double e_err_glob = (ea-eb)-inj_esum;


        
        FILE *f = fopen("conservation_diag.txt", g_stepNumber == 0 ? "w" : "a");
        if(g_stepNumber == 0){
            fprintf(f, "# %-8s %-12s %-12s %-15s %-15s %-15s %-15s %-15s "
                    "%-15s %-15s %-15s %-15s %-15s %-15s %-15s %-15s "
                    "%-15s \n",
                    "step", "time", "dt",
                    "M_bef", "M_aft", "M_inj_step", "M_inj_cum",
                    "Px_bef", "Px_aft", "Py_bef", "Py_aft", "Pz_bef", "Pz_aft",
                    "E_bef", "E_aft", "E_inj_step", "E_inj_cum");
        }
        fprintf(f, "%-8ld %-12.6e %-12.6e %-15.6e %-15.6e %-15.6e %-15.6e "
                "%-15.6e %-15.6e %-15.6e %-15.6e %-15.6e %-15.6e "
                "%-15.6e %-15.6e %-15.6e %-15.6e\n",
                g_stepNumber, g_time, g_dt,
                mgas_bef, mgas_aft, inj_mass_ssum, cum_inj_mass,
                mxb, mxa, myb, mya, mzb, mza,
                eb, ea, inj_esum, cum_inj_E);
        fclose(f);
        

        FILE *err_bud = fopen("Global_error_budget.txt", "a");
        if(g_stepNumber == 0){
            fprintf(err_bud, "# %-8s %-15s %-15s %-15s %-15s %-15s\n", "step", "gmass_err", "gmx_err", "gmy_err", "gmz_err", "gme_err");
        }
        fprintf(err_bud, "%-8ld %-15.6e %15.6e %15.6e %15.6e %15.6e\n", g_stepNumber, merr_glob, pxerr_glob, pyerr_glob, pzerr_glob, e_err_glob);
        fclose(err_bud);
        // print("From the file writing part : ");
        // printLog("DEBUG : mxa value : %e\n", mxa);
        // printLog("DEBUG : mxb value : %e\n", mxb);
        // printLog("DEBUG : mxa-mxb value : %e\n", mxa-mxb);
        // printLog("DEBUG : inj_xmom_sum : %e\n", inj_xmom_sum);
        // print("----------------------------\n");
        
    }
    /*------------------------------------------------------------------------------------*/
  
    if(g_stepNumber >= 31 && g_stepNumber <= 32){
        for(int gk = 126; gk <= 130; gk++)
        for(int gj = 126; gj <= 130; gj++)
        for(int gi = 126; gi <= 130; gi++){
            int li = gi - grid->beg[IDIR] + IBEG;
            int lj = gj - grid->beg[JDIR] + JBEG;
            int lk = gk - grid->beg[KDIR] + KBEG;
            if(li < IBEG || li > IEND) continue;
            if(lj < JBEG || lj > JEND) continue;
            if(lk < KBEG || lk > KEND) continue;
            char fname[64]; sprintf(fname, "edge_rank%d.txt", prank);
            FILE *fp = fopen(fname, "a");
            fprintf(fp, "step=%d (g=%d,%d,%d) rho=%e prs=%e v=(%e,%e,%e)\n",
                    g_stepNumber, gi,gj,gk,
                    data->Vc[RHO][lk][lj][li], data->Vc[PRS][lk][lj][li],
                    data->Vc[VX1][lk][lj][li], data->Vc[VX2][lk][lj][li], data->Vc[VX3][lk][lj][li]);
            fclose(fp);
        }
    }

    double dt_min = 1e30; 
    int ki=0,kj=0,kk=0;
    DOM_LOOP(k,j,i){
        double cs = sqrt(g_gamma*data->Vc[PRS][k][j][i]/data->Vc[RHO][k][j][i]);
        double vmag = sqrt(data->Vc[VX1][k][j][i]*data->Vc[VX1][k][j][i]
                        + data->Vc[VX2][k][j][i]*data->Vc[VX2][k][j][i]
                        + data->Vc[VX3][k][j][i]*data->Vc[VX3][k][j][i]);
        double dt_cell = grid->dx[IDIR][i]/(vmag+cs);
        if(dt_cell < dt_min){ dt_min=dt_cell; ki=i; kj=j; kk=k; }
    }
    // printLog("dt_min value : %e\n", dt_min);
    // printLog("cell index value : (%d, %d, %d)\n", ki, kj, kk);
    // printLog("rho value for that cell : %e\n", data->Vc[RHO][kk][kj][ki]);
    // printLog("pressure value for that cell : %e\n", data->Vc[PRS][kk][kj][ki]);
    // printLog("cs value for that cell : %e\n", sqrt(g_gamma*data->Vc[PRS][kk][kj][ki]/data->Vc[RHO][kk][kj][ki]));
    // printLog("v_mag value for that cell : %e\n", sqrt(data->Vc[VX1][kk][kj][ki]*data->Vc[VX1][kk][kj][ki]
    //     + data->Vc[VX2][kk][kj][ki]*data->Vc[VX2][kk][kj][ki]
    //     + data->Vc[VX3][kk][kj][ki]*data->Vc[VX3][kk][kj][ki]));

    double dt_min_glob;
    MPI_Allreduce(&dt_min, &dt_min_glob, 1, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);

    // only the rank that owns the limiting cell prints
    if(dt_min == dt_min_glob){
        char fname[64]; sprintf(fname, "dtlimit_rank%d.txt", prank);
        FILE *fp = fopen(fname, "a");
        fprintf(fp, "step=%ld dt_min=%e rank=%d cell(%d,%d,%d) rho=%e prs=%e cs=%e vmag=%e\n",
                g_stepNumber, dt_min_glob, prank, ki, kj, kk,
                data->Vc[RHO][kk][kj][ki], data->Vc[PRS][kk][kj][ki],
                sqrt(g_gamma*data->Vc[PRS][kk][kj][ki]/data->Vc[RHO][kk][kj][ki]),
                sqrt(data->Vc[VX1][kk][kj][ki]*data->Vc[VX1][kk][kj][ki]
                   + data->Vc[VX2][kk][kj][ki]*data->Vc[VX2][kk][kj][ki]
                   + data->Vc[VX3][kk][kj][ki]*data->Vc[VX3][kk][kj][ki]));
        fclose(fp);
    }

// print dt_min, local cell, rho, prs, cs, vmag for that cell
       
    /*------------------------------------------------------------------------------------*/

    // if(prank == 0){
    //     double merr = fabs(mgas_aft-mgas_bef)-inj_mass_ssum;
    //     double pxerr = (mxa-mxb)-inj_xmom_sum;
    //     double pyerr = (mya-myb)-inj_ymom_sum;
    //     double pzerr = (mza-mzb)-inj_zmom_sum;

    //     // printLog("DEBUG : gmass of full domain before : %e\n", mgas_bef);
    //     // printLog("DEBUG : gmass of full domain after  : %e\n", mgas_aft);
    //     // printLog("DEBUG : inj_mass_sum value : %e\n", inj_mass_ssum);
    //     // printLog("DEBUG : All errors :: merr : %e, pxerr : %e, pyerr : %e pzerr : %e\n", merr, pxerr, pyerr, pzerr);
    //     // printLog("DEBUG : Sum over px : %e\n", inj_xmom_sum);
    //     // printLog("DEBUG : Sum over py : %e\n", inj_ymom_sum);
    //     // printLog("DEBUG : Sum over pz : %e\n", inj_zmom_sum);

    //     // printLog("DEBUG : mxa value : %e\n", mxa);
    //     // printLog("DEBUG : mxb value : %e\n", mxb);
    //     // printLog("DEBUG : mxa-mxb value : %e\n", mxa-mxb);
    //     // printLog("DEBUG : inj_xmom_sum : %e\n", inj_xmom_sum);
    //     // printLog("DEBUG : (mxa-mxb)-inj_xmom_sum : %e\n", (mxa-mxb)-inj_xmom_sum);

    //     // printLog("DEBUG : mya value : %e\n", mya);
    //     // printLog("DEBUG : myb value : %e\n", myb);
    //     // printLog("DEBUG : mya-myb value : %e\n", mya-myb);
    //     // printLog("DEBUG : inj_ymom_sum : %e\n", inj_ymom_sum);
    //     // printLog("DEBUG : (mya-myb)-inj_ymom_sum : %e\n", (mya-myb)-inj_ymom_sum);

    //     // printLog("DEBUG : mza value : %e\n", mza);
    //     // printLog("DEBUG : mzb value : %e\n", mzb);
    //     // printLog("DEBUG : mza-mzb value : %e\n", mza-mzb);
    //     // printLog("DEBUG : inj_zmom_sum : %e\n", inj_zmom_sum);
    //     // printLog("DEBUG : (mza-mzb)-inj_zmom_sum : %e\n", (mza-mzb)-inj_zmom_sum);

    //     // printLog("DEBUG : total injected momentum : %e\n", inj_mom_sum);
    //     // printLog("DEBUG : p_tot_inj : %e\n", p_tot_inj);
    //     // printLog("DEBUG : dm*sigma_V : %e\n", dm*sigma_V);
    //     // printLog("DEBUG : dm value : %e\n", dm);
    //     // printLog("DEBUG : injected mass: %e\n", inj_mass_ssum);
    //     // printLog("DEBUG : velocity dispersion in km/s : %e\n", (sigma_V*UNIT_VELOCITY)/1.e+5);
    //     // printLog("DEBUG : error in momentum : %e\n", p_tot_inj-inj_mom_sum);
    //     // printLog("DEBUG : for cell = (77,76,76) only : \n");
    //     // printLog("DEBUG : relative values : p_err/(m*sigma_V) = %e\n", fabs(p_cell_777676-inj_p_777676)/(m_cell_777676*sigma_V));
    // }

    Boundary(data, 0, grid);


    /*-----------------------------------------------------------*/
    // Calculating the wind temperature : 
    if(prank == 0){
        FILE *fchk = fopen("consprim_temp_check.txt", g_stepNumber == 0 ? "w" : "a");
        if(g_stepNumber == 0){
            fprintf(fchk, "# %-8s %-6s %-15s %-15s %-15s %-15s %-15s\n",
                    "step", "cell_m", "prs_stored", "prs_recomp", "prs_relerr", "T_wind_K", "rho_code");
        }
        fclose(fchk);
    }
    
    // Place this AFTER Boundary(data, 0, grid) — so Vc is reconverted from the injected Uc
    double mu = 0.623;
    for(int m = 0; m < n; m++){
        int i_loc = (int)inj[m][0] - grid->beg[IDIR] + IBEG;
        int j_loc = (int)inj[m][1] - grid->beg[JDIR] + JBEG;
        int k_loc = (int)inj[m][2] - grid->beg[KDIR] + KBEG;
        if(i_loc < IBEG || i_loc > IEND) continue;
        if(j_loc < JBEG || j_loc > JEND) continue;
        if(k_loc < KBEG || k_loc > KEND) continue;


        double dv = grid->dV[k_loc][j_loc][i_loc];
        /*----------------*/
        if(m == 13){   // host cell
            char fname[64]; sprintf(fname, "host_rank%d.txt", prank);
            FILE *fp = fopen(fname, "a");
            fprintf(fp, "step=%ld rho=%e prs=%e inj_rho=%e inj_E=%e inj_px=%e\n",
                    g_stepNumber,
                    data->Vc[RHO][k_loc][j_loc][i_loc],
                    data->Vc[PRS][k_loc][j_loc][i_loc],
                    inj[m][3]/dv, inj[m][7]/dv, inj[m][4]/dv);
            fclose(fp);
        }
        /*----------------*/
    
        // --- cons-to-prim consistency check ---
        double rho = data->Uc[k_loc][j_loc][i_loc][RHO];
        double mx1 = data->Uc[k_loc][j_loc][i_loc][MX1];
        double mx2 = data->Uc[k_loc][j_loc][i_loc][MX2];
        double mx3 = data->Uc[k_loc][j_loc][i_loc][MX3];
        double eng = data->Uc[k_loc][j_loc][i_loc][ENG];
    
        double vx1 = mx1/rho, vx2 = mx2/rho, vx3 = mx3/rho;
        double kinE = 0.5*rho*(vx1*vx1 + vx2*vx2 + vx3*vx3);
        double prs_recomp = (g_gamma - 1.0)*(eng - kinE);   // what PRS SHOULD be from Uc
    
        double prs_stored = data->Vc[PRS][k_loc][j_loc][i_loc];  // what PLUTO holds in Vc
        double prs_relerr = fabs(prs_recomp - prs_stored)/(fabs(prs_stored) + 1e-30);
    
        // --- wind temperature ---
        double UNIT_PRES = UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY;
        double prs_cgs   = prs_stored * UNIT_PRES;
        double rho_cgs   = rho * UNIT_DENSITY;
        double T_wind    = (prs_cgs/rho_cgs)*(mu*CONST_mp/CONST_kB);   // Kelvin
    
        char fname[64]; sprintf(fname, "consprim_temp_rank%d.txt", prank);
        FILE *fchk = fopen(fname, "a");
        fprintf(fchk, "%-8ld %-6d %-15.6e %-15.6e %-15.6e %-15.6e %-15.6e\n",
                g_stepNumber, m, prs_stored, prs_recomp, prs_relerr, T_wind, rho);
        fclose(fchk);
    }

    
    // static double cumu_inj_mass = 0.0; 
    static double cumu_part_mass_loss = 0.0;
    // cumu_inj_mass += inj_mass_ssum;
    // static double cum_inj_E    = 0.0;
    // ...

    if(g_intStage == 1){                 // guard the accumulation
        cum_inj_mass += inj_mass_ssum;
        cum_inj_px   += inj_xmom_sum;
        cum_inj_py   += inj_ymom_sum;
        cum_inj_pz   += inj_zmom_sum;
        cum_inj_E    += inj_esum;
    }
    // #ifdef PARALLEL
    //     MPI_Bcast(&mass_del, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    // #endif
    // double pmass_ini = -1.0;
    static double pmass_ini_loc = -1.0;
    double pmass_fin_loc = 0.0;
    double dm_actual = 0.0;
    double pmass_ini = 0.0;

    PARTICLES_LOOP(curr, data->PHead){
        p_loc = &(curr->p);
        if(p_loc->id == p_id){
            if(pmass_ini_loc < 0.0){              // note: test pmass_ini_loc, not pmass_ini (see below)
                pmass_ini_loc = p_loc->mass;
            }
            if(g_intStage == 1){                  // only subtract on the first pass, not on retries
                if(p_loc->mass > mass_del) p_loc->mass -= mass_del;
                cumu_part_mass_loss += mass_del;
            }
            pmass_fin_loc = p_loc->mass;
            break;
        }
    }
    double pmass_fin = 0.0;
    double cumu_loss_glob = 0.0;
    MPI_Allreduce(&pmass_fin_loc, &pmass_fin, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
    MPI_Allreduce(&pmass_ini_loc, &pmass_ini,  1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    if(prank == 0){
        double sink_loss  = pmass_ini - pmass_fin;        // mass the sink gave up
        double budget_err = sink_loss - cum_inj_mass;     // should be ~0
    
        FILE *fb = fopen("sink_gas_budget.txt", g_stepNumber == 0 ? "w" : "a");
        if(g_stepNumber == 0){
            fprintf(fb, "# %-8s %-15s %-15s %-15s\n",
                    "step", "sink_loss", "gas_gain", "budget_err");
        }
        fprintf(fb, "%-8ld %-15.6e %-15.6e %-15.6e\n",
                g_stepNumber, sink_loss, cum_inj_mass, budget_err);
        fclose(fb);
    }

    MPI_Allreduce(&cumu_part_mass_loss, &cumu_loss_glob, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

    // if(prank == 0){
    //     double diff = pmass_ini - pmass_fin;
    //     printLog("CHECK: pmass_ini=%e pmass_fin=%e\n", pmass_ini, pmass_fin);
    //     printLog("CHECK: particle_mass_loss=%e, cum_inj_mass=%e\n", diff, cum_inj_mass);
    //     printLog("CHECK: ERROR (init-final)=%e\n", fabs(diff - cum_inj_mass));
    //     printLog("CHECK: ERROR (tracked)=%e\n", fabs(cum_loss_glob - cum_inj_mass));
    // }

    // the only thing is to check the particle mass vs the increased grid mass 


    // printLog("DEBUG rank %d: gbeg=(%d,%d,%d) IBEG=%d IEND=%d target_local=(%d,%d,%d)\n",
    //      prank,
    //      grid->gbeg[IDIR], grid->gbeg[JDIR], grid->gbeg[KDIR],
    //      IBEG, IEND,
    //      target_local_i, target_local_j, target_local_k);
    // printLog("DEBUG rank %d injected into local (%d,%d,%d)\n", prank, i_loc, j_loc, k_loc);
    FreeArray1D((void *) allP); 
    FreeWeights(&W);
    // printLog("DEBUG 14: After Boundary - sink_depo complete\n");

}




