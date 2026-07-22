#include "sink_deposit.h"

void FreeWeights(Weights *w){
  if (w == NULL) return;
  free(w->wt);        w->wt = NULL;
  free(w->vect_wt);   w->vect_wt = NULL;
  w->ns = 0;
}

Weights SinkWeight(Data *data, Grid *grid, int n_stencil, InjRates *R){
    double *x1 = grid->x[IDIR];
    double *x2 = grid->x[JDIR];
    double *x3 = grid->x[KDIR];

    double xp = R->xp[0];
    double yp = R->xp[1];
    double zp = R->xp[2];

    Weights W;

    W.ns = n_stencil;
    W.wt = malloc(sizeof(double[n_stencil][n_stencil][n_stencil]));
    W.vect_wt = malloc(sizeof(double[n_stencil][n_stencil][n_stencil][3]));

    double (*wt)[n_stencil][n_stencil] = (double (*)[n_stencil][n_stencil])W.wt;
    double (*vect_wt)[n_stencil][n_stencil][3] = (double (*)[n_stencil][n_stencil][3])W.vect_wt;

    if (W.wt == NULL || W.vect_wt == NULL) {
        printLog("Memory allocation failed\n");
        QUIT_PLUTO(1);
    }



    /* Stencil size is an INTEGER, it would be odd: 3,5,7,...*/
    int pid;
    // int prank;
    double xcap_pm[n_stencil][n_stencil][n_stencil][3][2];
    // double psi_pm[3][2];
    // double f_pm[3][2];
    int sym_idx = (int)(n_stencil/2.0);
    // MPI_Comm_rank(MPI_COMM_WORLD, &prank);

    
    //first define the global index of the particle
    double dx0 = grid->dx[IDIR][IBEG];
    double dy0 = grid->dx[JDIR][JBEG];
    double dz0 = grid->dx[KDIR][KBEG];

    int global_i = floor((xp - grid->xbeg_glob[IDIR])/dx0);
    int global_j = floor((yp - grid->xbeg_glob[JDIR])/dy0);
    int global_k = floor((zp - grid->xbeg_glob[KDIR])/dz0);

    double pi = 3.141592653589793;

    /*-----------------------------------------------------------------------------*/
    /* SCALAR KERNEL omega_b : SOLID-ANGLE weight (Hopkins eq.2), replacing TSC.
        omega_b ~ Omega_b/4pi is the solid angle the cell subtends as seen from
        the particle. This kernel feeds BOTH:
            - the scalar weight wt[][][]  (mass + energy), built from |vect_wt|, and
            - the Hopkins psi/f_pm tensor machinery below (momentum).
        Using the solid-angle kernel instead of TSC removes the separable-axis
        (face:edge:corner) bias that produced the cross; the Hopkins f_pm then
        balances the +/- directions on top of it.                              */
    /*-----------------------------------------------------------------------------*/
    double A_face = dx0*dx0;          // effective cell face area (uniform grid)
    double omega[n_stencil][n_stencil][n_stencil];            // solid-angle scalar kernel (replaces TSC wt)

    for(int nk = 0; nk < n_stencil; nk++){
        for(int nj = 0; nj < n_stencil; nj++){
            for(int ni = 0; ni < n_stencil; ni++){
                double xi = grid->xbeg_glob[IDIR]+(global_i+ni+0.5-sym_idx)*dx0;
                double yi = grid->xbeg_glob[JDIR]+(global_j+nj+0.5-sym_idx)*dy0;
                double zi = grid->xbeg_glob[KDIR]+(global_k+nk+0.5-sym_idx)*dz0;

                double dxv = xi-xp;
                double dyv = yi-yp;
                double dzv = zi-zp;
                double rmag = sqrt(dxv*dxv+dyv*dyv+dzv*dzv);

                if(rmag < 1.e-12){
                    omega[nk][nj][ni] = 0.0;   // host cell (sink at centre): no solid angle
                } else {
                    omega[nk][nj][ni] = 0.5*(1.0 - 1.0/sqrt(1.0 + A_face/(pi*rmag*rmag)));
                }
            }
        }
    }

    /*-----------------------------------------------------------------------------*/
    /* Hopkins xcap_pm (eqs. 6-8): split the radial unit vector into +/- parts. */
    /*-----------------------------------------------------------------------------*/
    double xsum_p = 0.0, ysum_p = 0.0, zsum_p = 0.0;
    double xsum_m = 0.0, ysum_m = 0.0, zsum_m = 0.0;

    for(int pm = 0; pm < 2; pm++){
        /* pm = 0 : +   ,   pm = 1 : - */
        for(int ni = 0; ni < n_stencil; ni++){
            for(int nj = 0; nj < n_stencil; nj++){
                for(int nk = 0; nk < n_stencil; nk++){
                    double xi = grid->xbeg_glob[IDIR]+(global_i+ni+0.5-sym_idx)*dx0;
                    double yi = grid->xbeg_glob[JDIR]+(global_j+nj+0.5-sym_idx)*dy0;
                    double zi = grid->xbeg_glob[KDIR]+(global_k+nk+0.5-sym_idx)*dz0;

                    double dxv = xi-xp;
                    double dyv = yi-yp;
                    double dzv = zi-zp;

                    double rmag = sqrt(dxv*dxv+dyv*dyv+dzv*dzv);
                    if(rmag < 1.e-12) rmag = 1.e-12;

                    if(pm == 0){
                        xcap_pm[nk][nj][ni][0][pm] = (dxv > 0) ? dxv/rmag : 0.0;
                        xcap_pm[nk][nj][ni][1][pm] = (dyv > 0) ? dyv/rmag : 0.0;
                        xcap_pm[nk][nj][ni][2][pm] = (dzv > 0) ? dzv/rmag : 0.0;

                        /* psi_+ : weighted by the SOLID-ANGLE kernel now (was wt/TSC) */
                        xsum_p += omega[nk][nj][ni]*xcap_pm[nk][nj][ni][0][pm];
                        ysum_p += omega[nk][nj][ni]*xcap_pm[nk][nj][ni][1][pm];
                        zsum_p += omega[nk][nj][ni]*xcap_pm[nk][nj][ni][2][pm];
                    }
                    else{
                        xcap_pm[nk][nj][ni][0][pm] = (dxv < 0) ? dxv/rmag : 0.0;
                        xcap_pm[nk][nj][ni][1][pm] = (dyv < 0) ? dyv/rmag : 0.0;
                        xcap_pm[nk][nj][ni][2][pm] = (dzv < 0) ? dzv/rmag : 0.0;

                        xsum_m += omega[nk][nj][ni]*fabs(xcap_pm[nk][nj][ni][0][pm]);
                        ysum_m += omega[nk][nj][ni]*fabs(xcap_pm[nk][nj][ni][1][pm]);
                        zsum_m += omega[nk][nj][ni]*fabs(xcap_pm[nk][nj][ni][2][pm]);
                    }
                }
            }
        }
        if(pm == 0){
            W.psi_pm[0][pm] = xsum_p;
            W.psi_pm[1][pm] = ysum_p;
            W.psi_pm[2][pm] = zsum_p;
        }
        else{
            W.psi_pm[0][pm] = xsum_m;
            W.psi_pm[1][pm] = ysum_m;
            W.psi_pm[2][pm] = zsum_m;
        }
    }

    // upto this sym_idx introduction is correct, i need to check from after this !!
    /*-----------------------------------------------------------------------------*/
    /* Hopkins f_pm (eq. 11): f^a_+ = sqrt( 0.5 (1 + (psi_-/psi_+)^2) ), etc.     */
    /*-----------------------------------------------------------------------------*/
    for(int a = 0; a < 3; a++){
        for(int pm = 0; pm < 2; pm++){
            double num, den;
            if(pm == 0){ num = W.psi_pm[a][1]; den = W.psi_pm[a][0]; }  // f+ uses psi-/psi+
            else      { num = W.psi_pm[a][0]; den = W.psi_pm[a][1]; }  // f- uses psi+/psi-

            if(den < 1e-30){
                W.f_pm[a][pm] = 1.0;            // no asymmetry to correct
            } else {
                double ratio = num/den;
                W.f_pm[a][pm] = sqrt(0.5*(1.0 + ratio*ratio));
            }
        }
    }

    /*-----------------------------------------------------------------------------*/
    /* Hopkins vector weight (eq. 10): w_b = omega_b * sum_pm (xcap_pm) f_pm.
        Solid-angle omega_b is the scalar prefactor (was TSC wt).                 */
    /*-----------------------------------------------------------------------------*/
    for(int nk = 0; nk < n_stencil; nk++){
        for(int nj = 0; nj < n_stencil; nj++){
            for(int ni = 0; ni < n_stencil; ni++){
                double xpm_sum = 0.0, ypm_sum = 0.0, zpm_sum = 0.0;
                for(int pm = 0; pm < 2; pm++){
                    xpm_sum += xcap_pm[nk][nj][ni][0][pm]*(W.f_pm[0][pm]);
                    ypm_sum += xcap_pm[nk][nj][ni][1][pm]*(W.f_pm[1][pm]);
                    zpm_sum += xcap_pm[nk][nj][ni][2][pm]*(W.f_pm[2][pm]);
                }
                vect_wt[nk][nj][ni][0] = xpm_sum*omega[nk][nj][ni];
                vect_wt[nk][nj][ni][1] = ypm_sum*omega[nk][nj][ni];
                vect_wt[nk][nj][ni][2] = zpm_sum*omega[nk][nj][ni];
            }
        }
    }

    /* normalise so sum|vect_wt| = 1 */
    double norm_vt = 0.0;
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                norm_vt += sqrt(vect_wt[wk][wj][wi][0]*vect_wt[wk][wj][wi][0]
                                + vect_wt[wk][wj][wi][1]*vect_wt[wk][wj][wi][1]
                                + vect_wt[wk][wj][wi][2]*vect_wt[wk][wj][wi][2]);
            }
        }
    }
    if(norm_vt < 1e-30){
        printLog("WARNING: norm_vt underflow (%e) at step %ld - vector weights degenerate\n", norm_vt, g_stepNumber);
        norm_vt = 1e-30;
    }
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                vect_wt[wk][wj][wi][0] /= norm_vt;
                vect_wt[wk][wj][wi][1] /= norm_vt;
                vect_wt[wk][wj][wi][2] /= norm_vt;
            }
        }
    }


    /*-----------------------------------------------------------------------------*/
    /* Scalar weight wt[][][] for MASS + ENERGY, from |vect_wt| (Hopkins eq.12-14:
        Delta m_b = |w_bar_b| m_ej). Host cell |vect_wt| is whatever the tensor
        scheme produced (zero if sink exactly centred, finite if offset). If the
        sink is centred the host gets nothing here; if offset it participates.   */
    /*-----------------------------------------------------------------------------*/
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                wt[wk][wj][wi] = sqrt(vect_wt[wk][wj][wi][0]*vect_wt[wk][wj][wi][0]
                                    + vect_wt[wk][wj][wi][1]*vect_wt[wk][wj][wi][1]
                                    + vect_wt[wk][wj][wi][2]*vect_wt[wk][wj][wi][2]);
            }
        }
    }
    double wsum = 0.0;
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                wsum += wt[wk][wj][wi];
            }
        }
    }
    if(wsum < 1e-30) wsum = 1e-30;
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                wt[wk][wj][wi] /= wsum;
            }
        }
    }
    printLog("Total sum of scalar weight (|vect_wt|, solid-angle): %e (should be 1)\n", 1.0);
    printLog("Total sum of scalar weight(calculated) (|vect_wt|, solid-angle): %e (should be 1)\n", wsum);
    printLog("wt_host = %e\n", wt[sym_idx][sym_idx][sym_idx]);
    


    // MPI_Bcast(&wt[0][0][0], n_stencil*n_stencil*n_stencil, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    // MPI_Bcast(&vect_wt[0][0][0][0], n_stencil*n_stencil*n_stencil*3, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    // MPI_Bcast(&W.psi_pm[0][0], 6, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    // MPI_Bcast(&W.f_pm[0][0], 6, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    // checks: sum|vect_wt| should be 1, component sums should be ~0
    double glob_sum = 0.0, glob_xsum = 0.0, glob_ysum = 0.0, glob_zsum = 0.0;
    for(int wk = 0; wk < n_stencil; wk++){
        for(int wj = 0; wj < n_stencil; wj++){
            for(int wi = 0; wi < n_stencil; wi++){
                glob_sum  += sqrt(vect_wt[wk][wj][wi][0]*vect_wt[wk][wj][wi][0]
                                + vect_wt[wk][wj][wi][1]*vect_wt[wk][wj][wi][1]
                                + vect_wt[wk][wj][wi][2]*vect_wt[wk][wj][wi][2]);
                glob_xsum += vect_wt[wk][wj][wi][0];
                glob_ysum += vect_wt[wk][wj][wi][1];
                glob_zsum += vect_wt[wk][wj][wi][2];
            }
        }
    }



    double p_ratio[3][2];

    #if SINK_DEPOSIT_DEBUG == YES
        int prank;
        MPI_Comm_rank(MPI_COMM_WORLD, &prank);
        if(prank == 0){                      /* printing/file-writing from rank 0 only */
            printLog("DEBUG: glob_sum = %e (should be 1)\n", glob_sum);   /* CHANGED: print the variable */
            //...fpm file block, with p->id added to the row...
            printLog("DEBUG : All component wise global sum should be nearly 0\n");
            printLog("DEBUG : global_xsum = %e\n", glob_xsum);
            printLog("DEBUG : global_ysum = %e\n", glob_ysum);
            printLog("DEBUG : global_zsum = %e\n", glob_zsum);

            for(int a = 0; a < 3; a++){
                for(int pm = 0; pm < 2; pm++){
                    if(pm==0){
                        p_ratio[a][pm] = (W.psi_pm[a][1] > 1e-30) ? W.psi_pm[a][0]/W.psi_pm[a][1] : 1.0;
                    } else {
                        p_ratio[a][pm] = (p_ratio[a][0] > 1e-30) ? 1.0/p_ratio[a][0] : 1.0;
                    }
                }
            }
            FILE *fpms = fopen("fpm_vs_psirat.txt", "a");
            if(g_stepNumber==0){
                fprintf(fpms, "# %-8s %-15s %-15s %-15s %-15s\n","step", "f+", "f-", "p+/p-", "p-/p+");
            }
            for(int a = 0; a < 3; a++){
                fprintf(fpms, "%-8ld %-15.6e %-15.6e %-15.6e %-15.6e\n",
                        g_stepNumber, W.f_pm[a][0], W.f_pm[a][1], p_ratio[a][0], p_ratio[a][1]);
            }
            fclose(fpms);
        }
    #endif

    return W;
}
