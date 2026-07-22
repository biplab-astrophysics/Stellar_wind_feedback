#ifndef SINK_DEPOSIT_H
#define SINK_DEPOSIT_H

#include "pluto.h"

#ifndef SINK_DEPOSIT_DEBUG
  #define SINK_DEPOSIT_DEBUG  YES     /* YES while validating; NO for production */
#endif
typedef struct{
    int ns;          /* stencil width per dimension (3, 5, ...)   */
    int n;           /* ns^3, convenience                          */
    double *wt;
    double *vect_wt; 
    double psi_pm[3][2];
    double f_pm[3][2];
}Weights;

void FreeWeights(Weights *w);

typedef struct{
    double psi;         /* solution of 1 = psi^2 + 2*beta_psi*psi          */
    double B;    /* kernel-averaged <w v_gas·p_hat>/p_ej term (E8)  */
    double dp_ej;       /* wind momentum available this step, |Δp|         */
    double dE;          /* energy injected this step (for the E-conserving  
                            bookkeeping / verification)                     */
    double dm;          /* mass injected this step                          */
    double dKE;         /* intended kinetic energy after psi correction —  
                            lets you verify energy conservation per step    */
    double v_sink[3];   /* sink/frame velocity used for the moving-gas      
                            correction — you'll need it when you go          
                            frame-correct later       */
}PsiCorr;

typedef struct{
    double dE_dt, dm_dt, fkin;
    double f_host;                 /* host mass/thermal carve-out, e.g. 0.037 */
    double cluster_age;
    double xp[3], vp[3];
} InjRates;

double bisect_sinkfinder(Grid *grid, double xp, int start, int end, int dir, int counter);
Weights SinkWeight(Data *data, Grid *grid, int n_stencil, InjRates *R);
PsiCorr Psi(Data *data, Grid *grid, Weights *W, InjRates *R);
double fkin_lin(double t_myr);
void sink_depo(Data *data, Grid *grid);

#endif