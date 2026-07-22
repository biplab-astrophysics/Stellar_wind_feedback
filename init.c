/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful 
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (andrea.mignone@unito.it)
  \date   March 5, 2017
*/
/* ///////////////////////////////////////////////////////////////////// */
#include "pluto.h"

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*! 
 * The Init() function can be used to assign initial conditions as
 * as a function of spatial position.
 *
 * \param [out] v   a pointer to a vector of primitive variables
 * \param [in] x1   coordinate point in the 1st dimension
 * \param [in] x2   coordinate point in the 2nd dimension
 * \param [in] x3   coordinate point in the 3rdt dimension
 *
 * The meaning of x1, x2 and x3 depends on the geometry:
 * \f[ \begin{array}{cccl}
 *    x_1  & x_2    & x_3  & \mathrm{Geometry}    \\ \noalign{\medskip}
 *     \hline
 *    x    &   y    &  z   & \mathrm{Cartesian}   \\ \noalign{\medskip}
 *    R    &   z    &  -   & \mathrm{cylindrical} \\ \noalign{\medskip}
 *    R    & \phi   &  z   & \mathrm{polar}       \\ \noalign{\medskip}
 *    r    & \theta & \phi & \mathrm{spherical} 
 *    \end{array}
 *  \f]
 *
 * Variable names are accessed by means of an index v[nv], where
 * nv = RHO is density, nv = PRS is pressure, nv = (VX1, VX2, VX3) are
 * the three components of velocity, and so forth.
 *
 *********************************************************************** */
{
  // double rho_am_code = 1.0;          // n_am = 1 cm^-3
  // double mu = 0.623;
  // double T_am = 1.e+4;               // warm ISM, T = 10^4 K
  
  // double UNIT_PRS  = UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY;
  
  // double n_am_cgs  = rho_am_code*UNIT_DENSITY/(mu*CONST_mp);
  // double p_am_cgs  = n_am_cgs*CONST_kB*T_am;
  // double p_am_code = p_am_cgs/UNIT_PRS;
  
  // // printLog("pressure(code) value: %e\n", p_am_code);
  // // printLog("p value(cgs): %e\n", p_am_cgs);
  // // printLog("no. density value: %e\n", n_am_cgs);
  // g_gamma = 5.0/3.0;
  
  // v[RHO] = rho_am_code;
  // v[PRS] = p_am_code;
  // v[VX1] = 0.0;
  // v[VX2] = 0.0;
  // v[VX3] = 0.0;
  
  // v[TRC] = 0.0;

  // #if PHYSICS == MHD || PHYSICS == RMHD
  // v[BX1] = 0.0;
  // v[BX2] = 0.0;
  // v[BX3] = 0.0;

  // v[AX1] = 0.0;
  // v[AX2] = 0.0;
  // v[AX3] = 0.0;
  // #endif
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*! 
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
  g_gamma = 5.0/3.0;
  int i,j,k,id_rho,id_vx1,id_vx2,id_vx3,size[3];
  long int offset;
  double r;
  double rho,rho_cl_code = 200;
  double rho_b_code = 0.1;
  double *x1 = grid->x[IDIR];
  double *x2 = grid->x[JDIR];
  double *x3 = grid->x[KDIR];
  double T_b = 1.0e6;
  double T;
  double mu = 0.623;
  double p_b = rho_b_code*CONST_kB*T_b;
  double T_min = 1.0e2;
  double rho_max = mu*CONST_mp*p_b/(CONST_kB*T_min);
  double rho_w_code = 4.28;
  double UNIT_PRES = UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY;
  double p_b_code = p_b/UNIT_PRES;
  double p_w_code = 1.32e-8/UNIT_PRES;
  double r_core = 0.25;

 id_rho = InputDataOpen("fractal_cube_new_density.dbl","grid_ext_file.out"," ",0,CENTER); 
 id_vx1 = InputDataOpen("fractal_cube_vx1.dbl","grid_ext_file.out"," ",0,CENTER);
 id_vx2 = InputDataOpen("fractal_cube_vx2.dbl","grid_ext_file.out"," ",0,CENTER);
 id_vx3 = InputDataOpen("fractal_cube_vx3.dbl","grid_ext_file.out"," ",0,CENTER);


 TOT_LOOP(k,j,i){
   r = (sqrt(pow(x1[i],2.0)+pow(x2[j],2.0)+pow(x3[k],2.0)));
   if(r <= r_core){
      d->Vc[RHO][k][j][i] = rho_cl_code*InputDataInterpolate(id_rho,x1[i],x2[j],x3[k]);
      d->Vc[PRS][k][j][i] = p_b_code;
      d->Vc[VX1][k][j][i] = 1.e5*InputDataInterpolate(id_vx1,x1[i],x2[j],x3[k])/UNIT_VELOCITY;
      d->Vc[VX2][k][j][i] = 1.e5*InputDataInterpolate(id_vx2,x1[i],x2[j],x3[k])/UNIT_VELOCITY;
      d->Vc[VX3][k][j][i] = 1.e5*InputDataInterpolate(id_vx3,x1[i],x2[j],x3[k])/UNIT_VELOCITY; 
    }
   else{
    // if(x1[i] <= -40){
      d->Vc[RHO][k][j][i] = rho_b_code;
      d->Vc[PRS][k][j][i] = p_b_code;
      d->Vc[VX1][k][j][i] = 0.0;
      d->Vc[VX2][k][j][i] = 0.0;
      d->Vc[VX3][k][j][i] = 0.0;

    //AG_W_SF

    // if(x1[i] <= -0.40){
    //   d->Vc[RHO][k][j][i] = rho_w_code;
    //   d->Vc[PRS][k][j][i] = p_w_code;
    //   d->Vc[VX1][k][j][i] = 1.0e8/UNIT_VELOCITY;
    //   d->Vc[VX2][k][j][i] = 0.0;
    //   d->Vc[VX3][k][j][i] = 0.0;
    // }
    // else{
    //   d->Vc[RHO][k][j][i] = rho_b_code;
    //   d->Vc[PRS][k][j][i] = p_b_code;
    //   d->Vc[VX1][k][j][i] = 0.0;
    //   d->Vc[VX2][k][j][i] = 0.0;
    //   d->Vc[VX3][k][j][i] = 0.0;
    // }
  }
}  

InputDataClose(id_rho);
InputDataClose(id_vx1);
InputDataClose(id_vx2);
InputDataClose(id_vx3);

}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/*! 
 *  Perform runtime data analysis.
 *
 * \param [in] d the PLUTO Data structure
 * \param [in] grid   pointer to array of Grid structures  
 *
 *********************************************************************** */
{

}
#if PHYSICS == MHD
/* ********************************************************************* */
void BackgroundField (double x1, double x2, double x3, double *B0)
/*!
 * Define the component of a static, curl-free background 
 * magnetic field.
 *
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 * \param [out] B0 array containing the vector componens of the background
 *                 magnetic field
 *********************************************************************** */
{
   B0[0] = 0.0;
   B0[1] = 0.0;
   B0[2] = 0.0;
}
#endif

/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid) 
/*! 
 *  Assign user-defined boundary conditions.
 *
 * \param [in,out] d  pointer to the PLUTO data structure containing
 *                    cell-centered primitive quantities (d->Vc) and 
 *                    staggered magnetic fields (d->Vs, when used) to 
 *                    be filled.
 * \param [in] box    pointer to a RBox structure containing the lower
 *                    and upper indices of the ghost zone-centers/nodes
 *                    or edges at which data values should be assigned.
 * \param [in] side   specifies the boundary side where ghost zones need
 *                    to be filled. It can assume the following 
 *                    pre-definite values: X1_BEG, X1_END,
 *                                         X2_BEG, X2_END, 
 *                                         X3_BEG, X3_END.
 *                    The special value side == 0 is used to control
 *                    a region inside the computational domain.
 * \param [in] grid  pointer to an array of Grid structures.
 *
 *********************************************************************** */
{ 
  int   i, j, k, nv;
  double  *x1, *x2, *x3;

  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];

  if (side == 0) {    /* -- check solution inside domain -- */
    DOM_LOOP(k,j,i){}
  }

  if (side == X1_BEG){  /* -- X1_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X1_END){  /* -- X1_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X2_BEG){  /* -- X2_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X2_END){  /* -- X2_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X3_BEG){  /* -- X3_BEG boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }

  if (side == X3_END){  /* -- X3_END boundary -- */
    if (box->vpos == CENTER) {
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X1FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X2FACE){
      BOX_LOOP(box,k,j,i){  }
    }else if (box->vpos == X3FACE){
      BOX_LOOP(box,k,j,i){  }
    }
  }
  // int   i, j, k, nv;
  // double  *x1, *x2, *x3;

  // double UNIT_PRES = UNIT_DENSITY*UNIT_VELOCITY*UNIT_VELOCITY;

  // x1 = grid->x[IDIR];
  // x2 = grid->x[JDIR];
  // x3 = grid->x[KDIR];
  // double r;
  // double rho,rho_cl_code = 200;
  // double rho_b_code = 0.1;
  // double T_a = 1.0e6;
  // double T;
  // double mu = 0.623;
  // //double p_a = rho_b_code*CONST_kB*T_a;
  // //double T_min = 1.0e2;
  // //double rho_max = mu*CONST_mp*p_a/(CONST_kB*T_min);
  // double rho_w_code = 0.01;
  // double p_w_code = 5.25e-10/UNIT_PRES;
  // if(side == X1_BEG){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = rho_w_code;
  //       d->Vc[PRS][k][j][i] = p_w_code;
  //       d->Vc[VX1][k][j][i] = 1.0e8/UNIT_VELOCITY;
  //       d->Vc[VX2][k][j][i] = 0.0;
  //       d->Vc[VX3][k][j][i] = 0.0;
  //     }
  //   }
  // }

  // if(side == X1_END){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][k][j][IEND]; 
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][k][j][IEND];
  //       d->Vc[VX1][k][j][i] = d->Vc[VX1][k][j][IEND];
  //       d->Vc[VX2][k][j][i] = d->Vc[VX2][k][j][IEND];
  //       d->Vc[VX3][k][j][i] = d->Vc[VX3][k][j][IEND];
  //       d->Vc[TRC][k][j][i] = d->Vc[TRC][k][j][IEND];
  //       d->Vc[TRC+1][k][j][i] = d->Vc[TRC+1][k][j][IEND];
  //       d->Vc[TRC+2][k][j][i] = d->Vc[TRC+2][k][j][IEND];
  //       if(d->Vc[VX1][k][j][IEND] < 0){
  //         d->Vc[VX1][k][j][i] = 0; 
  //       }
  //       else{
  //         d->Vc[VX1][k][j][i] = d->Vc[VX1][k][j][IEND];
  //       }
  //     }
  //   }
  // }  

  // if(side == X2_BEG){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][k][JBEG][i]; 
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][k][JBEG][i];
  //       d->Vc[VX1][k][j][i] = d->Vc[VX1][k][JBEG][i];
  //       d->Vc[VX2][k][j][i] = d->Vc[VX2][k][JBEG][i];
  //       d->Vc[VX3][k][j][i] = d->Vc[VX3][k][JBEG][i];
  //       d->Vc[TRC][k][j][i] = d->Vc[TRC][k][JBEG][i];
  //       d->Vc[TRC+1][k][j][i] = d->Vc[TRC+1][k][JBEG][i];
  //       d->Vc[TRC+2][k][j][i] = d->Vc[TRC+2][k][JBEG][i];
  //       if(d->Vc[VX2][k][JBEG][i] > 0){
  //         d->Vc[VX2][k][j][i] = 0;
  //       }
  //       else{
  //         d->Vc[VX2][k][j][i] = d->Vc[VX2][k][JBEG][i];
  //       }
  //     }
  //   }
  // }
  
  // if(side == X2_END){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][k][JEND][i]; 
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][k][JEND][i];
  //       d->Vc[VX1][k][j][i] = d->Vc[VX1][k][JEND][i];
  //       d->Vc[VX2][k][j][i] = d->Vc[VX2][k][JEND][i];
  //       d->Vc[VX3][k][j][i] = d->Vc[VX3][k][JEND][i];
  //       d->Vc[TRC][k][j][i] = d->Vc[TRC][k][JEND][i];
  //       d->Vc[TRC+1][k][j][i] = d->Vc[TRC+1][k][JEND][i];
  //       d->Vc[TRC+2][k][j][i] = d->Vc[TRC+2][k][JEND][i];
  //       if(d->Vc[VX2][k][JEND][i] < 0){
  //         d->Vc[VX2][k][j][i] = 0;
  //       }
  //       else{
  //         d->Vc[VX2][k][j][i] = d->Vc[VX2][k][JEND][i];
  //       }
  //     }
  //   }
  // }

  // if(side == X3_BEG){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][KBEG][j][i]; 
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][KBEG][j][i];
  //       d->Vc[VX1][k][j][i] = d->Vc[VX1][KBEG][j][i];
  //       d->Vc[VX2][k][j][i] = d->Vc[VX2][KBEG][j][i];
  //       d->Vc[VX3][k][j][i] = d->Vc[VX3][KBEG][j][i];
  //       d->Vc[TRC][k][j][i] = d->Vc[TRC][KBEG][j][i];
  //       d->Vc[TRC+1][k][j][i] = d->Vc[TRC+1][KBEG][j][i];
  //       d->Vc[TRC+2][k][j][i] = d->Vc[TRC+2][KBEG][j][i];
  //       if(d->Vc[VX2][KBEG][j][i] > 0){
  //         d->Vc[VX2][k][j][i] = 0;
  //       }
  //       else{
  //         d->Vc[VX2][k][j][i] = d->Vc[VX2][KBEG][j][i];
  //       }
  //     }
  //   }
  // }
  
  // if(side == X3_END){
  //   if(box->vpos == CENTER){
  //     BOX_LOOP(box,k,j,i){
  //       d->Vc[RHO][k][j][i] = d->Vc[RHO][KEND][j][i]; 
  //       d->Vc[PRS][k][j][i] = d->Vc[PRS][KEND][j][i];
  //       d->Vc[VX1][k][j][i] = d->Vc[VX1][KEND][j][i];
  //       d->Vc[VX2][k][j][i] = d->Vc[VX2][KEND][j][i];
  //       d->Vc[VX3][k][j][i] = d->Vc[VX3][KEND][j][i];
  //       d->Vc[TRC][k][j][i] = d->Vc[TRC][KEND][j][i];
  //       d->Vc[TRC+1][k][j][i] = d->Vc[TRC+1][KEND][j][i];
  //       d->Vc[TRC+2][k][j][i] = d->Vc[TRC+2][KEND][j][i];
  //       if(d->Vc[VX2][KEND][j][i] < 0){
  //         d->Vc[VX2][k][j][i] = 0;
  //       }
  //       else{
  //         d->Vc[VX2][k][j][i] = d->Vc[VX2][KEND][j][i];
  //       }
  //     }
  //   }
  // }
}

#if BODY_FORCE != NO
/* ********************************************************************* */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*!
 * Prescribe the acceleration vector as a function of the coordinates
 * and the vector of primitive variables *v.
 *
 * \param [in] v  pointer to a cell-centered vector of primitive 
 *                variables
 * \param [out] g acceleration vector
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 *
 *********************************************************************** */
{
  g[IDIR] = 0.0;
  g[JDIR] = 0.0;
  g[KDIR] = 0.0;
}
/* ********************************************************************* */
double BodyForcePotential(double x1, double x2, double x3)
/*!
 * Return the gravitational potential as function of the coordinates.
 *
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 * 
 * \return The body force potential \f$ \Phi(x_1,x_2,x_3) \f$.
 *
 *********************************************************************** */
{
  return 0.0;
}
#endif
