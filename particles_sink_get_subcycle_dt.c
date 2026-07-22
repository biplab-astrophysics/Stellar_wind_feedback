/* /////////////////////////////////////////////// */
/*!
  \brief Compute the subcycle timestep for the sink particles
  
  \author  A. Mandal (amandal@aip.de)
  \date    July 25, 2023
*/

/* /////////////////////////////////////////////// */


#include "pluto.h"

/* ********************************************************************* */
double SinkGetSubcycleDt(Data *d, Grid *grid)
/*!
 *********************************************************************** */
{ 
  // printf("DEBUG: Entered in SinkGetSubCycleDt >>> ");
  fflush(stdout);
  int          i, j, k, np, dir;
  double       local_min_rad, local_max_acc, local_max_vel;
  double       global_min_rad, global_max_acc, global_max_vel;
  double       xpl, ypl, zpl, xpg, ypg, zpg;
  double       Lx, Ly, Lz, dt;
  double       local_dt, global_dt;
  double       *xp_loc, *xp_glob, dx, dy, dz, rad;
  Particle     *allP, *p_loc, *p_glob;
  particleNode *curr;
  long int     np_glob;
  double       min_cell_length = 1.e30;
  double       global_min_dx_dv, local_min_dx;
  
  // printf("DEBUG: Before Boundary call\n"); fflush(stdout);
  Boundary(d, 0, grid);
  // printf("DEBUG: After Boundary call\n"); fflush(stdout);

  dt = g_dt;
  local_dt = g_dt;

  Lx = g_domLength[IDIR];
  Ly = g_domLength[JDIR];
  Lz = g_domLength[KDIR];
  
  // printf("DEBUG: Domain lengths: Lx=%e, Ly=%e, Lz=%e\n", Lx, Ly, Lz); fflush(stdout);

  global_max_vel = 0.0;
  local_max_acc = 0.0;
  local_min_rad = sqrt(Lx*Lx + Ly*Ly + Lz*Lz);
  global_min_dx_dv = 1e99;
  
  allP    = GatherAllParticles(d, grid);
  np_glob = p_nparticles;
  
  // printf("DEBUG: Before DIM_LOOP\n"); fflush(stdout);
  DIM_LOOP(dir) min_cell_length = MIN(min_cell_length,grid->dl_min[dir]);
  // printf("DEBUG: After DIM_LOOP, min_cell_length=%e\n", min_cell_length); fflush(stdout);

  #ifdef PARALLEL
    MPI_Allreduce(&p_nparticles,&np_glob,1,MPI_LONG,MPI_SUM,MPI_COMM_WORLD);
  #endif
  
  // printf("DEBUG: Before PARTICLES_LOOP\n"); fflush(stdout);
  curr = d->PHead;
  PARTICLES_LOOP(curr,d->PHead){
    // printf("DEBUG: Inside particle loop\n"); fflush(stdout);
    p_loc = &(curr->p);
    xp_loc = p_loc->coord;


      // ADD THIS CHECK:
    // printf("DEBUG SubCycle: particle id=%d, cell=[%d,%d,%d]\n",
    //       p_loc->id, p_loc->cell[0], p_loc->cell[1], p_loc->cell[2]);
    // fflush(stdout);
    
    // Validate cell indices
    // if (p_loc->cell[IDIR] < 0 || p_loc->cell[IDIR] >= grid->np_tot[IDIR] || p_loc->cell[JDIR] < 0 || p_loc->cell[JDIR] >= grid->np_tot[JDIR] || p_loc->cell[KDIR] < 0 || p_loc->cell[KDIR] >= grid->np_tot[KDIR]) {
    //   // printf("ERROR: Invalid cell indices! cell=[%d,%d,%d], limits=[%d,%d,%d]\n",
    //   //       p_loc->cell[IDIR], p_loc->cell[JDIR], p_loc->cell[KDIR],
    //   //       grid->np_tot[IDIR], grid->np_tot[JDIR], grid->np_tot[KDIR]);
    //   // fflush(stdout);
    //   // Re-locate the particle
    //   Particles_LocateCell(p_loc->coord, p_loc->cell, grid);
    //   // printf("After re-locate: cell=[%d,%d,%d]\n",
    //   //       p_loc->cell[IDIR], p_loc->cell[JDIR], p_loc->cell[KDIR]);
    //   // fflush(stdout);
    // }
    // Instead of the above commented 
    Particles_LocateCell(p_loc->coord, p_loc->cell, grid);


    local_min_dx  = 1e99;
    local_max_vel = 0.;
    // printf("DEBUG: Before inner DIM_LOOP\n"); fflush(stdout);

    DIM_LOOP(dir){ 
      // printf("DEBUG: dir=%d\n", dir); fflush(stdout);
      local_max_acc = MAX(fabs(p_loc->acc[dir]), local_max_acc);
      // printf("DEBUG: dir=%d, acc accessed OK, local_max_acc=%e\n", dir, local_max_acc); fflush(stdout);
  
      // printf("DEBUG: dir=%d, about to get dx\n", dir); fflush(stdout);
      if (dir == IDIR){
        // printf("DEBUG: Getting IDIR dx, cell[IDIR]=%d\n", p_loc->cell[dir]); fflush(stdout);
        dx = grid->dx[dir][p_loc->cell[dir]];
        // printf("DEBUG: IDIR dx=%e\n", dx); fflush(stdout);
      }else if (dir ==JDIR){
        // printf("DEBUG: Getting JDIR dx, cell[JDIR]=%d\n", p_loc->cell[dir]); fflush(stdout);
        #if GEOMETRY == CARTESIAN || GEOMETRY == CYLINDRICAL
          dx = grid->dx[dir][p_loc->cell[dir]];
        #elif GEOMETRY == POLAR || GEOMETRY == SPHERICAL
          dx = grid->x[IDIR][p_loc->cell[IDIR]]*grid->dx[dir][p_loc->cell[dir]];
        #endif
        // printf("DEBUG: JDIR dx=%e\n", dx); fflush(stdout);
      }else if (dir == KDIR){
        // printf("DEBUG: Getting KDIR dx, cell[KDIR]=%d\n", p_loc->cell[dir]); fflush(stdout);
        #if GEOMETRY == CARTESIAN || GEOMETRY == POLAR
          dx = grid->dx[dir][p_loc->cell[dir]];
        #elif GEOMETRY == CYLINDRICAL || GEOMETRY == SPHERICAL
          dx = grid->x[IDIR][p_loc->cell[IDIR]]*sin(grid->x[JDIR][p_loc->cell[JDIR]])*grid->dx[dir][p_loc->cell[dir]];
        #endif
        // printf("DEBUG: KDIR dx=%e\n", dx); fflush(stdout);
      }


      // printf("DEBUG: dir=%d, about to access speed\n", dir); fflush(stdout);
      #if GEOMETRY == CARTESIAN
      local_max_vel = MAX(fabs(p_loc->speed[dir]),local_max_vel);
      #else      
      local_max_vel = MAX(fabs(p_loc->speed_cart[dir]),local_max_vel);
      #endif
      // printf("DEBUG: dir=%d, speed accessed OK\n", dir); fflush(stdout);
      local_min_dx = MIN(local_min_dx, dx);
      // printf("DEBUG: dir=%d loop iteration complete\n", dir); fflush(stdout);
    }

    if (local_max_vel > 1.e-15){
      global_min_dx_dv = MIN(global_min_dx_dv,local_min_dx/local_max_vel);
    }else{
      global_min_dx_dv = 1e33;
    }
    global_max_vel   = MAX(global_max_vel, local_max_vel);
    
    for (np=0; np<np_glob; np++){
      p_glob = &(allP[np]);
      xp_glob = p_glob->coord;
      
      if (p_loc->id != p_glob->id){
        #if GEOMETRY == CARTESIAN
        dx = xp_loc[IDIR] - xp_glob[IDIR];
        dy = xp_loc[JDIR] - xp_glob[JDIR];
        dz = xp_loc[KDIR] - xp_glob[KDIR];

        #if SINK_BOUNDARY == PERIODIC
          CorrectForPeriodicBC(&dx, &dy, &dz);
        #endif
        
        #else
        TO_CART_COORD(xp_loc[IDIR], xp_loc[JDIR], xp_loc[KDIR],
                      xpl, ypl, zpl);

        TO_CART_COORD(xp_glob[IDIR], xp_glob[JDIR], xp_glob[KDIR],
                      xpg, ypg, zpg);
        dx = xpl - xpg;
        dy = ypl - ypg;
        dz = zpl - zpg;
        #endif
        
        rad = sqrt(DIM_EXPAND(dx*dx, + dy*dy, + dz*dz));
        
        local_min_rad = MIN(rad, local_min_rad);
      }
    }
    // local_min_rad = sqrt(Lx*Lx+Ly*Ly+Lz*Lz);
  }

  
  // Time step based on maxium acceleration
  if (local_min_rad > 1e-15 && local_max_acc > 0.){
    local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*sqrt(local_min_rad/local_max_acc));
  }
  
  
  // Time step based on maximum particle velocity
  if (local_min_rad > 1e-15 && global_max_vel > 0.){
    //local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*0.5*min_cell_length/global_max_vel);
    local_dt = MIN(local_dt, SINK_SUBCYCLE_FACTOR*0.5*global_min_dx_dv);
  }
  
  #ifdef PARALLEL
    MPI_Allreduce(&local_dt,&global_dt,1,MPI_DOUBLE,MPI_MIN,MPI_COMM_WORLD);
  #else
    global_dt = local_dt;
  #endif
  
  dt = global_dt;
  
  FreeArray1D((void *) allP);
  
  return dt;
  
}
