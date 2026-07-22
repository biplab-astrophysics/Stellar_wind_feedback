#define  PHYSICS                        HD
#define  DIMENSIONS                     3
#define  GEOMETRY                       CARTESIAN
#define  BODY_FORCE                     NO
#define  COOLING                        NO
#define  RECONSTRUCTION                 LINEAR
#define  TIME_STEPPING                  RK2
#define  NTRACER                        1
#define  PARTICLES                      PARTICLES_SINK
#define  SELF_GRAV                      NO
#define  SOLVE_POISSON                  NO
#define  USER_DEF_PARAMETERS            0

/* -- physics dependent declarations -- */

#define  DUST_FLUID                     NO
#define  EOS                            IDEAL
#define  ENTROPY_SWITCH                 NO
#define  INCLUDE_LES                    NO
#define  THERMAL_CONDUCTION             NO
#define  VISCOSITY                      NO
#define  RADIATION                      NO
#define  ROTATING_FRAME                 NO

/* -- Sink Particles Options -- */

#define  ACTIVE_SINK                    YES

/* -- Active Sink Particles Option -- */

#define  SINK_TYPE                      STAR
#define  SINK_CREATE                    YES
#define  SINK_ACCRETION                 NO
#define  NBODY_FORCE                    NO
#define  SINK_BODY_FORCE                NO
#define  SINK_TO_GAS_FORCE              NO
#define  GAS_TO_SINK_FORCE              NO
#define  SINK_OUTFLOW                   NO
#define  SINK_MERGING                   NO
#define  SINK_BOUNDARY                  ISOLATED

 /* -- Sink Creation Options -- */

#define  SINK_CHECK_CONVERGING_FLOW     YES
#define  SINK_CHECK_MIN_POT             YES
#define  SINK_CHECK_JEANS_VIRIAL        YES
#define  SINK_CHECK_NEGATIVE_ENERGY     YES
#define  SINK_SYMMETRIC_MERGE           YES

/* -- user-defined parameters (labels) -- */


/* [Beg] user-defined constants (do not change this line) */

#define  UNIT_LENGTH                    (100*CONST_pc)
#define  UNIT_DENSITY                   (0.623*CONST_amu)
#define  UNIT_VELOCITY                  (1.e+7)
#define  SHOCK_FLATTENING                MULTID
#define  FAILSAFE                        NO
#define  MULTIPLE_LOG_FILES              YES
#define  WARNING_MESSAGES                YES

/* [End] user-defined constants (do not change this line) */
