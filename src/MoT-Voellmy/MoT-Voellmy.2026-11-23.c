/*******************************************************************************

  File:   MoT-Voellmy.2026-11-23.c             Dieter Issler, NGI, 2026-11-23

  Simulation of the motion of a gravity mass flow on a surface composed of
  regular quadrangles that project onto rectangles in the horizontal plane.
  In this version, a simplified variant of Fey's cell-centered Method of
  Transport is implemented, where the decomposition according to the
  eigenvectors of the Jacobians of the fluxes is omitted and only the convective
  mode is considered. The scheme is first-order in time.

  The code solves the shallow-water equations with friction, using the
  conservative formulation. The pressure distribution is hydrostatic and the
  earth pressure coefficients are 1. The Voellmy bed friction law is used in
  this version, but this is easy to modify. Entrainment can be included by
  modifying the source term for the flow height and removing the eroded mass
  from the bed.

  The program is started with the name of the command file as argument. In the
  latter, the names of the grid, initialization and output files are specified
  along with all simulation parameters. The grid file has to contain all
  pertinent geometrical information while the distribution of bed depth and
  strength, initial mass and velocity are specified in the initialization file.
  In this version, formatted ASCII input and ASCII or BinaryTerrain 1.3 output
  is used. The time steps are determined adaptively within given bounds. If
  negative flow heights occur, the CFL number is reduced and the time step
  repeated. The computation is limited to the area where the flow exceeds a
  (low) threshold and is stopped when the total flow momentum drops below a
  user-specified threshold value or the maximum simulated time is exceeded.

*******************************************************************************/


/** Compiler flags */
#define GCC
#if defined(__linux__) || defined(__APPLE__)
  #define LINUX
  #define DIRSEP        "/"
  #define ST            "%zu"
  #define ST3           "%3zu"
#endif
#ifdef _WIN32
  #define WINDOWS
  #define DIRSEP        "\\"
  #define ST            "%llu"
  #define ST3           "%3llu"
#endif
#define ST04          "%04d"

/** Code version */
#define VERSION         "2026-11-23"
#define INPUT_VERSION   "2026-11-23"

/** Include files */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>
#include <locale.h>
#include <libgen.h>
#include <stdbool.h>
#include <sys/stat.h>

/** General constants and simple functions */

#define PI          3.1415926536

#define SQ(A)       ((A) * (A))
#define MAX(a,b)    ((a) > (b) ? (a) : (b))
#define MIN(a,b)    ((a) < (b) ? (a) : (b))

#define TRIES_MAX   30              /**< Max. # attempts at memory allocation */
#define TRY_WAIT    3               /**< Wait (s) between allocation attempts */
#define E_COMM_MIN  200.0           /**< Min. comminution energy (J/kg) */

/** The following variables are declared before main(...) to make them
   accessible to other subroutines within the same file, in particular the
   ones responsible for reading the input file and for memory allocation. */

/** File names and handles */

char version[11] = VERSION;         /**< Designation of program version */
char topo_name[512];                /**< Name of avalanche path */
char run_name[512];                 /**< Name of this specific simulation */
char grid_fn[512];                  /**< Name of grid file */
char h_fn[512];                     /**< Name of release depth raster file*/
char u_fn[512];                     /**< Name of initial velocity raster file */
char v_fn[512];                     /**< Name of initial velocity raster file */
char b_fn[512];                     /**< Name of bed depth raster file */
char tauc_fn[512];                  /**< Name of bed shear strength raster file */
char e_comm_fn[512];                /**< Comminution energy raster file */
char mu_s_fn[512];                  /**< Bed frict. coeff. raster file */
char mu_fn[512];                    /**< Dry-friction-coefficient raster file */
char k_fn[512];                     /**< Drag-coefficient raster file */
char coh_fn[512];                   /**< Cohesion raster file */
char nD_fn[512];                    /**< File with forest density nD */
char tD_fn[512];                    /**< File with tree diameter tD */
char tN_fn[512];                    /**< File with tree areal density tN */
char out_fn[512];                   /**< Name of output file */
char max_fn[512];                   /**< Name of file with maximum values */
FILE *gfp;                          /**< Pointer to grid file */


/** Variables concerning the numerics */

const char *fmt;                    /**< w: ESRI_ASCII_Grid, wb: BinaryTerrain */
int    ifv;                         /**< Input File Version (1, 2, 3, ...) */
int    fill_mu = 0;                 /**< Flags for setting variables to */
int    fill_k = 0;                  /**< constant values */
int    fill_coh = 0;
int    fill_b = 0, fill_tauc = 0;
int    fill_e_comm = 0;
int    n_dump;                      /**< Number of time slices written */
double t;                           /**< Simulated time (s) */
double dt;                          /**< Time step (s) */
double dt_min = 0.0001;             /**< Minimum admissible time step */
double dt_max = 0.2;                /**< Maximum admissible time step */
double t_max = 1000.0;              /**< Maximum time for a model run (s) */
double t_dump = 0.0;                /**< Next time for writing field values */
double dt_dump = 1.0;               /**< Write interval for results (s) */
double cfl = 0.7;                   /**< Courant-Friedrichs-Levy number */
double mov_vol;                     /**< Total volume in motion */
double h_min = 0.05;                /**< Minimum flow height in active cells */
double u_min = 0.01;                /**< Minimum flow speed in active cells */
double mom_thr;                     /**< Old stop criterion for flow momentum */
double mom_fraction = 0.05;         /**< New stop criterion for flow momentum */
double mom_max = 0.0;               /**< Running max. of quantity of movement */
char   write_vectors[4];            /**< Switch for writing u, v components */
char   write_max_press[4];          /**< Switch for writing maximum pressure */
char   write_press[4];              /**< Switch for writing press. time slices */
char   header[2048];                /**< Header of output raster files */
char   header_nD[2048];             /**< Header of forest-permeability raster */
char   header_d[2048];              /**< Header of deposit time slices */

/** Grid-related variables */

size_t m;                           /**< Number of grid nodes in W-E direction*/
size_t n;                           /**< Number of grid nodes in S-N direction*/
size_t i_min;                       /**< W boundary of active grid domain */
size_t i_max;                       /**< E boundary of active grid domain */
size_t j_min;                       /**< S boundary of active grid domain */
size_t j_max;                       /**< N boundary of active grid domain */
size_t i_minf, i_maxf;              /**< Forest boundary in i-direction */
size_t j_minf, j_maxf;              /**<   "       "     "  j-direction */
double xllcorner;                   /**< x-coord. lower left corner of grid */
double yllcorner;                   /**< y-coord. lower left corner of grid */
double cellsize;                    /**< Projected size of square cell */
double **dx;                        /**< Oblique W-E length of a cell */
double **dy;                        /**< Oblique S-N length of a cell */
double **dA;                        /**< Oblique area of a cell */

/** Physical constants and material properties */

double g = 9.81;                    /**< Gravitational acceleration (m/s^2) */
double **gx;                        /**< x-comp. of gravitat. acceleration */
double **gy;                        /**< y-comp. of gravitat. acceleration */
double **gz0;                       /**< z-comp. of gravitat. acceleration */
double **gz;                        /**< Bed-normal gravitational acceleration
                                         incl. centrifugal acceleration */
double a_cmax = 0.0;                /**< Limit value for κ·u² in gz (m/s²) */
double **kxx;
double **kxy;                       /**< Components of 2D curvature tensor */
double **kyy;
double **G_xy;                      /**< Rescaled off-diagonal metric tensor */
double rho   = 250.0;               /**< Flow density (kg/m^3) */
double rho_a = 0.0;                 /**< Density of ambient fluid (kg/m^3) */
double rho_b = 200.0;               /**< Bed (snow cover) density */
double rho_d = 200.0;               /**< Deposit density */
double rra = 0.0;                   /**< Ratio ρ_a / ρ */
double rrb = 1.25;                  /**< Ratio ρ / ρ_b */
double rrd = 1.25;                  /**< Ratio ρ / ρ_d */
double sigma = 1.0;                 /**< Factor in Grigorian–Ostroumov model */
double mu_s_g;                      /**< Tangent of snow-cover friction angle */
double mu_g = 0.0;                  /**< Constant bed friction coefficient */
double k_g = 0.0;                   /**< Dimensionless turb. friction coeff. */
double coh_g = 0.0;                 /**< Flow–bed cohesion (Pa) */
double C_sf = 0.005;                /**< Skin-friction drag coefficient (–) */
double C_fd = 1.0;                  /**< Form-drag coefficient (–) */
double kp = 1.0;                    /**< Passive earth-pressure coefficient */
double nD_min = 0.001;              /**< Resid. forest dens. after destruction*/
double MoR = 1.0e10;                /**< Modulus of rupture of trees (Pa) */
double decay_coeff = 0.15;          /**< Tree destruction coefficient (m/s) */
double h_drag = 0.0;                /**< Effect. max. flow depth in drag term */
double k_erod;                      /**< Erosion coefficient à la RAMMS */
double b0_g = 0.0;                  /**< Global initial erodible snow depth */
double tauc_g = 0.0;                /**< Global snow-cover shear strength */
double e_comm_g = 0.0;              /**< Global specific comminution energy */
char   rheology[16];                /**< Type of friction law / rheology */
char   params[9];                   /**< "variable" or "constant" friction? */
int    restart = 0;                 /**< Flag for non-zero initial velocity */
int    pcm = 0;                     /**< Flag for PCM instead of Voellmy drag */
int    para = 0;                    /**< Const./var. friction params. (0/1) */
int    cohesion = 0;                /**< Cohesion model (0/1=cst/2=RAMMS) */
int    forest = 0;                  /**< Drag in forest (0/1) */
int    dyn_surf = 0;                /**< Dynamic surface flag (1/0) */
int    dep = 0;                     /**< Deposition flag (1/0) */
int    eromod;                      /**< Numerical code for erosion model */
int    grad;                        /**< Switch for shear strength profile */
long   utm_code;                    /**< Coded UTM zone, between -60 and 60 */
int    epsg;                        /**< EPSG code for geodetic datum */

/** Field variables, declared as pointers for dynamic memory allocation. */

double **h;                         /**< Flow height field */
double **u;                         /**< x-velocity field */
double **v;                         /**< y-velocity field */
double **s;                         /**< Speed field */
double **p_imp;                     /**< Impact pressure field */
double ***f_old;                    /**< Old values of conserved fields */
double ***f_new;                    /**< Time-stepped values of conserv. flds */
double ***src;                      /**< Area-integrated source terms */
double **d;                         /**< Field of deposition depth (m) */
double **z0;                        /**< Elevation of non-erodible horizon */
double **z;                         /**< Surface elevation incl. snow/deposit */
double **b;                         /**< Snow-cover (bed) depth (m) */
double **tau_c;                     /**< Bed shear strength (Pa) */
double **e_comm;                    /**< Specific comminution energy (J/kg) */
double **coh;                       /**< Cohesion in friction term (Pa) */
double **mu;                        /**< Dry-friction coefficient */
double **k;                         /**< Drag-friction coefficient */
double **mu_s;                      /**< Bed friction coefficient */
double **h_max;                     /**< Field of max. attained flow depths */
double **s_max;                     /**< Field of max. attained flow speeds */
double **p_max;                     /**< Field of max. attained impact press. */
double **u_max;                     /**< Field of max. attained u-velocity */
double **v_max;                     /**< Field of max. attained v-velocity */
double **b_min;                     /**< Minimum bed depth (due to erosion) */
double **d_max;                     /**< Max. deposition depth */
double **nD;                        /**< Field of forest opacity (n·D) */
double **tD;                        /**< Field of avg. tree diameter */
double **decay_const;               /**< Coeff. in tree fall-down rate */
float  *data;                       /**< Array holding data to be written */

/** Subroutines */

double **allocate2(size_t, size_t, char);
                                    /**< Dynamically allocate 2D array */
double ***allocate3(size_t, size_t, size_t, char);
                                    /**< Dynamically allocate 3D array */
void   deallocate2(double **, size_t);
                                    /**< Deallocate 2D array */
void   deallocate3(double ***, size_t, size_t);
                                    /**< Deallocate 3D array */
void   allocate(void);              /**< Dynamically allocate arrays */
void   deallocate(void);            /**< Deallocate dynamic arrays*/
void   str2lc(char *);              /**< Convert string to lowercase */
int    is_number(char *, double *); /**< Tell a number from a file name */
void   read_command_file(char *);   /**< Does what it says! */
void   read_grid_file(void);        /**< Reads DTM into array */
void   update_surface(double **);   /**< Adapts surface to erosion/deposition,
                                         (re-)calculates slope and curvature */
void   read_init_file(void);        /**< Set initial conditions from input */
int    read_raster(char *, double **, double, double, double,  double, int, int);
                                    /**< Read data from AAIGrid file to array */
void   write_data(double, double **, double **, double **, double **,
                  double **, double **, double **, double **, double **,
                  size_t, size_t, size_t, size_t, int, const char *);
                                    /**< Handles output from a time slice */
void   writeout(double **, const char *, const char *, size_t, size_t, size_t,
                size_t, char *, const char *, const char *);
                                    /**< Writes output data to files */
void   primivar(double ***);        /**< Computes primitive variables h,u,v,s
                                         from conserved fields h, hu, hv */
double ***source_terms(void);       /**< Computes source terms mass, momentum */
double find_dt(void);               /**< New time step from CFL condition */
double update_boundaries(double ***);
                                    /**< Determine new active region and
                                         quantity of movement */
void   create_dir(char *, const char *);
                                   /**< Create output directories as needed */


/*******************/
/*                 */
/*  Main function  */
/*                 */
/*******************/

int main(int argc, char *argv[])

{

  char   reason[80];
  size_t i, j, p, q;
  size_t i_min_old, i_max_old;          /**< Active domain boundaries in the */
  size_t j_min_old, j_max_old;          /**< previous time step */
  int    di, dj;
  int    n_step = 0;
  int    repeat_flag;                   /**< Time step needs to be repeated */
  int    stop_code = 0;                 /**< Reason why simulation terminated */
  double aux, auy;                      /**< Auxiliary quantities */
  double dAz;                           /**< Local cell area */
  double H;                             /**< Local flow thickness */
  double U, V;                          /**< Local velocity components */
  double dAx, dAy, dAd;                 /**< Area fluxes to neighboring cells */
  double qhx, qhy, qhd;                 /**< Mass fluxes between cells */
  double qxx, qxy, qxd, qyx, qyy, qyd;  /**< Momentum fluxes to neighbor cells */
  double pWx, pEx, pSy, pNy;            /**< Earth pressure at cell boundaries */
  double F_drive_x, F_drive_y;          /**< Gravity and earth-pressure grad. */
  double F_drive_2, F_fric_2;           /**< Driving & retarding forces squared */
  double dir_cos, dir_sin;
  double mom_tot;                       /**< Approx. total avalanche momentum */
  double t_dmpp = 0.0;                  /**< Time of last write-out */
  double my = 0.0;                      /**< Preliminary value of dry fric. */
  double mu_tot = 0.0;                  /**< Total local dry friction coeff. */
  double vol_rest;                      /**< Own volume left in cell at rest */


  printf("\n");
  printf("*****************************************************************\n");
  printf("*                                                               *\n");
  printf("*  MoT-Voellmy v. %10s                Dieter Issler, NGI  *\n",
         version);
  printf("*                                                               *\n");
  printf("*  Quasi-3D simulation of snow avalanches over complex terrain, *\n");
  printf("*  based on the Voellmy friction law and the cell-centered for- *\n");
  printf("*  mulation of the Method of Transport (with wave effects cur-  *\n");
  printf("*  rently neglected). Various erosion models are implemented.   *\n");
  printf("*  Curvature-induced friction, braking by/breaking of forest as *\n");
  printf("*  well as dynamic surface evolution can be simulated.          *\n");
  printf("*                                                               *\n");
  printf("*****************************************************************\n");
  printf("\n\n");

  if (argc != 2) {
    printf("   Usage:  MoT-Voellmy <input filename>\n\n");
    exit(3);
  }

  /* Set up the calculation. */

  read_command_file(argv[1]);
  read_grid_file();             /* Load z0 and reference raster header. */
  read_init_file();             /* Initializes all field variables, too. */
  printf("   main:  read_init_file completed.\n");

  t = 0.0;
  t_dump = -dt_dump;
  n_dump = 0;
  i_min = j_min = i_min_old = j_min_old = 0;
  i_max = i_max_old = m;                /* m×n nodes, (m-1)×(n-1) cells! */
  j_max = j_max_old = n;
  strncpy(reason, "time limit was reached", 23);
  repeat_flag = 0;              /* repeat initially false   */


  /* Time loop: */

  while (t < t_max) {

    printf("   main:  Step %5d,  t = %8.4f s,  %7.0f m^3,  ["ST","ST
           "]x["ST","ST"]\n",
           n_step, t, mov_vol, i_min, i_max, j_min, j_max);
    if (t >= t_dump + dt_dump && t_max >= dt_dump) {
      write_data(t, h, h, b, d, s, u, v, p_imp, nD,
                 i_min, i_max, j_min, j_max, 1, fmt);
      t_dmpp = t;
      t_dump += dt_dump;
      n_dump++;
    }

    /* Copy f_new to f_old in case time step must be repeated */
    for (i = MIN(i_min, i_min_old); i < MAX(i_max, i_max_old); i++) {
      for (j = MIN(j_min, j_min_old); j < MAX(j_max, j_max_old); j++) {
        /**< NB. f_old is needed in case the timestep needs to be repeated. */
        memcpy(f_old[i][j], f_new[i][j], 3*sizeof(double));

        /* Normal force corrected for curvature effects
           gz limited to values ≧ 0 to prevent lift-off (Hervé Vicari, 2023),
           κ·u² limited by a_cmax to prevent instability */
        if (a_cmax > 0.0) {
          U = u[i][j]; V = v[i][j];
          gz[i][j] = MAX( 0.0,
                          gz0[i][j] + MIN( a_cmax,
                                           kxx[i][j]*U*U + kyy[i][j]*V*V
                                             + 2.0*kxy[i][j]*U*V ) );
        }
      }
    }

    if ((dt = find_dt()) < dt_min) {
      strncpy(reason, "timestep fell below lower bound", 32);
      stop_code = 2;
      printf("   main:  dt set to %.5f s.\n", dt);
      break;                            /* Leave time loop to shut down. */
    }

    src = source_terms();

    for (i = i_min; i < i_max; i++) {

      if (repeat_flag == 1) {
        printf(".");
        for (p = i_min; p < i_max; p++) /* Restore old field values */
          for (q = j_min; q < j_max; q++)
            memcpy(f_new[p][q], f_old[p][q], 3*sizeof(double));
        repeat_flag = 0;                /* Start i-loop again with reduced   */
        i = i_min - 1;                  /* timestep and f_new reset to f_old */
        dt *= 0.8;                      /* by resetting i and `continue'.    */
        if (dt < dt_min) {
          strncpy(reason, "timestep fell below lower bound", 32);
          repeat_flag = -1;             /* Signals failure by setting flag. */
          stop_code = 2;		        /* Use as exit code at shut-down. */
          break;                        /* Break out of i-loop; flag triggers*/
                                        /* break statement below i-loop. */
        }
        continue;                       /* Start the i-loop over again; i is */
                                        /* incremented from i_min-1 to i_min */
      }

      for (j = j_min; j < j_max; j++) {

        /* Quantities used in all field components: */
        di = (u[i][j] >= 0.0 ? 1 : -1);
        dj = (v[i][j] >= 0.0 ? 1 : -1);
        aux = fabs(u[i][j]) * dt;
        auy = fabs(v[i][j]) * dt;
        dAx = aux * (dy[i][j] - auy);   /* Area flowing out in x-direction */
        dAy = auy * (dx[i][j] - aux);   /* Area flowing out in y-direction */
        dAd = aux * auy;                /* Outflow in diagonal direction */
        dAz = dA[i][j];                 /* Area of local cell */
        H = h[i][j];                    /* Local flow thickness */

        /* Bed depth limits erosion, flow depth limits deposition: */
        if (eromod > 0 && src[i][j][0] > 0.0) {     /* Erosion */
          /* Check erosion rate limit: */
          src[i][j][0] = MIN( src[i][j][0], b[i][j]*dAz/(rrb*dt) );
          /* Update erosion reservoir: */
          b[i][j] = MAX(0.0, b[i][j] - src[i][j][0]*rrb*dt/dAz);
          /* MAX(...) used to prevent spurious −0.0 rounding errors.
             Contributed by Hervé Vicari and Callum Tregaskis. */
        }
        else if (dep > 0 && src[i][j][0] < 0) {     /* Deposition */
          /* Check deposition rate limit: */
          src[i][j][0] = MAX( src[i][j][0], -f_old[i][j][0]/dt );
          /* Update deposit reservoir: */
          d[i][j] -= src[i][j][0] * rrd * dt / dAz;
        }
        else src[i][j][0] = 0.0;

        /* Advective mass fluxes: */
        qhx = H * dAx;
        qhy = H * dAy;
        qhd = H * dAd;

        /* Advective momentum fluxes: */
        qxx = qhx * u[i][j];
        qxy = qhy * u[i][j];
        qxd = qhd * u[i][j];
        qyx = qhx * v[i][j];
        qyy = qhy * v[i][j];
        qyd = qhd * v[i][j];

        f_new[i][j][0] -= (qhx + qhy + qhd - src[i][j][0]*dt);
        f_new[i][j][1] -= qxx + qxy + qxd;      /* Flowing out of cell (i,j) */
        f_new[i][j][2] -= qyx + qyy + qyd;

        if ((int) i + di >= 0 && (int) i + di < (int) m) {
          f_new[(size_t) ((int)i+di)][j][0] += qhx; /* Can be ahead or behind */
          f_new[(size_t) ((int)i+di)][j][1] += qxx; /* (i,j) depending on di  */
          f_new[(size_t) ((int)i+di)][j][2] += qyx;
        }
        if ((int) j + dj >= 0 && (int) j + dj < (int) n) {
          f_new[i][(size_t) ((int)j+dj)][0] += qhy;
          f_new[i][(size_t) ((int)j+dj)][1] += qxy;
          f_new[i][(size_t) ((int)j+dj)][2] += qyy;
        }
        if ((int) i + di >= 0 && (int) i + di < (int) m
            && (int) j + dj >= 0 && (int) j + dj < (int) n) {
          f_new[(size_t) ((int)i+di)][(size_t) ((int)j+dj)][0] += qhd;
          f_new[(size_t) ((int)i+di)][(size_t) ((int)j+dj)][1] += qxd;
          f_new[(size_t) ((int)i+di)][(size_t) ((int)j+dj)][2] += qyd;
        }

        /* Test for negative flow heights: */
        if (f_new[i][j][0] < 0.0) {
          repeat_flag = 1;
          break;                        /* Break out of j-loop, start next */
        }                               /* iteration of i-loop. */

        /* Momentum fluxes due to pressure gradients:
           Need to distinguish between empty cells (no pressure transmission),
           non-empty cells in movement (friction forces fully activated), and
           non-empty cells at rest, where the static friction force may or may
           not be fully activated. */

        /* Pressure forces in x-direction */
        if (i > i_min && i < i_max-1) {
          pEx = 0.25 * kp * dy[i+1][j]
                * (gz[i][j]+gz[i+1][j]) * H*h[i+1][j];
          pWx = 0.25 * kp * dy[i][j]
                * (gz[i-1][j]+gz[i][j]) * h[i-1][j]*H;
        }
        /* Von Neumann boundary conditions for outermost cells: */
        else if (i == i_min)
          pWx = pEx = 0.25 * kp * dy[i+1][j]
                      * (gz[i][j]+gz[i+1][j]) * H*h[i+1][j];
        else if (i == i_max-1)
          pEx = pWx = 0.25 * kp * dy[i][j]
                      * (gz[i-1][j]+gz[i][j]) * h[i-1][j]*H;
        /* Include (superfluous) ELSE for sake of some compilers. */
        else
          pEx = pWx = 0.0;

        /* Pressure forces in y-direction */
        if (j > j_min && j < j_max-1) {
          pNy = 0.25 * kp * dx[i][j+1]
                * (gz[i][j]+gz[i][j+1]) * H*h[i][j+1];
          pSy = 0.25 * kp * dx[i][j]
                  * (gz[i][j-1]+gz[i][j]) * h[i][j-1]*H;
        }
        /* Von Neumann boundary conditions for outermost cells: */
        else if (j == j_min)
          pSy = pNy = 0.25 * kp * dx[i][j+1]
                      * (gz[i][j]+gz[i][j+1]) * H*h[i][j+1];
        else if (j == j_max-1)
          pNy = pSy = 0.25 * kp * dx[i][j]
                      * (gz[i][j-1]+gz[i][j]) * h[i][j-1]*H;
        /* Include (superfluous) ELSE for sake of some compilers */
        else
          pNy = pSy = 0.0;

        /* Test whether non-empty cells at rest will start moving.
           If s[i][j] > u_min, src[i][j][1..2] contain the gravity force,
           treat it explicitly here if s[i][j] ≦ u_min. */

        if (s[i][j] > u_min) {          /* Avalanche moving in cell */
          f_new[i][j][1] += (pWx - pEx + src[i][j][1]) * dt;
          f_new[i][j][2] += (pSy - pNy + src[i][j][2]) * dt;
        }
        else {                          /* Flow presently arrested in cell */
          /* Gravity and pressure gradient combined */
          F_drive_x = gx[i][j] * f_old[i][j][0] + pWx - pEx;
          F_drive_y = gy[i][j] * f_old[i][j][0] + pSy - pNy;
          F_drive_2 = SQ(F_drive_x) + SQ(F_drive_y)
                      + 2.0 * G_xy[i][j] * F_drive_x * F_drive_y;

          /* Is dry friction fully activated? If not, the driving and
             resisting forces cancel and there is no need to add to f_new.
             Include resistance from trees and cohesion if appropriate. */
          my = (para == 0 ? mu_g : mu[i][j]);
          mu_tot = (forest == 0 ? my : my + 1.25*nD[i][j]*H);
          F_fric_2 = (cohesion == 0
                        ? SQ(mu_tot * gz[i][j] * f_old[i][j][0])
                        : (cohesion == 1
                             ? SQ(mu_tot * gz[i][j] * f_old[i][j][0]
                                  + coh[i][j] * dAz)    /* A la AvaFrame */
                             : SQ(mu_tot * gz[i][j] * f_old[i][j][0]
                                  + (coh[i][j] > 0.0
                                       ? (1.0-my) * coh[i][j] * dAz
                                         * ( 1.0 - exp(-gz[i][j]*H/coh[i][j]) )
                                       : 0.0)
                                 )                      /* RAMMS formulation */
                          )
                     );

          if (F_drive_2 > F_fric_2) {   /* Cell starts moving again */
            dir_cos = F_drive_x / sqrt(F_drive_2);
			dir_sin = F_drive_y / sqrt(F_drive_2);
			f_new[i][j][1] += (F_drive_x - dir_cos*sqrt(F_fric_2)) * dt;
            f_new[i][j][2] += (F_drive_y - dir_sin*sqrt(F_fric_2)) * dt;
          }
          else {
            /* True arrest: dissipate the remaining sub-threshold momentum of
               the cell (and with deposition, deposit its remaining material),
               i.e. what it held at the start of the time step less what has
               flowed out of it. What flows in from its neighbours is kept: it
               arrives before or after this point, depending on the order of
               the sweep. */
            vol_rest = f_old[i][j][0] - (qhx + qhy + qhd - src[i][j][0]*dt);
            f_new[i][j][1] -= f_old[i][j][1] - (qxx + qxy + qxd);
            f_new[i][j][2] -= f_old[i][j][2] - (qyx + qyy + qyd);
            if (dep == 1) {
              f_new[i][j][0] -= vol_rest;
              d[i][j] += vol_rest * rrd / dAz;
            }
          }
        }
      }
    }

    if (repeat_flag == -1) break;       /* Break out of time loop */

    /* If the momentum vector in a cell reverses direction, arrest
       the cell unless the new direction is downhill */
    for (i = i_min; i < i_max; i++) {
      for (j = j_min; j < j_max; j++) {
        if (f_old[i][j][1]*f_new[i][j][1]
                + f_old[i][j][2]*f_new[i][j][2] < 0.0
            && f_new[i][j][1]*gx[i][j] + f_new[i][j][2]*gy[i][j] < 0.0) {
          if (dep == 1) {
            d[i][j] += f_new[i][j][0] * rrd / dA[i][j];
            f_new[i][j][0] = 0.0;
          }
          f_new[i][j][1] = f_new[i][j][2] = 0.0;
        }
      }
    }

    /* Update surface elevation for dynamic bed computation */
    if (dyn_surf) {
      for (i = i_min; i < i_max; i++)
        for (j = j_min; j < j_max; j++)
          /* Add bed layer and deposited layer to surface. */
          z[i][j] = z0[i][j] + (b[i][j] + d[i][j]) * g / gz0[i][j];
      update_surface(z);
    }

    /* Save boundaries, then update them and test if avalanche still moves */
    i_min_old = i_min, i_max_old = i_max;
    j_min_old = j_min, j_max_old = j_max;
    primivar(f_new);
    mom_tot = update_boundaries(f_new);
    if ( ( (ifv >= 4 && mom_tot < mom_fraction*mom_max)
           || (ifv <= 3 && mom_tot < mom_thr) )
         && (n_step > 10) ) {
        strncpy(reason, "avalanche has stopped or left the domain", 43);
        stop_code = 1;
        break;                            /* Break out of time loop. */
    }

    /* Update time: */
    t += dt;
    n_step++;
  }
  printf("   main:  Finished time loop.\n");

  /* End of time loop */

  /* Write out last time step only if there is new data! */
  if (t > t_dmpp && t_max >= dt_dump)
    write_data(t, d, h, b, d, s, u, v, p_imp, nD, 0, m, 0, n,
               1, fmt);

  /* Write maximum fields over entire simulation (incl. deposit depth). */
  write_data(t, d, h_max, b_min, d_max, s_max, u_max, v_max, p_max, nD,
             0, m, 0, n, 2, fmt);

  deallocate();
  printf("\n   Simulation terminated because %s.\n\n", reason);

  exit(stop_code);

}

/**********************/
/*  End of main(...)  */
/**********************/


/*******************/
/*                 */
/*  primivar(...)  */
/*                 */
/*******************/

/** Computes the primitive variables h, u, v from the conservative quantities
   h dA, h u dA, h v dA. Also, the speed s is computed for a non-orthogonal
   coordinate system. */

void primivar(double ***f)

{
  size_t i, j;
  double aux1, aux2;

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      aux1 = 1.0 / dA[i][j];
      aux2 = (f[i][j][0] > 0.0 ? 1.0 / MAX(f[i][j][0], h_min*dA[i][j]) : 0.0);
      h[i][j] = f[i][j][0] * aux1;

      if (h[i][j] >= h_min) {
        u[i][j] = f[i][j][1] * aux2;
        v[i][j] = f[i][j][2] * aux2;
      }
      else                              /* Prevent shoot-off effects */
        u[i][j] = v[i][j] = f[i][j][1] = f[i][j][2] = 0.0;

      p_imp[i][j] = MAX(0.0, SQ(u[i][j]) + SQ(v[i][j])
                             + 2.0*G_xy[i][j]*u[i][j]*v[i][j]);
      s[i][j] = sqrt(p_imp[i][j]);
      p_imp[i][j] *= (0.001*rho);           /* Pressures in kPa */
    }
  }
}

/**************************/
/*  End of primivar(...)  */
/**************************/


/***********************/
/*                     */
/*  source_terms(...)  */
/*                     */
/***********************/

/** Computes source terms in the equations for the conservative fields.
   For the erosion rate in the TJEM model, note that tau_c is scaled with
   the flow density in read_init_file(). */

double ***source_terms(void)

{
  size_t i, j;
  int    variant;
  double speed, dir_cos, dir_sin;
  double H, sqrtH;                      /* (Square root of) local flow depth */
  double dhdx, dhdy;                    /* Local components of ∇h */
  double tau_b;                         /* Specific bed shear stress */
  double tau_f = 0.0;                   /* Equiv. forest resistance stress */
  double tau_s;                         /* Specific surface shear stress */
  double tau_c_loc;                     /* Specific local bed shear strength */
  double mu_loc, k_loc;                 /* Including forest effects */
  double co_loc;                        /* Local value of cohesion */
  double hs = 0.0;                      /* Snow cover depth for torque */
  double bend_mom;                      /* Bending moment on tree */
  double dp;                            /* Pressure à la Grigorian–Ostroumov */
  double U, V, gxy;                     /* Local velocity, off-diag. metric */
  double dbdx, dbdy;                    /* Change of snow depth in x, y-dir. */
  double calpha, salpha, talpha;        /* Cosine, sine, tangent of snow surface
                                           slope angle in flow direction */

  variant = 4*pcm + 2*para + forest;    /* 0: Voellmy, constant, no forest
                                           1: Voellmy, constant, with forest
                                           2: Voellmy, variable, no forest
                                           3: Voellmy, variable, with forest
                                           4: PCM, constant, no forest
                                           5: PCM, constant, with forest
                                           6: PCM, variable, no forest
                                           7: PCM, variable, with forest */
  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {

      /* Local values that will come in handy: */
      speed = s[i][j];
      H = h[i][j];
      U = u[i][j];
      V = v[i][j];
      sqrtH = sqrt(H);
      gxy = G_xy[i][j];
      if (cohesion)
        co_loc = coh[i][j];

      tau_b = tau_f = tau_s = 0.0;


      /* Set friction parameters and compute shear stress at flow bottom */

      if (variant % 4 < 2) {            /* Spatially constant friction */
        mu_loc = mu_g;
        k_loc  = k_g;
      }
      else {                            /* Spatially variable friction */
        mu_loc = mu[i][j];
        k_loc  = k[i][j];
      }

      /* Option to increase the Voellmy drag term by a factor so that it does
         not vanish if the flow depth becomes excessive in channelized areas.
         No changes as h → 0, but as h → ∞, the drag deceleration is like for
         h = h_drag.
         This correction must be applied before forest effects are added. */
      if (pcm != 1 && h_drag > 0.0 && variant < 4)
        k_loc /= (1.0 - exp(-h_drag / MAX(H, h_min)));

      /* Cohesion can be added either as in com1DFA or in RAMMS */
      if (cohesion == 1)                /* com1DFA */
        tau_b += co_loc;
      else if (cohesion == 2)           /* RAMMS */
        tau_b += (co_loc > 0.0
                    ? (1.0-mu_loc) * co_loc*(1.0-exp(-gz[i][j]*H/co_loc))
                    : 0.0);
        /* Need to modify the Coulomb friction force as well! */


      /* Maximum shear stress at the bottom of the flow and shear strength
         of bed including Coulombic contribution. This must be computed before
         adding the braking effect of forest. */

      if (variant < 4)                  /* Voellmy friction law */
        tau_b += mu_loc*gz[i][j]*H + k_loc*SQ(speed);
      else                              /* PCM friction law */
        tau_b += (mu_loc*gz[i][j] + k_loc*SQ(speed)) * H;


      /* Erosion term:
         grad = 0:  snow-cover strength assumed constant with depth,
         grad = 1:  vertical strength gradient is spatially constant,
         grad = 2:  vertical strength gradient is read from file. */
      if (eromod == 2 || eromod == 4 || eromod == 5)  /* TJEM, GOEM, CEEM */
        tau_c_loc = (grad == 2 ? tau_c[i][j] + mu_s[i][j]*gz[i][j]*H
                               : (grad == 1 ? tau_c[i][j] + mu_s_g*gz[i][j]*H
                                            : tau_c[i][j]));
      else
        tau_c_loc = 0.0;                /* To avoid compiler warnings */

      switch(eromod) {

        case 0 :                /* No erosion */
          src[i][j][0] = 0.0;
          break;

        case 1 :                /* κ-u erosion model */
          if (H > h_min && speed > 1.0)
            src[i][j][0] = k_erod * speed * dA[i][j];
          else
            src[i][j][0] = 0.0;
          break;

        case 2 :                /* Tangential-jump erosion model */
          /* Erosion rate prop. to the excess of rheological stress over bed
             shear strength: */
          src[i][j][0] = (speed > 10.0*u_min && H > 10.0*h_min ? \
                          MAX(0.0, tau_b - tau_c_loc) * dA[i][j] / speed : \
                          0.0);
          /* In the TJEM, the bed shear stress is limited to τ_c if erodible
             bed material is present: */
          if (src[i][j][0] > 0.0 && b[i][j] > 0.0)
            tau_b = MIN(tau_c_loc, tau_b);
          break;

        case 3 :                /* com1DFA erosion model (AvaFrame) */
          /* There are no indicative values quoted in the com1DFA manual, but
             one may assume that e_comm is roughly 100 times larger than typical
             values of μ·g_z·h + k·u², i.e., in the range 200–10,000 m²/s². */
          if (H > h_min && speed > 1.0)
            src[i][j][0] = speed * dA[i][j] / e_comm[i][j] \
                           * (mu[i][j]*gz[i][j]*H + k[i][j]*SQ(speed));
          else
            src[i][j][0] = 0.0;
          break;

        case 4 :                /* Grigorian–Ostroumov  (GOEM) */
          /* Gradient of snow surface relative to terrain: */
          dbdx = (i > 0 && i < m-1 ? 0.5 * (b[i+1][j]-b[i-1][j]) / dx[i][j] \
                                   : (i == 0 ? (b[1][j]-b[0][j]) / dx[0][j] \
                                             : (b[m-1][j]-b[m-2][j])/dx[m-2][j]
                                     )
                 );
          dbdy = (j > 0 && j < n-1 ? 0.5 * (b[i][j+1]-b[i][j-1]) / dy[i][j] \
                                   : (j == 0 ? (b[i][1]-b[i][0]) / dy[i][0] \
                                             : (b[i][n-1]-b[i][n-2])/dy[i][n-2]
                                     )
                 );
          /* Slope angle of snow surface rel. to terrain in flow direction: */
          talpha = ((U + V*gxy)*dbdx + (V + U*gxy)*dbdy) / MAX(0.01, speed);
          calpha = 1.0 / sqrt(1.0 + SQ(talpha));
          salpha = talpha * calpha;
          /* Excess pressure dp and strength τ_c are scaled by ρ! */
          dp = MAX(0.0, gz[i][j]*H*calpha + k_erod*SQ(speed)*salpha \
                        - tau_c[i][j]);
          src[i][j][0] = sigma * sqrt(dp) * dA[i][j] * calpha;
          break;

        case 5 :                /* CEEM: Comminution-energy entrainment model */
          /* Erosion rate prop. to the excess of rheological stress over bed
             shear strength */
          src[i][j][0] = MAX(0.0, (tau_b - tau_c_loc) * dA[i][j] * speed
                                  / (SQ(speed) + e_comm[i][j]));
          /* In the CEEM, the bed shear stress is limited to a value between
             τ_c and τ_f if erodible bed material is present */
          if (src[i][j][0] > 0.0 && b[i][j] > 0.0)
            tau_b = (tau_b*e_comm[i][j] + tau_c_loc*SQ(speed)) \
                    / (SQ(speed) + e_comm[i][j]);
          break;

        default :               /* To satisfy purists... */
          printf("\n   Erosion model #%d not implemented. STOP!\n\n", eromod);
          exit(29);
      }


      /* If forest effects are to be accounted for, add them now */
      if (variant % 2 == 1) {
        tau_f = nD[i][j] * H * (1.25*gz[i][j]*H + 0.50*SQ(speed));
      }


      /* Approximate surface shear stress (form and skin-friction drag).
         As in Bing 2 and BingClaw, the form drag is simplified by assuming
         that only the upwind area is relevant, i.e., u·∇h < 0.
         ∇h is evaluated between cell edges using the geometric mean. */
      if (rho_a > 0.0) {
        if (i > 0 && i < m-1)
          dhdx = (sqrt(h[i+1][j]) - sqrt(h[i-1][j])) * sqrtH / dx[i][j];
        else if (i == 0)
          dhdx = (h[1][j] - h[0][j]) / dx[0][j];
        else if (i == m-1)
          dhdx = (h[m-1][j] - h[m-2][j]) / dx[m-1][j];
        else                             /* To prevent compiler warning */
          dhdx = 0.0;
        if (j > 0 && j < n-1)
          dhdy = (sqrt(h[i][j+1]) - sqrt(h[i][j-1])) * sqrtH / dy[i][j];
        else if (j == 0)
          dhdy = (h[i][1] - h[i][0]) / dy[i][0];
        else if (j == n-1)
          dhdy = (h[i][n-1] - h[i][n-2]) / dy[i][n-1];
        else                             /* To prevent compiler warning */
          dhdy = 0.0;
        tau_s = (C_sf*speed - C_fd*MIN((dhdx*U + dhdy*V), 0.0)) * 0.5*rra*speed;
      }
      else
        tau_s = 0.0;


      /* Finally, add forest resistance and stress on upper surface to
         momentum sources */
      tau_b += (tau_f + tau_s);
      if (speed > u_min) {              /* Friction opposing flow direction */
        dir_cos = u[i][j] / speed;
        dir_sin = v[i][j] / speed;
        src[i][j][1] = (gx[i][j]*H - dir_cos*tau_b) * dA[i][j];
        src[i][j][2] = (gy[i][j]*H - dir_sin*tau_b) * dA[i][j];
      }
      else {                            /* speed ≦ u_min treated in main()! */
        src[i][j][1] = src[i][j][2] = 0.0;
      }


      /* What is the fate of the forest?
         forest=0: no forest; forest=1: braking effect, can be destroyed
         (BUT: RCF v2020-06-23: Forest is unconditionally indestructible).
         If forest density is below residual value, do nothing. Otherwise: */

      if ((ifv > 1) && (forest == 1) && (nD[i][j] > nD_min)) {
        /* If no erosion, assume 1.0 m snow depth for moment calculation: */
        hs = (eromod > 0 ? b[i][j] : 1.0);

        /* Check whether the forest in the cell is still intact: */
        if (decay_const[i][j] <= 0.0) {         /* No destruction yet */
          /* Compare bending moment on average tree to its strength, the
             moment (π/32)·MoR·D³ at which the bending stress at the outer
             fibres of a round trunk reaches the modulus of rupture: */
          bend_mom = 0.25 * rho * (SQ(speed) + 2.5*gz[i][j]*H)
                     * tD[i][j] * H * (H + 2.0*hs);
          if (bend_mom > PI/32.0 * MoR * tD[i][j]*tD[i][j]*tD[i][j])
            /* Tree breaks or is uprooted. Estimate time for it to fall and
               lose braking effect on avalanche: */
            decay_const[i][j] = decay_coeff / tD[i][j];
        }
      }
    }                                   /* End of j-loop */
  }                                     /* End of i-loop */

  /* Modify forest density where decay_const[i][j] > 0 */
  if (ifv > 1 && forest == 1) {
    for (i = i_minf; i < i_maxf; i++) {
      for (j = j_minf; j < j_maxf; j++) {
        /* Approximate an exponential decay by first two terms: */
        nD[i][j] *= MAX(0.0, 1.0 - decay_const[i][j]*dt);
      }
    }
  }

  return(src);
}

/******************************/
/*  End of source_terms(...)  */
/******************************/


/******************/
/*                */
/*  find_dt(...)  */
/*                */
/******************/

/** The time step is computed on the basis of the maximum velocity of the
   forward "acoustic" wave. Note that source terms have the potential to
   "empty" a cell more quickly; the main routine checks for this and repeats
   a time step with reduced dt if necessary. */

double find_dt(void)

{
  size_t i, j;
  double aux;

  dt = 1000.0;

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      aux = MAX(sqrt(SQ(u[i][j])+SQ(v[i][j])) + sqrt(gz[i][j]*h[i][j]), u_min);
      dt = MIN(cfl * MIN(dx[i][j], dy[i][j]) / aux,  dt);
    }
  }
  dt = MIN(dt, dt_max);

  return(dt);
}

/*************************/
/*  End of find_dt(...)  */
/*************************/


/****************************/
/*                          */
/*  update_boundaries(...)  */
/*                          */
/****************************/

/** This function is called to (i) determine whether the flow has effectively
   stopped, (ii) update the fields of maximum values, and (iii) determine the
   "active" region of the computational domain, i.e., the smallest rectangle
   outside of which the flow height or the speed are below user-specified
   thresholds and no broken trees are still falling. (One row of cells is
   added in every direction around the flow to prevent spurious effects.) */

double update_boundaries(double ***f)

{
  size_t i, j;
  int    west = (int) m, east = 0, south = (int) n, north = 0;
  double mom = 0.0, speed, vol_min;

  mov_vol = 0.0;
  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      vol_min = h_min * dA[i][j];
      speed = s[i][j];

      /* Boundaries of active domain */
      if (f[i][j][0] > vol_min && speed > u_min) {
        west  = MIN(west,  (int) i-1);
        east  = MAX(east,  (int) i+1);
        south = MIN(south, (int) j-1);
        north = MAX(north, (int) j+1);
        mov_vol += f[i][j][0];
      }

      /* Maximum fields, written to file(s) at end of run. Note u_max, v_max
         are components of max. speed and not actual max(u) and max(v). */
      h_max[i][j] = MAX(h_max[i][j], h[i][j]);
      if (speed > s_max[i][j]) {
        s_max[i][j] = speed;
        u_max[i][j] = u[i][j];
        v_max[i][j] = v[i][j];
        p_max[i][j] = 0.001 * rho * SQ(speed);
      }
      mom += speed * f[i][j][0];

      if (eromod > 0)                   /* Update erodible snow depth */
        b_min[i][j] = MIN(b[i][j], b_min[i][j]);
      if (dep > 0)
        d_max[i][j] = MAX(d[i][j], d_max[i][j]);
    }
  }

  if (west > east || south > north) {
    /* Fallback: keep wet cells active so flow can accelerate from rest */
    for (i = 0; i < m; i++) {
      for (j = 0; j < n; j++) {
        if (f[i][j][0] > h_min * dA[i][j]) {
          west  = MIN(west,  (int) i-1);
          east  = MAX(east,  (int) i+1);
          south = MIN(south, (int) j-1);
          north = MAX(north, (int) j+1);
        }
      }
    }
  }

  /* Broken trees fall only inside the active domain (source_terms), so it
     also covers the cells whose trees are still falling */
  if ((ifv > 1) && (forest == 1)) {
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        if (decay_const[i][j] > 0.0 && nD[i][j] > nD_min) {
          west  = MIN(west,  (int) i);
          east  = MAX(east,  (int) i);
          south = MIN(south, (int) j);
          north = MAX(north, (int) j);
        }
  }

  i_min = (size_t) MAX(0, west);
  i_max = MIN(m, (size_t) east + 1);    /* m×n nodes, (m−1)×(n−1) cells */
  j_min = (size_t) MAX(0, south);
  j_max = MIN(n, (size_t) north + 1);

  mom_max = MAX(mom_max, mom);          /* Update global variable mom_max */

  return mom;                           /* Return instant. qty. of movement */
}

/***********************************/
/*  End of update_boundaries(...)  */
/***********************************/


/*************************/
/*                       */
/*  read_grid_file(...)  */
/*                       */
/*************************/

/** Reads the grid file and computes the needed geometrical information. */

void read_grid_file(void)

{
  char   nodeline[1024], xll[10], yll[10];
  int    lest = 0;
  short  shorty;
  float  floaty;
  double doubl, NaN;

  if ((gfp = fopen(grid_fn, "r")) == NULL) {
    printf("   read_grid_file:  Failed to open %s. STOP!\n\n", grid_fn);
    exit(30);
  }

  /* Read the header, which will be used in the output files: */
  lest += fscanf(gfp, "ncols "ST"\nnrows "ST"\n%9s %lf\n%9s %lf\n",
                 &m, &n, xll, &xllcorner, yll, &yllcorner);
  lest += fscanf(gfp, "cellsize %lf\nNODATA_value %lf\n", &cellsize, &NaN);
  if (lest != 8) {
    printf("\n   read_grid_file:  Incorrect grid file header. STOP!\n\n");
    exit(31);
  }

  if (!strcmp(xll, "xllcenter"))            /* If necessary, convert from */
    xllcorner -= (0.5*cellsize);            /* cell center to cell corner */
  if (!strcmp(yll, "yllcenter"))            /* coordinates */
    yllcorner -= (0.5*cellsize);

  if (!strncmp(fmt, "wb", 2)) {         /* BinaryTerrain */
    strncpy(header, "binterr1.3", 11);
    memcpy(header+10, &m, 4);               /* bth.xdim */
    memcpy(header+14, &n, 4);               /* bth.ydim */
    shorty = (short) 4;
    memcpy(header+18, &shorty, 2);          /* bth.datasize */
    shorty = (short) 1;
    memcpy(header+20, &shorty, 2);          /* bth.fp_flag  */
    memcpy(header+22, &shorty, 2);          /* bth.horiz_unit */
    shorty = (short) utm_code;
    memcpy(header+24, &shorty, 2);          /* bth.utm */
    shorty = (short) epsg;
    memcpy(header+26, &shorty, 2);          /* bth.epsg */
    memcpy(header+28, &xllcorner, 8);       /* bth.W_ext */
    doubl = xllcorner + (double) m * cellsize;
    memcpy(header+36, &doubl, 8);           /* bth.E_ext */
    memcpy(header+44, &yllcorner, 8);       /* bth.S_ext */
    doubl = yllcorner + (double) n * cellsize;
    memcpy(header+52, &doubl, 8);           /* bth.N_ext */
    shorty = (short) 0;
    memcpy(header+60, &shorty, 2);          /* bth.prj_flag */
    floaty = (float) 1.0;
    memcpy(header+62, &floaty, 4);          /* bth.scale */
    strncpy(header+66, "MoT-Voellmy "VERSION, 24);
    strncpy(header+150, " s", 3);           /* Time units */

    if (forest > 0)                     /* Forest needs special handling */
      memcpy(header_nD, header, 512);   /* on output */
    if (dep > 0)                        /* Deposit time slices are written */
      memcpy(header_d, header, 512);    /* over the entire grid */
  }
  else {                                /* ESRI ASCII Grid */
    sprintf(header, "ncols        "ST"\nnrows        "ST"\nxllcorner    %f\n",
            m, n, xllcorner);
    sprintf(nodeline, "yllcorner    %f\ncellsize     %f\nNODATA_value -9999\n",
            yllcorner, cellsize);
    strcat(header, nodeline);

    if (forest > 0)                     /* Forest needs special handling */
      strcat(header_nD, header);        /* on output */
    if (dep > 0)                        /* Deposit time slices are written */
      strcat(header_d, header);         /* over the entire grid */
  }

  fclose(gfp);

  /* Allocate all dynamic arrays and read the z-coordinates: */
  allocate();

  if (read_raster(grid_fn, z0, xllcorner, yllcorner, cellsize, -9998.9, 0, 0)
      < 0) {
    printf("   read_grid_file:  Value out of bound in %s. STOP!\n\n", grid_fn);
    exit(41);
  }

  update_surface(z0);                   /* Compute area, slope and curvature */

  printf("   read_grid_file:     Completed.\n");

}

/***************************/
/* End of read_grid_file() */
/***************************/


/*************************/
/*                       */
/*  update_surface(...)  */
/*                       */
/*************************/

/** Compute slope and curvature components for given surface. */

void update_surface(double **Z)

{
  size_t i, j;
  double aux, auy, auz, auzsq, dZdX, dZdY;
  double d2ZdX2, d2ZdY2, d2ZdXY;
  double cs2 = SQ(cellsize);
  double gsq;							/* For testing */

  /* Calculate the quantities that are used in the simulation: */

  for (i = 0; i < m; i++)
    for (j = 0; j < n; j++) {
      /* Slope angles and cell sizes */
      if (i == 0)
        dZdX = (Z[1][j] - Z[0][j]) / cellsize;    /* ∂Z/∂X */
      else if (i == m-1)
        dZdX = (Z[m-1][j] - Z[m-2][j]) / cellsize;
      else
        dZdX = 0.5 * (Z[i+1][j]-Z[i-1][j]) / cellsize;
      if (j == 0)
        dZdY = (Z[i][1] - Z[i][0]) / cellsize;    /* ∂Z/∂Y */
      else if (j == n-1)
        dZdY = (Z[i][n-1] - Z[i][n-2]) / cellsize;
      else
        dZdY = 0.5 * (Z[i][j+1] - Z[i][j-1]) / cellsize;
      auzsq = 1.0 + SQ(dZdX) + SQ(dZdY);
      auz = sqrt(auzsq);
      aux = sqrt(1.0 + SQ(dZdX));
      auy = sqrt(1.0 + SQ(dZdY));
      dx[i][j] = cellsize * aux;
      dy[i][j] = cellsize * auy;
      gx[i][j] = -g * dZdX * aux / auzsq;
      gy[i][j] = -g * dZdY * auy / auzsq;
      gz0[i][j] = g / auz;      /* Count normal component of gravity positive */
      gz[i][j] = gz0[i][j];     /* Will be modified for centripetal acceler. */
      dA[i][j] = cs2 * auz;

      /* Off-diagonal element of metric tensor (normalized for use with
         physical instead of contravariant velocity components) – thus this
         is actually the cosine between x- and y-directions and not Gxy. */
      G_xy[i][j] = dZdX * dZdY / (aux*auy);

      /* Test whether this gives back the correct magnitude of g: */
      if (fabs((gsq = SQ(gz[i][j]) + SQ(gx[i][j]) + SQ(gy[i][j])
                      + 2.0*G_xy[i][j]*gx[i][j]*gy[i][j]) - SQ(g)) > 0.0001)
        printf("   "ST3", "ST3":  |g| = %5.3f m/s²\n", i, j, sqrt(gsq));

      /* Curvature tensor */
      if ((i == 0) || (i == m-1))
        d2ZdX2 = 0.0;                   /* ∂²Z/∂X² */
      else
        d2ZdX2 = (Z[i+1][j] + Z[i-1][j] - 2.0*Z[i][j]) / SQ(cellsize);
      if ((j == 0) || (j == n-1))
        d2ZdY2 = 0;                     /* ∂²Z/∂Y² */
      else
        d2ZdY2 = (Z[i][j+1] + Z[i][j-1] - 2.0*Z[i][j]) / SQ(cellsize);
      if ((i == 0) || (i == m-1) || (j == 0) || (j == n-1))
        d2ZdXY = 0.0;                   /* ∂²Z/∂X∂Y */
      else
        d2ZdXY = (Z[i+1][j+1] + Z[i-1][j-1] - Z[i+1][j-1] - Z[i-1][j+1])
                 / (4.0 * SQ(cellsize));
      kxx[i][j] = d2ZdX2 / (SQ(aux)*auz);
      kyy[i][j] = d2ZdY2 / (SQ(auy)*auz);
      kxy[i][j] = d2ZdXY / (aux*auy*auz);
    }
}

/***************************/
/* End of update_surface() */
/***************************/


/*************************/
/*                       */
/*  read_init_file(...)  */
/*                       */
/*************************/

/** Reads the initialization file(s) containing all the start values. */

void read_init_file(void)

{
  size_t i, j;
  int    ec;                            /* Flag for successful reading */
  double cs2 = SQ(cellsize);


  /* Release area and release depth (compulsory file) */
  ec = read_raster(h_fn, h, xllcorner, yllcorner, cellsize, 0.0, 0, 1);
  if (ec == 1) {
    printf("   read_init_file:     No file for release depth. STOP!\n");
    exit(40);
  }
  else if (ec < 0) {
    printf("   read_init_file:     Value out of bound in %s. STOP!\n", h_fn);
    exit(41);
  }

  /* Initial velocities in x and y-direction (assume 0 if file not present). */
  ec =  read_raster(u_fn, u, xllcorner, yllcorner, cellsize, -9999, 0, 1);
  if (ec > 0)
    printf("   read_init_file:     Could not read initial u velocity.\n");
  else if (ec < 0) {
    printf("   read_init_file:     Value out of bound in %s. STOP!\n", u_fn);
    exit(41);
  }
  ec += read_raster(v_fn, v, xllcorner, yllcorner, cellsize, -9999, 0, 1);
  if (ec > 0)
    printf("   read_init_file:     Could not read initial v velocity.\n");
  else if (ec < 0) {
    printf("   read_init_file:     Value out of bound in %s. STOP!\n", v_fn);
    exit(41);
  }


  /* Preparation for tracking deposition (not implemented yet) */
  if (dep > 0) {
    ;
  }

  /* Erodible snow depth ... */
  if (eromod > 0) {
    if (fill_b == 0) {
      ec = read_raster(b_fn, b, xllcorner, yllcorner, cellsize, 0.0, 1, 1);
      if (ec == 1) {
        printf("   read_init_file:     No file for erodible snow depth!\n");
        exit(42);
      }
      else if (ec < 0) {
        printf("   read_init_file:     Value out of bound in %s!\n", b_fn);
        exit(41);
      }
    }
    else {                              /* Global value given in RCF */
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          b[i][j] = b0_g;
    }
  }

  /* ... and erodibility */             /* All except RAMMS and AvaFrame */
  if (eromod == 2 || eromod > 3) {
    if (fill_tauc == 0) {
      printf("   read_init_file:     Read bed shear strength file...  ");
      ec = read_raster(tauc_fn, tau_c, xllcorner, yllcorner, \
                       cellsize, 0.0, 0, 1);
      if (ec == 1) {
        printf("   read_init_file:     No file for bed shear strength!\n");
        exit(43);
      }
      else if (ec < 0) {
        printf("   read_init_file:     Value out of bound in %s!\n", tauc_fn);
        exit(41);
      }
    }
    else {                              /* Global value given in RCF */
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          tau_c[i][j] = tauc_g;
    }
    /* Scale tau_c by flow density and prevent too small values */
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        tau_c[i][j] = MAX(tau_c[i][j]/rho, 0.1);    /* Units m²/s² */
  }

  /* Specific comminution energy for AvaFrame and CEEM */
  if (eromod == 3 || eromod == 5) {
    printf("   Specific comminution energy for AvaFrame and CEEM...\n");
    if (fill_e_comm == 0) {
      printf("   read_init_file:     Read comminution energy file...  ");
      ec = read_raster(e_comm_fn, e_comm, xllcorner, yllcorner, cellsize,
                       E_COMM_MIN, 1, 1);
      if (ec == 1) {
        printf("   read_init_file:     No file for comminution energy!\n\n");
        exit(43);
      }
    }
    else {
      printf("   read_init_file:     Global comminution energy %.2f J/kg\n",
             e_comm_g);
      if (e_comm_g < E_COMM_MIN) {      /* Same bound as for a raster */
        printf("   Warning:  Comminution energy raised to %.2f J/kg.\n",
               E_COMM_MIN);
        e_comm_g = E_COMM_MIN;
      }
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          e_comm[i][j] = e_comm_g;
    }
    printf("                                                        ...done\n");
  }

  /* If bed friction angle is spatially varying, read it from file */
  if (eromod > 1 && grad == 2) {
    printf("   read_init_file:     About to read μ_s file...  ");
    ec = read_raster(mu_s_fn, mu_s,  xllcorner, yllcorner, cellsize, 0.0, 0, 1);
    if (ec == 1) {
      printf("   read_init_file:     No file for bed friction coefficient.\n");
      exit(44);
    }
    else if (ec < 0) {
      printf("   read_init_file:     Value out of bound in %s.\n", mu_s_fn);
      exit(41);
    }
    printf("done.\n");
  }
  else if (eromod > 1) {                /* Constant friction angle of bed */
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        mu_s[i][j] = mu_s_g;
  }


  /* Embed the release area in the snowcover if avalanche starts from rest.
     N.B. z0 is vertical coordinate, h is measured perpendicular to surface. */
  if (!restart) {
    if (eromod == 0) {                  /* Subtract release depth from z0 */
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          z0[i][j] -= (h[i][j] * g / gz[i][j]);
      update_surface(z0);               /* Compute new slope/curvature */
    }
    else if (eromod && !dyn_surf) {     /* Add b0 to z0, subtract h0 */
      for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) {
          z0[i][j] += ((b[i][j] - h[i][j]) * g / gz[i][j]);
          if (h[i][j] > 0.0)            /* No erodible snow in release area */
            b[i][j] = 0.0;
        }
      }
      update_surface(z0);               /* Compute new slope/curvature */
    }
    else if (eromod && dyn_surf) {
    /* With evolving geometry, the flow runs on the surface z: the non-erodible
       horizon z0 with the erodible snow cover on it. main() updates z and the
       surface geometry at every time step to account for erosion/deposition. */
      for (i = 0; i < m; i++) {
        for (j = 0; j < n; j++) {
          if (h[i][j] > 0.0) {          /* In release area */
            z0[i][j] += ((b[i][j] - h[i][j]) * g / gz[i][j]);
            b[i][j] = 0.0;              /* No erodible snow in release area */
            z[i][j] = z0[i][j];
          }
          else                          /* Outside release area */
            z[i][j] = z0[i][j] + b[i][j] * g / gz0[i][j];
        }
      }
      update_surface(z);                /* Compute new slope/curvature on z */
    }
  }


  /* Friction parameters */
  if (fill_mu == 0) {                   /* Variable coefficients from file */
    ec = read_raster(mu_fn, mu, xllcorner, yllcorner, cellsize, 0.0, 0, 1);
    if (ec > 0) {
      printf("   read_init_file:     Missing file for mu.\n\n");
      exit(13);
    }
    else if (ec < 0) {
      printf("   read_init_file:     Out-of-bound value in %s.\n\n", mu_fn);
      exit(41);
    }
  }

  if (fill_k == 0) {                    /* Variable coefficients from file */
    ec = read_raster(k_fn, k, xllcorner, yllcorner, cellsize, 0.0, 0, 1);
    if (ec > 0) {
      printf("   read_init_file:     Missing file for k.\n\n");
      exit(13);
    }
    else if (ec < 0) {
      printf("   read_init_file:     Out-of-bound value in %s.\n\n", k_fn);
      exit(41);
    }
  }

  if (cohesion > 0 && fill_coh == 0) {
    ec = read_raster(coh_fn, coh, xllcorner, yllcorner, cellsize, 0.0, 0, 1);
    if (ec > 0) {
      printf("   read_init_file:     Missing file for cohesion.\n\n");
      exit(13);
    }
    else if (ec < 0) {
      printf("   read_init_file:     Out-of-bound value in %s.\n\n", coh_fn);
      exit(41);
    }
  }

  /* If some friction parameter(s) is/are constant, fill array */
  if (fill_mu > 0 || fill_k > 0 || fill_coh > 0) {
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++) {
        if (fill_mu)
          mu[i][j]  = mu_g;
        if (fill_k)
          k[i][j]   = k_g;
        if (fill_coh)
          coh[i][j] = coh_g;
      }
  }

  if (cohesion)                         /* Scale cohesion with flow density */
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        coh[i][j] /= MAX(0.1, rho);


  /* Forest parameters: forest density or tree-number dens.×diameter, diameter.
     Note that the input file refers to horizontally projected area in ha.
     tN is read into array nD, will be multiplied by tD below. Input files of
     v2020-06-23 (ifv = 1) do not specify file for tree diameter. */
  if (forest > 0) {
    if (ifv < 5)                        /* ifv = 1...4, ifv > 0 is guaranteed */
      ec = read_raster(nD_fn, nD, xllcorner, yllcorner, cellsize, 0.0, 1, 1);
    else                                /* ifv ≧ 5 */
      ec = read_raster(tN_fn, nD, xllcorner, yllcorner, cellsize, 0.0, 1, 1);
    if (ec > 0) {
      printf("   read_init_file:     Missing file for nD or tN.\n");
      exit(47);
    }
    else if (ec < 0) {
      printf("   read_init_file:     Negative value in tree density data.\n");
      exit(41);
    }

    if (ifv > 1) {
      ec = read_raster(tD_fn, tD, xllcorner, yllcorner, cellsize, 1.0, 1, 1);
      if (ec > 0) {
        printf("   read_init_file:     Missing file for tD.\n");
        exit(47);
      }
      else if (ec < 0) {
        printf("   read_init_file:     Out-of-bound value in %s.\n", tD_fn);
        exit(41);
      }
    }

    /* Correct tree density from horizontal to inclined area and from 1/ha
       to 1/m², tree diameter from cm to m. If tN was read, multiply it
       with tD to get nD (ifv ≧ 5). Find boundary of forested area. */
    i_minf = m;
    j_minf = n;
    i_maxf = j_maxf = 0;
    for (i = 0; i < m; i++) {
      for (j = 0; j < n; j++) {
        if (ifv > 1) {
          tD[i][j] *= 0.01;                                 /* cm —> m */
          decay_const[i][j] = 0.0;                          /* Standing */
        }
        if (ifv < 5)
          nD[i][j] *= (1.0e-4 * cs2 / dA[i][j]);            /* ha —> m² */
        else                            /* nD = tN×tD for ifv>4 */
          nD[i][j] *= (1.0e-4 * tD[i][j] * cs2 / dA[i][j]); /* ha —> m² */
        /* Determine bounding rectangle of forested area */
        if (nD[i][j] > 0.0) {
          i_minf = MIN(i, i_minf);
          i_maxf = MAX(i, i_maxf);
          j_minf = MIN(j, j_minf);
          j_maxf = MAX(j, j_maxf);
        }
      }
    }
    if (i_minf == m) {                  /* No trees: the box is the grid */
      i_minf = j_minf = 0;
      i_maxf = m;
      j_maxf = n;
    }
    else {                              /* Non-inclusive upper boundaries */
      i_maxf++;
      j_maxf++;
    }
  }

  /* Impenetrable areas */
  /* Not implemented yet! */

  /* Initialize the conservative field variables: */
  mov_vol = 0.0;
  for (i = 0; i < m; i++) {
    for (j = 0; j < n; j++) {
      f_new[i][j][0] = h[i][j] * dA[i][j];
      f_new[i][j][1] = f_new[i][j][0] * u[i][j];
      f_new[i][j][2] = f_new[i][j][0] * v[i][j];
      if (eromod > 0)
        b_min[i][j] = b[i][j];
      mov_vol += f_new[i][j][0];
      /* Initialize erosion rate to 0 here so that it need not be computed
         again in each timestep when running without erosion. */
      src[i][j][0] = 0.0;
      if (dep > 0)
        d_max[i][j] = 0.0;
    }
  }

  printf("   read_init_file:     Completed.\n\n");
}

/***************************/
/* End of read_init_file() */
/***************************/


/********************/
/*                  */
/* read_raster(...) */
/*                  */
/********************/

/** Opens an AAIGrid raster file and reads its content into an array, doing
    some consistency checks and eliminating values below a threshold. The
    parameter 'modify' allows to replace invalid values by lower threshold.
    Returns 1 if the file cannot be opened, -1 if a value is below the
    threshold and 'modify' is not set, 0 otherwise. */

int read_raster(char *raster_fn, double** X, double xll, double yll,
                double cs, double min_val, int modify, int pass)
{
  FILE   *ifp;
  char   xstr[10], ystr[10];            /* Check xllcorner or xllcenter? */
  size_t mr, nr;
  size_t i, j;
  int    mod_flag = 0;                  /* Counts # of modified values */
  double xll_read, yll_read, cs_read, nan, fval;

  /* Open raster file for reading. */
  if ((ifp = fopen(raster_fn, "r")) == NULL) {
    printf("   read_raster:        Could not open file %s.\n", raster_fn);
    return 1;
  }

  /* Read file header and check values for consistency. */
  if (fscanf(ifp, "ncols "ST" nrows "ST" %9s %lf %9s %lf \
             cellsize %lf NODATA_value %lf\n",
             &mr, &nr, xstr, &xll_read, ystr, &yll_read, &cs_read, &nan) != 8) {
    printf("   Error reading header of file %s. STOP!\n\n", raster_fn);
    exit(50);
  }

  if (!strcmp(xstr, "xllcenter")) {      /* If necessary, convert cell */
    xll_read -= (0.5*cellsize);          /* center to cell corner coordinates */
    yll_read -= (0.5*cellsize);
  }

  if (pass > 0 && (mr != m || nr != n || fabs(cs_read - cs) > 0.0001
                   || fabs(xll_read - xll) > 0.001
                   || fabs(yll_read - yll) > 0.001)) {
    printf("   read_raster:  Contradiction in header data of %s. STOP!\n",
           raster_fn);
    printf("      m="ST", mr="ST";  n="ST", nr="ST";  cs=%.4f, csr=%.4f\n",
           m, mr, n, nr, cs, cs_read);
    printf("      xll = %.4f,  xllr = %.4f;  yll = %.4f,  yllr = %.4f\n",
           xll, xll_read, yll, yll_read);
    exit(51);
  }

  /* Read data one by one. */
  for (j = 0; j < n; j++) {
    for (i = 0; i < m; i++) {
      if (fscanf(ifp, "%lf", &fval) != 1) {
        printf("   Error reading data from file %s at ("ST","ST").\n\n",
               raster_fn, i, n-1-j);
        fclose(ifp);
        exit(52);
      }
      if (fval >= min_val)
        X[i][n-1-j] = fval;
      else if (modify) {
        X[i][n-1-j] = min_val;
        mod_flag++;
      }
      else {
        printf("   read_raster:  Reading %s.\n", raster_fn);
        printf("                 Value at ("ST","ST") is %.5f < %.5f.\n\n",
               i, n-1-j, fval, min_val);
        fclose(ifp);
        return -1;
      }
    }
  }
  fclose(ifp);
  if (mod_flag)
    printf("   read_raster:  Increased %d values to %f.\n", mod_flag, min_val);

  return 0;
}

/***************************/
/* End of read_raster(...) */
/***************************/


/*********************/
/*                   */
/*  write_data(...)  */
/*                   */
/*********************/

/* This function prepares the header for the output files and calls
   writeout() repeatedly to produce the result files for timeslices and
   for the maximum values at the end of the simulation.
   To facilitate writing the deposit depth at the end (pass == 2), a separate
   argument **h_dep is required, which can be a dummy field for pass == 1
   since it will not be used. */

void write_data(double tid, double **h_dep, double **hf, double **bs,
                double **dp, double **speed, double **uvel, double **vvel,
                double **p_shk, double **nDt, size_t imin, size_t imax,
                size_t jmin, size_t jmax, int pass, const char *formt)

{
  size_t i, j, di, dj, dif, djf;
  float  tempus;
  double westend,   eastend,   southend,   northend;
  double westend_f, eastend_f, southend_f, northend_f;
  char   line[1024], suf[16];           /* Temp. variable for ASCII format */
  time_t now;                           /* Date and time of run */

if (imax <= imin || jmax <= jmin) {
  printf("   write_data:  Nothing to print.\n");
  return;
}
  di = imax - imin;                     /* Number of cells in x-direction */
  dj = jmax - jmin;                     /* Number of cells in y-direction */

  westend  = xllcorner + (double) imin * cellsize;
  eastend  = xllcorner + (double) (imin + di) * cellsize;
  southend = yllcorner + (double) jmin * cellsize;
  northend = yllcorner + (double) (jmin + dj) * cellsize;

  dif = i_maxf - i_minf;                /* Forest cells in x-direction */
  djf = j_maxf - j_minf;                /* Forest cells in y-direction */
  westend_f  = xllcorner + (double) i_minf * cellsize;
  eastend_f  = xllcorner + (double) (i_minf + dif) * cellsize;
  southend_f = yllcorner + (double) j_minf * cellsize;
  northend_f = yllcorner + (double) (j_minf + djf) * cellsize;

  tempus = (float) tid;

  /* Prepare the header */

  if (!strncmp(formt, "wb", 2)) {       /* BinaryTerrain format */
    memcpy(header+146, &tempus,   sizeof(float));
    memcpy(header+ 10, &di,       4);       /* bth.xdim */
    memcpy(header+ 14, &dj,       4);       /* bth.ydim */
    memcpy(header+ 28, &westend,  8);       /* bth.W_ext */
    memcpy(header+ 36, &eastend,  8);       /* bth.E_ext */
    memcpy(header+ 44, &southend, 8);       /* bth.S_ext */
    memcpy(header+ 52, &northend, 8);       /* bth.N_ext */
    now = time(NULL);
    strftime(header+90, 24, "%Y-%m-%d %H:%M:%S %z", localtime(&now));

    if (dep > 0) {                      /* Entire grid, set in read_grid_file */
      memcpy(header_d+146, &tempus, sizeof(float));
      strftime(header_d+90, 24, "%Y-%m-%d %H:%M:%S %z", localtime(&now));
    }

    if (forest) {
      memcpy(header_nD+146, &tempus,     sizeof(float));
      memcpy(header_nD+ 10, &dif,        4);     /* bth.xdim */
      memcpy(header_nD+ 14, &djf,        4);     /* bth.ydim */
      memcpy(header_nD+ 28, &westend_f,  8);     /* bth.W_ext */
      memcpy(header_nD+ 36, &eastend_f,  8);     /* bth.E_ext */
      memcpy(header_nD+ 44, &southend_f, 8);     /* bth.S_ext */
      memcpy(header_nD+ 52, &northend_f, 8);     /* bth.N_ext */
      now = time(NULL);
      strftime(header_nD+90, 24, "%Y-%m-%d %H:%M:%S %z", localtime(&now));
    }
  }
  else {                                /* ESRI ASCII Grid format */
    snprintf(header, 511,
             "ncols        "ST"\nnrows        "ST"\nxllcorner    %.1f\n",
             di, dj, westend);
    snprintf(line, 1023, "yllcorner    %.1f\ncellsize     %.2f\n",
            southend, cellsize);
    strncat(header, line, 1024);
    sprintf(line, "NODATA_value -9999\n");
    strncat(header, line, 1024);

    if (forest) {
      snprintf(header_nD, 511,
               "ncols        "ST"\nnrows        "ST"\nxllcorner    %.1f\n",
               dif, djf, westend_f);
      sprintf(line, "yllcorner    %.1f\ncellsize     %.2f\n",
              southend_f, cellsize);
      strncat(header_nD, line, 1024);
      sprintf(line, "NODATA_value -9999\n");
      strncat(header_nD, line, 1024);
    }
  }

  /* Call writeout repeatedly to write the files */

  if (pass == 1) {                  /* Write timeslice of the fields */
    printf("   write_data:  Output "ST04" at time %7.2f s... ", n_dump,
           (double) tempus);
    /* Flow depth */
    snprintf(suf, sizeof(suf), "_h_"ST04, n_dump);
    writeout(h, suf, formt, imin, imax, jmin, jmax, header,
             "h -- Flow depth (m)            ", "5.2");
    /* Speed */
    snprintf(suf, sizeof(suf), "_s_"ST04, n_dump);
    writeout(speed, suf, formt, imin, imax, jmin, jmax, header,
             "s -- Flow speed (m/s)          ", "6.2");
    /* Write snow cover depth only if erosion was specified */
    if (eromod > 0) {
      snprintf(suf, sizeof(suf), "_b_"ST04, n_dump);
      writeout(bs, suf, formt, imin, imax, jmin, jmax, header,
               "b -- Erodible snow depth (m)   ", "5.3");
    }
    /* Write deposition only if it is activated */
    if (dep > 0) {
      snprintf(suf, sizeof(suf), "_d_"ST04, n_dump);
      writeout(dp, suf, formt, 0, m, 0, n, header_d,
               "d -- Deposit depth (m)         ", "6.3");
    }
    /* Write files for u, v only if requested */
    if (!strncmp(write_vectors, "yes", 4)) {
      snprintf(suf, sizeof(suf), "_u_"ST04, n_dump);
      writeout(uvel, suf, formt, imin, imax, jmin, jmax, header,
               "u -- x-velocity (m/s)          ", "7.2");
      snprintf(suf, sizeof(suf), "_v_"ST04, n_dump);
      writeout(vvel, suf, formt, imin, imax, jmin, jmax, header,
               "v -- y-velocity (m/s)          ", "7.2");
    }
    /* Write pressure only if requested */
    if (!strncmp(write_press, "yes", 4)) {
      snprintf(suf, sizeof(suf), "_p_"ST04, n_dump);
      writeout(p_shk, suf, formt, imin, imax, jmin, jmax, header,
               "p -- impact pressure (kPa)     ", "7.2");
    }
    /* Write forest density nD only if forest effects are included.
       Need to write nD over entire forest area to see remaining forest. */
    if (forest > 0) {
      snprintf(suf, sizeof(suf), "_n_"ST04, n_dump);
      writeout(nDt, suf, formt, i_minf, i_maxf, j_minf, j_maxf, header_nD,
               "nD -- braking effect (1/m)     ", "7.4");
    }
  }

  else if (pass == 2) {             /* Write fields of maximum values */
    printf("   write_data:  Write maximum values of fields...");
    if (!strncmp(formt, "wb", 2)) {           /* BinaryTerrain format */
      /* Set simulation time to INFINITY: */
      tempus = INFINITY;                /* Is defined as float */
      memcpy(header+146, &tempus, sizeof(float));
    }
    /* Deposit depth */
    if (dep == 0) {
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          h_dep[i][j] = rrd * hf[i][j];
    }
    writeout(h_dep, "_h_dep", formt, 0, m, 0, n, header,
             "h_dep -- Deposit depth (m)     ", "5.2");
    /* Maximum flow depth */
    writeout(h_max, "_h_max", formt, 0, m, 0, n, header,
             "h_max -- Max. flow depth (m)   ", "5.2");
    /* Maximum speed */
    writeout(s_max, "_s_max", formt, 0, m, 0, n, header,
             "s_max -- Max. speed (m/s)      ", "6.2");
    /* Write min. snow cover depth only if erosion was specified: */
    if (eromod > 0)
      writeout(b_min, "_b_min", formt, 0, m, 0, n, header,
               "b -- Min. snowpack depth (m)   ", "5.3");
    /* Write deposition only if it is activated */
    if (dep > 0)
      writeout(d_max, "_d_max", formt, 0, m, 0, n, header,
               "d_max -- Max. deposit (m)      ", "6.3");
    /* Write files for u, v only if requested: */
    if (!strncmp(write_vectors, "yes", 4)) {
      writeout(u_max, "_u_max", formt, 0, m, 0, n, header,
               "u_max -- Max. x-velocity (m/s) ", "7.2");
      writeout(v_max, "_v_max", formt, 0, m, 0, n, header,
               "v_max -- Max. y-velocity (m/s) ", "7.2");
    }
    /* Write maximum pressure only if requested: */
    if (!strncmp(write_max_press, "yes", 4))
      writeout(p_max, "_p_max", formt, 0, m, 0, n, header,
               "p_max -- Max. pressure (kPa)   ", "7.2");
    /* Write forest density nD only if forest effects are on.
       Where decay_const[i][j] > 0, set nD[i][j] = 0. */
    if (forest > 0) {
      for (i = i_minf; i < i_maxf; i++)
        for (j = j_minf; j < j_maxf; j++)
          if (ifv > 1 && decay_const[i][j] > 0.0)
            nDt[i][j] = 0.0;
      writeout(nDt, "_nD_min", formt, i_minf, i_maxf, j_minf, j_maxf, header_nD,
               "nD_min -- braking effect (1/m) ", "7.4");
    }
  }

  printf(" done\n");
}

/***********************/
/* End of write_data() */
/***********************/


/*******************/
/*                 */
/*  writeout(...)  */
/*                 */
/*******************/

/** Called by write_data repeatedly to create output files in AAIGrid or
    BinaryTerrain 1.3 format either for time slice or max. values at the
    end of a run. */

void writeout(double **F, const char* suffix, const char* formt, size_t imin,
              size_t imax, size_t jmin, size_t jmax, char* headr,
              const char* descr, const char* ascfmt)

{
  size_t nitems, length;
  int    i, j, l;
  char   fn[1024], bn[511], dn[511], *addr, fmtstr[10], fmtstrn[11];
  FILE * ofp;                           /* Pointer to output file handle */

  /* For time slices, reconstruct the directory where to write the file:
     All files for maximum (minimum) values go into the folder contained in
     out_fn while time slices of fields are written to the subfolder reserved
     for the specific field. */

  strncpy(fn, out_fn, 512);
  if (strlen(suffix) > 5 && strncmp(suffix+3, "m", 1)
      && strncmp(suffix+4, "m", 1) && strncmp(suffix+3, "dep", 3)) {
    strncpy(bn, basename(fn), 510);     /* Time-slice files (no 'max'/'min') */
    strncpy(dn, dirname(fn), 510);      /* go into specific subfolders. */
    sprintf(fn, "%s%s%c%s%s", dn, DIRSEP, suffix[1], DIRSEP, bn);
  }
  /* Common to time-slice and max files: */
  strncat(fn, suffix, sizeof(fn) - strlen(fn) - 1);
  if (!strncmp(fmt, "wb", 2))           /* BinaryTerrain format */
    strncat(fn, ".bt", 4);
  else                                  /* ESRI ASCII Grid format */
    strncat(fn, ".asc", 5);

  /* Open the output file */
  if ((ofp = fopen(fn, fmt)) == NULL) {
    printf("\n   writeout:  Failed to open output file %s. STOP!\n\n", fn);
    exit(60);
  }

  /* Construct the file headers and afterwards write the data */

  if (!strncmp(formt, "wb", 2)) {       /* BinaryTerrain format */
    strncpy(headr+114, descr, 32);
    /* When inserting basename into the header, catch file names without
       directory separator! Also, if basename is longer than 103 chars and
       does not fit into the header, replace the basename by 'TRUNCATED'. */
    addr = strrchr(fn, DIRSEP[0]);
    addr = (addr == NULL ? fn : addr+1);    /* Start of the basename */
    length = strlen(addr);
    if (length < 104)
      memcpy(headr+152, addr, length+1);
    else
      strcpy(headr+152, "TRUNCATED");
    if (fwrite(headr, 1, 256, ofp) != 256) {
      printf("\n   writeout:  Could not write file header. STOP!\n\n");
      exit(61);
    }
    for (i = (int) imin, l = 0; i < (int) imax; i++)
      for (j = (int) jmin; j < (int) jmax; j++, l++)
        *(data+l) = (float) F[i][j];
    nitems = (imax-imin) * (jmax-jmin);
    if (fwrite(data, sizeof(float), nitems, ofp) != nitems) {
      printf("\n   writeout:  Failed to write data to file. STOP!\n\n");
      exit(62);
    }
  }

  else {                                /* ESRI ASCII Grid format */
    sprintf(fmtstr,  "\"%%%s \"",   ascfmt);
    sprintf(fmtstrn, "\"%%%s\\n\"", ascfmt);
    if (fprintf(ofp, "%s", headr) < 0) {
      printf("\n   writeout:  Could not write file header. STOP!\n\n");
      exit(61);
    }

    for (j = (int) jmax-1; j >= (int) jmin; j--) {
      for (i = (int) imin; i < (int) imax-1; i++)
        fprintf(ofp, "%.3f ", F[i][j]);
      fprintf(ofp, "%.3f\n", F[imax-1][j]);
    }
  }

  fclose(ofp);
}

/*********************/
/* End of writeout() */
/*********************/


/********************/
/*                  */
/*  allocate2(...)  */
/*                  */
/********************/

/*  Allocation of a two-dimensional double array using pointers to pointers.
    The variable fail_opt ('n' or 'f') indicates what to do if the allocation
    fails – 'n': return NULL, 'f' (or any other value): exit. */

double **allocate2(size_t rows, size_t cols, char fail_opt)

{
  size_t i, q;
  int    tries;
  double **p;

  /* Allocate array of pointers to 1D subarrays first */
  tries = 0;
  while (tries < TRIES_MAX
         && (p = (double**) malloc(rows * sizeof(double*))) == NULL) {
    tries++;
    sleep(TRY_WAIT);
  }
  if (p == NULL) {                      /* Failed TRIES_MAX times */
    if (fail_opt == 'n')
      return NULL;
    printf("   allocate2:  Memory allocation failed. STOP!\n\n");
    exit(6);
  }

  /* Now allocate space for each of the 1D subarrays  */
  for (i = 0; i < rows; i++) {
    tries = 0;
    while (tries < TRIES_MAX
           && (p[i] = (double*) calloc(cols, sizeof(double))) == NULL) {
      tries++;
      sleep(TRY_WAIT);
    }
    if (p[i] == NULL) {                 /* Failed TRIES_MAX times */
      /* Free the already allocated column pointers */
      for (q = 0; q < i; q++)
        free(p[q]);
      free(p);
      if (fail_opt == 'n')
        return NULL;
      printf("   allocate2:  Memory allocation failed. STOP!\n\n");
      exit(6);
    }
  }

  return p;
}

/***************************/
/*  End of allocate2(...)  */
/***************************/


/********************/
/*                  */
/*  allocate3(...)  */
/*                  */
/********************/

/* Allocation of a three-dimensional double array using pointers to pointers
   to pointers. The variable fail_opt ('n' or 'f') indicates what to do if
   the allocation fails – 'n': return NULL, 'f' (or any other value): exit. */

double*** allocate3(size_t rows, size_t cols, size_t stacks, char fail_opt)

{
  size_t i, q;
  int    tries;
  double ***p;

  /* Allocate array of pointers to 2D subarrays first */
  tries = 0;
  while (tries < TRIES_MAX
         && (p = (double***) malloc(rows * sizeof(double**))) == NULL) {
    tries++;
    sleep(TRY_WAIT);
  }
  if (p == NULL) {                      /* Failed TRIES_MAX times */
    if (fail_opt == 'n')
      return NULL;
    printf("   allocate3:  Memory allocation failed. STOP!\n\n");
    exit(7);
  }

  /* Now allocate space for each of the 1D subarrays  */
  for (i = 0; i < rows; i++) {
    p[i] = allocate2(cols, stacks, 'n');
    if (p[i] == NULL) {
      for (q = 0; q < i; q++)
        deallocate2(p[q], cols);
      free(p);
      if (fail_opt == 'n')
        return NULL;
      printf("   allocate3:  Memory allocation failed. STOP!\n\n");
      exit(7);
    }
  }

  return p;
}

/***************************/
/*  End of allocate3(...)  */
/***************************/


/**********************/
/*                    */
/*  deallocate2(...)  */
/*                    */
/**********************/

/* Frees the storage space occupied by a two-dimensional array p[][] and
   by the pointers to it. */

void deallocate2(double **p, size_t rows)

{
  size_t i;

  if (p == NULL) return;

  for (i = 0; i < rows; i++)
    free(p[i]);
  free(p);
  p = NULL;
}

/*****************************/
/*  End of deallocate2(...)  */
/*****************************/


/**********************/
/*                    */
/*  deallocate3(...)  */
/*                    */
/**********************/

/* Frees the storage space occupied by a three-dimensional array p[][][] and
   by the pointers to it. */

void deallocate3(double ***p, size_t rows, size_t cols)

{
  size_t i, j;

  if (p == NULL) return;

  for (i = 0; i < rows; i++) {
    for (j = 0; j < cols; j++)
      free(p[i][j]);
    free(p[i]);
  }
  free(p);
  p = NULL;
}

/*****************************/
/*  End of deallocate3(...)  */
/*****************************/


/****************/
/*              */
/*  allocate()  */
/*              */
/****************/

/* Allocates all the two- and three-dimensional arrays used in the program.
   If an allocation repeatedly fails, it triggers the program to exit, upon
   which already allocated memory is relcaimed by the OS. */

void allocate(void)

{
  int     tries;                /* # failed memory allocation attempts */

  f_old   = allocate3(m, n, 3, 'f');
  f_new   = allocate3(m, n, 3, 'f');
  src     = allocate3(m, n, 3, 'f');

  dx      = allocate2(m, n, 'f');
  dy      = allocate2(m, n, 'f');
  dA      = allocate2(m, n, 'f');
  gx      = allocate2(m, n, 'f');
  gy      = allocate2(m, n, 'f');
  gz      = allocate2(m, n, 'f');
  gz0     = allocate2(m, n, 'f');
  G_xy    = allocate2(m, n, 'f');
  kxx     = allocate2(m, n, 'f');
  kyy     = allocate2(m, n, 'f');
  kxy     = allocate2(m, n, 'f');
  h       = allocate2(m, n, 'f');
  d       = allocate2(m, n, 'f');
  s       = allocate2(m, n, 'f');
  u       = allocate2(m, n, 'f');
  v       = allocate2(m, n, 'f');
  p_imp   = allocate2(m, n, 'f');
  h_max   = allocate2(m, n, 'f');
  s_max   = allocate2(m, n, 'f');
  u_max   = allocate2(m, n, 'f');
  v_max   = allocate2(m, n, 'f');
  p_max   = allocate2(m, n, 'f');
  mu      = allocate2(m, n, 'f');
  k       = allocate2(m, n, 'f');
  z0      = allocate2(m, n, 'f');

  if (!strncmp(fmt, "wb", 2)) {
    tries = 0;
    while (tries < TRIES_MAX
           && (data = (float*) malloc(m*n * sizeof(float))) == NULL) {
      tries++;
      sleep(TRY_WAIT);
    }
    if (tries >= TRIES_MAX) {
      printf("   allocate:  Memory allocation failed. STOP!\n\n");
      exit(8);
    }
  }

  if (cohesion > 0)                     /* Only if cohesion activated */
    coh   = allocate2(m, n, 'f');

  if (eromod > 0) {                     /* All erosion models */
    b     = allocate2(m, n, 'f');              /* Erodible snow depth (m) */
    b_min = allocate2(m, n, 'f');              /* Lowest local value of b (m) */
    if (eromod > 1) {                   /* TJEM, AvaFrame GOEM or CEEM */
      tau_c = allocate2(m, n, 'f');            /* Snow-cover shear strength (Pa) */
      mu_s  = allocate2(m, n, 'f');            /* Snow-cover internal fric. coeff. */
    }
    if (eromod == 3 || eromod == 5)     /* AvaFrame and CEEM only */
      e_comm = allocate2(m,n, 'f');            /* Specific comminution energy */
  }

  if (forest > 0) {                     /* Account for braking by forest */
    nD = allocate2(m, n, 'f');
    if (ifv > 1) {                      /* Only RCF versions > 2020-06-23 */
      tD = allocate2(m, n, 'f');
      decay_const = allocate2(m, n, 'f');
    }
  }

  if (dep > 0)
    d_max = allocate2(m, n, 'f');

  if (dyn_surf > 0)
    z      = allocate2(m, n, 'f');
}

/***********************/
/*  End of allocate()  */
/***********************/


/******************/
/*                */
/*  deallocate()  */
/*                */
/******************/

/* Frees all the dynamically allocated arrays used in the program. */

void deallocate(void)

{
  if (dyn_surf > 0)
    deallocate2(z, m);

  if (dep > 0)
    deallocate2(d_max, m);

  if (forest > 0) {                     /* Account for braking by forest */
    if (ifv > 1) {
      deallocate2(decay_const, m);        /* Only in RCF version > 2020-06-23 */
      deallocate2(tD, m);
    }
    deallocate2(nD, m);
  }

  if (eromod > 0) {
    if (eromod == 3 || eromod == 5)     /* AvaFrame and CEEM only */
      deallocate2(e_comm, m);
    if (eromod > 1) {                   /* TJEM, AvaFrame, GOEM, CEEM only */
      deallocate2(mu_s, m);
      deallocate2(tau_c, m);
    }
    deallocate2(b_min, m);              /* All erosion models */
    deallocate2(b, m);
  }

  if (cohesion > 0)
    deallocate2(coh, m);

  if (!strncmp(fmt, "wb", 2))
    free(data);

  deallocate3(src, m, n);
  deallocate3(f_new, m, n);
  deallocate3(f_old, m, n);

  deallocate2(z0, m);
  deallocate2(k, m);
  deallocate2(mu, m);
  deallocate2(p_max, m);
  deallocate2(v_max, m);
  deallocate2(u_max, m);
  deallocate2(s_max, m);
  deallocate2(h_max, m);
  deallocate2(p_imp, m);
  deallocate2(v, m);
  deallocate2(u, m);
  deallocate2(s, m);
  deallocate2(d, m);
  deallocate2(h, m);
  deallocate2(kxy, m);
  deallocate2(kyy, m);
  deallocate2(kxx, m);
  deallocate2(G_xy, m);
  deallocate2(gz0, m);
  deallocate2(gz, m);
  deallocate2(gy, m);
  deallocate2(gx, m);
  deallocate2(dx, m);
  deallocate2(dy, m);
  deallocate2(dA, m);
}

/*************************/
/*  End of deallocate()  */
/*************************/


/******************/
/*                */
/*  create_dir()  */
/*                */
/******************/

/** Checks whether the folder formed from the two function arguments exists
    and creates it if not. */

void create_dir(char *main_folder, const char *subfolder)

{
  struct stat sb;               /* Structure with file information */
  char   folder[1024];
  int    ec;                    /* Error code */

  sb.st_mode = 0;
  sprintf(folder, "%s%s%s", main_folder, DIRSEP, subfolder);

  /* Check whether target folder exists: */
  stat(folder, &sb);

  /* If the target folder is not found, try to create it: */
  if (S_ISDIR(sb.st_mode) != 1) {
    #ifdef LINUX
      ec = mkdir(folder, 0755);
    #endif
    #ifdef WINDOWS
      ec = mkdir(folder);
    #endif
    if (ec != 0) {              /* Some error has occurred, exit. */
      printf("\n   Failed to create missing target folder %s. STOP!\n", folder);
      printf("   mkdir error code:  %d.\n\n", ec);
      exit(70);
    }
  }
}

/*************************/
/*  End of create_dir()  */
/*************************/


/*****************/
/*               */
/*  str2lc(...)  */
/*               */
/*****************/

/** Replacement for the non-standard library function strlwr().
   It converts a string to lower-case characters in place. If the original
   string must be preserved for future use, make a copy to apply str2lc() to. */

void str2lc(char text[]) {

  size_t i;

  for (i = 0; text[i] != '\0'; i++)
    text[i] = (char) tolower((unsigned char) text[i]);
}

/*********************/
/*  End of str2lc()  */
/*********************/


/********************/
/*                  */
/*  is_number(...)  */
/*                  */
/********************/

/** Tells a number from a file name in the settings that accept either.
   Returns 1 and stores the number in *value if the whole of text, leading
   and trailing blanks aside, is a number; otherwise returns 0 and leaves
   *value unchanged. A file name beginning with digits, such as
   "2021_mu.asc", is thus not taken for a number. */

int is_number(char *text, double *value)
{
  char   *end;                          /* First not-converted character */
  double x;

  x = strtod(text, &end);               /* Returns double at beginning, end
                                           points to first character after */
  while (isspace((unsigned char) *end))
    end++;
  if (end == text || *end != '\0')      /* No number at all or text follows */
    return 0;
  *value = x;
  return 1;
}

/************************/
/*  End of is_number()  */
/************************/


/****************************/
/*                          */
/*  read_command_file(...)  */
/*                          */
/****************************/

/** The command file given on the command line is parsed for the values of
   variables and some basic consistency checks are performed. The parameters
   have to appear in a specific order and must be preceded by the correct
   keyword, but the amount of white space is free. */

void read_command_file(char *ifn)

{
  FILE   *ifp;                      /* Pointer to input file handle */
  char   file_version[20] = "", tstr[20] = "";
  char   out_path[512];             /* Root directory for the run */
  char   utm_str[5] = "";           /* String with number of UTM zone */
  char   *tail;                     /* Ptr. to hemisphere attr. of UTM_str */
  char   output_format[32] = "";    /* String designating output format
                                       ESRI_ASCII_Grid or Binary_Terrain */
  char   coh_str[16] = "";          /* String specifying cohesion mode:
                                       "none", "AvaFrame", "RAMMS" */
  char   erosion[20] = "";          /* Type of entrainment law: "none", "RAMMS",
                                       "TJEM", "AvaFrame", "GOEM". */
  char   gradient[16] = "";         /* Local/global bed friction coefficient */
  char   dep_flag[16] = "";         /* Flag for deposition (no, yes)*/
  char   dyn_surf_switch[16] = "";  /* Flag for dynamical surface (no, yes) */
  char   curveff[4] = "";           /* Curvature effects (yes/no) */
  char   foresteff[8] = "";         /* Drag in forest (yes/no) */
  char   line[512];                 /* Hold a line of input file */
  int    n_items;                   /* # data lines in input file */
  int    lest = 0;                  /* Counts # variables read */
  int    dummy = 0;                 /* Counts # irrelevant chars read. */
  double cD = 1.0;                  /* Drag coefficient of a tree */


  if ((ifp = fopen(ifn, "r")) == NULL) {
    printf("   Failed to open %s. STOP!\n\n", ifn);
    exit(10);
  }

  /* Read parameter values.
     This is a less safe scanning routine than in SL-1D, but it should do
     for this purpose. */

  if (fgets(line, 512, ifp) == NULL) {
    printf("\n   Failed to read first line of %s. STOP!\n\n", ifn);
    exit(10);
  }
  if (!strncmp(line, "# Run information", 17)) {
    /* Read 2 lines to get at RCF version number */
    if (fgets(line, 512, ifp) == NULL || fgets(line, 512, ifp) == NULL) {
      printf("\n   Failed to read line with RCF version number.\n\n");
      exit(10);
    }
  }
  /* Check whether input file format is an accepted version (ifv > 0) */
  sscanf(line, "MoT-Voellmy input file version %19[^\r\n]\n", file_version);
  /* Accept file formats 2020-06-23 (ifv=1), 2021-10-25 (ifv=2),
     2024-09-10 (ifv=3), 2026-04-20 (ifv=4) and 2026-11-23 (ifv=5),
     reject earlier ones */
  if      (!strncmp(file_version, "2020-06-23", 10))
    ifv = 1;
  else if (!strncmp(file_version, "2021-10-25", 10))
    ifv = 2;
  else if (!strncmp(file_version, "2024-09-10", 10))
    ifv = 3;
  else if (!strncmp(file_version, "2026-04-20", 10))
    ifv = 4;
  else if (!strncmp(file_version, "2026-11-23", 10))
    ifv = 5;
  else {
    printf("   Input file format %s not supported.\n\n", file_version);
    exit(11);
  }
  printf("   read_command_file:  run configuration file v%s detected\n\n",
         file_version);
  lest += fscanf(ifp, "Area of Interest %511[^\r\n]\n", topo_name);
  printf("%2d  topo_name       = %s\n", lest, topo_name);
  lest += fscanf(ifp, "UTM zone %4[^\r\n]\n", utm_str);
  printf("%2d  utm_str         = %s\n", lest, utm_str);
  lest += fscanf(ifp, "EPSG geodetic datum code %d\n", &epsg);
  printf("%2d  epsg            = %d\n", lest, epsg);
  lest += fscanf(ifp, "Run name %511[^\r\n]\n#\n", run_name);
  printf("%2d  run_name        = %s\n", lest, run_name);
  if (ifv >= 2) {                       /* Exclude v2020-06-23 */
    dummy += fscanf(ifp, "%511[^\r\n]\n", line);
    dummy += fscanf(ifp, " %511[^\r\n]\n", line);
  }

  /* Digital terrain model */
  lest += fscanf(ifp, "Grid filename %511[^\r\n]\n", grid_fn);
  printf("%2d  grid_fn         = %s\n", lest, grid_fn);

  /* Release thickness distribution */
  lest += fscanf(ifp, "Release depth filename %511[^\r\n]\n", h_fn);
  printf("%2d  h_fn            = %s\n", lest, h_fn);

  /* Erodible bed thickness */
  if (ifv < 5) {
    lest += fscanf(ifp, "Bed depth filename %511[^\r\n]\n", b_fn);
    if (!is_number(b_fn, &b0_g))
      printf("%2d  b_fn            = %s\n", lest, b_fn);
    else {
      fill_b = 1;
      printf("%2d  b0_g            = %.3f\n", lest, b0_g);
      strcpy(b_fn, "-");                 /* Remove value of mu_g from mu_fn */
    }

    lest += fscanf(ifp, "Bed shear strength filename %511[^\r\n]\n", tauc_fn);
    if (!is_number(tauc_fn, &tauc_g))
      printf("%2d  tauc_fn         = %s\n", lest, tauc_fn);
    else {
      fill_tauc = 1;
      printf("%2d  tauc_g          = %.1f\n", lest, tauc_g);
      strcpy(tauc_fn, "-");             /* Remove value of tauc_g from mu_fn */
    }
  }

  if (ifv == 1) {                       /* No tree diameter to read */
    lest += fscanf(ifp, "Forest data filename %511[^\r\n]\n", nD_fn);
    printf("%2d  nD_fn           = %s\n", lest, nD_fn);
  }
  else {                                /* Newer versions need tD */
    if (ifv < 5) {                      /* v2021-10-25 to v2026-04-20 */
      lest += fscanf(ifp, "Forest density filename %511[^\r\n]\n", nD_fn);
      printf("%2d  nD_fn           = %s\n", lest, nD_fn);
    }
    else {                              /* Formats 2026-11-23 ff. */
      lest += fscanf(ifp, "Tree number density filename %511[^\r\n]\n", tN_fn);
      printf("%2d  tN_fn           = %s\n", lest, tN_fn);
    }
    lest += fscanf(ifp, "Tree diameter filename %511[^\r\n]\n", tD_fn);
    printf("%2d  tD_fn           = %s\n", lest, tD_fn);
  }

  lest += fscanf(ifp, "Start velocity u filename %511[^\r\n]\n", u_fn);
  printf("%2d  u_fn            = %s\n", lest, u_fn);
  lest += fscanf(ifp, "Start velocity v filename %511[^\r\n]\n", v_fn);
  printf("%2d  v_fn            = %s\n", lest, v_fn);

  lest += fscanf(ifp, "Output filename root %511[^\r\n]\n", out_fn);
  printf("%2d  out_fn          = %s\n", lest, out_fn);

  lest += fscanf(ifp, "Output format %31[^\r\n]\n#\n", output_format);
  str2lc(output_format);
  if (!strncmp(output_format, "esri_ascii_grid", 16)
      || !strncmp(output_format, "aaigrid", 8))
    fmt = "w";
  else if (!strncmp(output_format, "binary_terrain", 15))
    fmt = "wb";
  else {
    printf("   read_command_file:  Output format %s not supported. STOP!\n\n",
           output_format);
    exit(12);
  }
  printf("%2d  fmt             = %s\n", lest, fmt);

  if (ifv >= 2)                         /* Exclude v2020-06-23 */
    dummy += fscanf(ifp, "# Physical parameters\n#\n");
  /* Read the value of the gravitational constant as a string, check for the
     decimal sign (period or comma) and set the locale to "C" for the former
     and to "nb-NO" for the latter. */
  lest += fscanf(ifp, "Gravitational acceleration (m/s^2) %19[^\r\n]\n", tstr);
  if (strchr(tstr, '.') != NULL) {
    setlocale(LC_NUMERIC, "C");         /* Locale is guaranteed to exist. */
    printf("    read_command_file:  LC_NUMERIC set to C.\n");
  }
  #ifdef WINDOWS
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "no_NO.UTF-8") != NULL)
      printf("   read_command_file:  LC_NUMERIC set to no_NO.UTF-8.\n");
    else {
      printf("   read_command_file:  Cannot switch to nb-NO. STOP!\n\n");
      exit(14);
    }
  }
  #endif /* defined WINDOWS */
  #ifdef LINUX
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "nb_NO.UTF-8") != NULL)
      printf("   read_command_file:  LC_NUMERIC set to nb_NO.\n");
    else {
      printf("   read_command_file:  Cannot switch to nb_NO.UTF-8. STOP!\n\n");
      exit(14);
    }
  }
  #endif /* defined LINUX */
  else {
    printf("   read_command_file:  No decimal sign in value of g. STOP!\n\n");
    printf("                       g = %s\n", tstr);
    exit(15);
  }
  sscanf(tstr, "%lf", &g);
  printf("%2d  g               = %.2f\n", lest, g);

  /* Continue to read normally. */
  if (ifv >= 5) {                       /* Added in v2026-11-23 */
    lest += fscanf(ifp, "Ambient density (kg/m^3) %lf\n", &rho_a);
    printf("%2d  rho_a           = %.3f\n", lest, rho_a);
  }

  if (ifv >= 3) {                       /* Changes in v2024-09-10 ff. */
    lest += fscanf(ifp, "Flow density (kg/m^3) %lf\n", &rho);
    printf("%2d  rho             = %.3f\n", lest, rho);
    lest += fscanf(ifp, "Bed density (kg/m^3) %lf\n", &rho_b);
    printf("%2d  rho_b           = %.3f\n", lest, rho_b);
    lest += fscanf(ifp, "Deposit density (kg/m^3) %lf\n", &rho_d);
    printf("%2d  rho_d           = %.3f\n", lest, rho_d);
  }
  else {                                /* Versions 2020-06-23, 2021-10-25 */
    lest += fscanf(ifp, "Density (kg/m^3) %lf\n", &rho);
    printf("%2d  rho             = %.3f\n", lest, rho);
    rho_d = 1.6*rho;
    printf("    rho_d not specified, set to %.3f kg/m³.\n", rho_d);
  }

  lest += fscanf(ifp, "Rheology %15[^\r\n]\n", rheology);
  str2lc(rheology);
  printf("%2d  rheology        = %s\n", lest, rheology);

  /* In versions < 2026-11-23, the user must set params to 'constant' or
     'variable' explicitly, versions 2026-11-23 ff. infer this themselves */
  if (ifv <= 4) {
    lest += fscanf(ifp, "Parameters %8[^\r\n]\n", params);
    str2lc(params);
    printf("%2d  params          = %s\n", lest, params);
    if (!strncmp(params, "constant", 9))
      para = 0;
    else
      para = 1;
  }

  lest += fscanf(ifp, "Dry-friction coefficient (-) %511[^\r\n]\n", mu_fn);
  if (!is_number(mu_fn, &mu_g))
    printf("%2d  mu_fn           = %s\n", lest, mu_fn);
  else {
    fill_mu = 1;                        /* Set flag for constant mu */
    strcpy(mu_fn, "-");                 /* Remove value of mu_g from mu_fn */
    printf("%2d  mu_g            = %.3f\n", lest, mu_g);
  }
  lest += fscanf(ifp, "Turbulent drag coefficient (-) %511[^\r\n]\n#\n", k_fn);
  if (!is_number(k_fn, &k_g))
    printf("%2d  k_fn            = %s\n", lest, k_fn);
  else {
    fill_k = 1;
    strcpy(k_fn, "-");                  /* Remove value of mu_g from mu_fn */
    printf("%2d  k_g             = %.3f\n", lest, k_g);
  }

  if (ifv < 2)                          /* Standard drag term only */
    h_drag = 0.0;
  else {                                /* Option of modified drag term */
    lest += fscanf(ifp, "Effective drag height (m) %lf\n", &h_drag);
    printf("%2d  h_drag          = %.1f\n", lest, h_drag);
  }

  if (ifv >= 5) {                       /* Versions 2026-11-23 ff. */
    para = 1;
    lest += fscanf(ifp, "Cohesion mode %15s\n", coh_str);
    str2lc(coh_str);
    if (!strncmp(coh_str, "none", 5))
      cohesion = 0;
    else if (!strncmp(coh_str, "avaframe", 9))  /* Load-independent cohesion */
      cohesion = 1;
    else if (!strncmp(coh_str, "ramms", 6))     /* Load-dependent cohesion */
      cohesion = 2;
    else {
      printf("   read_command_file:  Unknown cohesion mode %s.\n\n", coh_str);
      exit(14);
    }
    printf("%2d  cohesion        = %d\n", lest, cohesion);

    lest += fscanf(ifp, "Cohesion (Pa) %511s\n", coh_fn);
    if (!is_number(coh_fn, &coh_g))
      printf("%2d  coh_fn          = %s\n", lest, coh_fn);
    else {
      if (cohesion)
        fill_coh = 1;                   /* fill_coh was initialized to 0 */
      strcpy(coh_fn, "-");              /* Remove value of coh_g from coh_fn */
      printf("%2d  coh_g           = %.1f\n", lest, coh_g);
    }
  }
  else                                  /* All versions before 2026-11-23 */
    strncpy(coh_fn, "-", 2);

  if (strcmp(mu_fn, "-") || strcmp(k_fn, "-") || strcmp(coh_fn, "-")) {
    para = 1;
    strncpy(params, "variable", 9);
  }
  else {
    para = 0;
    strncpy(params, "constant", 9);
  }

  if (ifv < 5) {                        /* 'yes' or 'no' */
    lest += fscanf(ifp, "Centrifugal effects %3s\n", curveff);
    str2lc(curveff);
    if (!strncmp(curveff, "no", 4))
      a_cmax = 0.0;
    else if (!strncmp(curveff, "yes", 5))
      a_cmax = 10000.0;                 /* Set above realistic values */
    else {
      printf("   read_command_file:  Invalid value %s.\n\n", curveff);
      exit(14);
    }
    printf("%2d  curveff       = %s\n", lest, curveff);
  }
  else {                                /* Limit κ·u² to a_cmax */
    if (fgets(line, 512, ifp) == NULL) {
      printf("Line not read\n");
      exit(14);
    }
    lest += sscanf(line, "Centrifugal limit (m/s^2) %lf\n", &a_cmax);
    if (a_cmax < 0.0) {
      printf("   read_command_file:  a_cmax must be >= 0, set to 0.\n");
      a_cmax = 0.0;
    }
  }
  printf("%2d  a_cmax          = %.2f\n", lest, a_cmax);

  lest += fscanf(ifp, "Passive earth-pressure coeff. (-) %lf\n", &kp);
  printf("%2d  kp              = %.2f\n", lest, kp);

  if (ifv >= 2) {
    if (fgets(line, 512, ifp) == NULL) {
      printf("Line not read\n");
      exit(14);
    }
  }
  lest += fscanf(ifp, "Forest effects  %7s\n", foresteff);
  str2lc(foresteff);
  printf("%2d  foresteff       = %s\n", lest, foresteff);
  if (!strncmp(foresteff, "no", 3))
    forest = 0;
  else if (!strncmp(foresteff, "yes", 4))
    forest = 1;
  else {
    printf("   read_command_file:  Invalid value of Forest effects -- %s.\n\n",
           foresteff);
    exit(15);
  }
  if (ifv < 5) {
    /* cD eliminated in RCF 2026-11-23, not used in this code version */
    lest += fscanf(ifp, "Tree drag coefficient (-) %lf\n", &cD);
    printf("%2d  cD              = %4.2f\n", lest, cD);
    printf("    N.B. cD is set to 1 in this version of MoT-Voellmy!\n");
  }
  if (ifv >= 2) {                       /* Exclude v2020-06-23 */
    lest += fscanf(ifp, "Modulus of rupture (MPa) %lf\n", &MoR);
    MoR *= 1.0e6;                       /* Conversion from MPa to Pa */
    printf("%2d  MoR             = %.1f\n", lest, MoR);
    lest += fscanf(ifp, "Forest decay coefficient (m/s) %lf\n", &decay_coeff);
    printf("%2d  tree_fail       = %4.2f\n", lest, decay_coeff);
  }

  /* Entrainment */
  if (ifv >= 2)                         /* Exclude v2020-06-23 */
    dummy += fscanf(ifp, "#\n");

  lest += fscanf(ifp, "Entrainment %19[^\r\n]\n", erosion);
  str2lc(erosion);
  printf("%2d  erosion         = %s\n", lest, erosion);
  if (!strncmp(erosion, "none", 5))
    eromod = 0;
  else if (!strncmp(erosion, "ramms", 6) || !strncmp(erosion, "kuem", 5)
           || !strncmp(erosion, "kappa-u", 8))
    eromod = 1;
  else if (!strncmp(erosion, "tjem", 5) || !strncmp(erosion, "isjo", 5))
    eromod = 2;
  else if (!strncmp(erosion, "avaframe", 9))
    eromod = 3;
  else if (!strncmp(erosion, "goem", 5))
    eromod = 4;
  else if (!strncmp(erosion, "ceem", 5))
    eromod = 5;
  else {
    printf("   Entrainment model \"%s\" not implemented.\n", erosion);
    printf("   Calculation is carried out without entrainment.\n\n");
    eromod = 0;
  }
  printf("    eromod          = %1d\n", eromod);

  if (ifv >= 5) {                       /* Only in v2026-11-23 ff. */
    lest += fscanf(ifp, "Bed depth (m) %511[^\r\n]\n", b_fn);
    if (!is_number(b_fn, &b0_g))
      printf("%2d  b_fn            = %s\n", lest, b_fn);
    else {
      fill_b = 1;
      strcpy(b_fn, "-");
      printf("%2d  b0_g            = %.3f\n", lest, b0_g);
    }

    lest += fscanf(ifp, "Bed shear strength (Pa) %511[^\r\n]\n", tauc_fn);
    if (!is_number(tauc_fn, &tauc_g))
      printf("%2d  tauc_fn         = %s\n", lest, tauc_fn);
    else {
      fill_tauc = 1;
      strcpy(tauc_fn, "-");
      printf("%2d  tauc_g          = %.1f\n", lest, tauc_g);
    }

    lest += fscanf(ifp, "Bed friction coefficient (-) %511[^\r\n]\n", mu_s_fn);
    if (!is_number(mu_s_fn, &mu_s_g)) {
      if (!strcmp(mu_s_fn, "-"))
        grad = 0;                       /* τ_c = const. in z-direction */
      else
        grad = 2;                       /* Spatially variable μ_s */
      printf("%2d  mu_s_fn         = %s\n", lest, mu_s_fn);
    }
    else {
      grad = 1;                         /* Spatially constant μ_s */
      strcpy(mu_s_fn, "-");
      printf("%2d  mu_s_g          = %.3f\n", lest, mu_s_g);
    }

    lest += fscanf(ifp, "Comminution energy (J/kg) %511[^\r\n]\n", e_comm_fn);
    if (!is_number(e_comm_fn, &e_comm_g))
      printf("%2d  e_comm_fn       = %s\n", lest, e_comm_fn);
    else {
      fill_e_comm = 1;
      strcpy(e_comm_fn, "-");
      printf("%2d  e_comm_g        = %.1f\n", lest, e_comm_g);
    }

    lest += fscanf(ifp, "Erosion coefficient (-) %lf\n", &k_erod);
    printf("%2d  k_erod          = %5.3f\n", lest, k_erod);
    if (eromod == 0 || eromod == 2 || eromod == 3)
      k_erod = 0.0;                       /* No need for erosion coefficient */
    else if ((eromod == 1 || eromod == 4) && k_erod <= 0.0) {
      printf("   Warning:  You need k_erod > 0 to obtain erosion!\n");
      k_erod = 0.0;
    }
  }

  if (ifv <= 4) {                       /* Versions up to 2026-04-20 */
    lest += fscanf(ifp, "Erosion coefficient (-) %lf\n", &k_erod);
    if (eromod == 0 || eromod == 2 || eromod == 3)
      k_erod = 0.0;                       /* No need for erosion coefficient */
    else if ((eromod == 1 || eromod == 4) && k_erod <= 0.0) {
      printf("   Warning:  k_erod > 0 needed for erosion in kappa-u, GOEM!\n");
      k_erod = 0.0;
    }
    printf("%2d  k_erod          = %5.3f\n", lest, k_erod);

    lest += fscanf(ifp, "Bed strength profile %15[^\r\n]\n", gradient);
    str2lc(gradient);
    printf("%2d  gradient        = %s\n", lest, gradient);
    if (!strncmp(gradient, "constant", 9))
      grad = 0;
    else if (!strncmp(gradient, "global", 7))
      grad = 1;
    else if (!strncmp(gradient, "local", 6))
      grad = 2;
    else {
      printf("   Bad property %s of bed strength profile.\n\n", gradient);
      exit(16);
    }
    if (grad < 2) {                     /* Zero or spatially constant μ_s */
      lest += fscanf(ifp, "Bed friction coefficient (-) %lf\n", &mu_s_g);
      if (grad == 0 && mu_s_g > 0.0) {
        mu_s_g = 0.0;
        printf("%2d  mu_s_g set to 0.\n", lest);
      }
      else
        printf("%2d  mu_s_g           = %5.3f\n", lest, mu_s_g);
    }
    else {                              /* Spatially variable μ_s */
      lest += fscanf(ifp, "Bed friction coefficient (-) %511[^\r\n]\n",
                     mu_s_fn);
      printf("%2d  mu_s_fn = %s\n", lest, mu_s_fn);
    }
  }

  if (ifv <= 2) {                       /* Versions 2020-06-23, 2021-10-25 */
    lest += fscanf(ifp, "Bed density (kg/m^3) %lf\n", &rho_b);
    printf("%2d  rho_b           = %.3f\n", lest, rho_b);
  }

  lest += fscanf(ifp, "Deposition %15[^\r\n]\n", dep_flag);
  str2lc(dep_flag);
  if (!strncmp(dep_flag, "no", 3))
    dep = 0;
  else if (!strncmp(dep_flag, "yes", 4)) {
    dep = 1;
    printf("   Warning:  Deposition not implemented in this version.\n");
  }
  else {
    printf("   Invalid value of dep_flag -- %s, dep set to 0.\n", dep_flag);
    dep = 0;
  }
  printf("%2d  dep             = %d\n", lest, dep);

  lest += fscanf(ifp, "Evolving geometry %15[^\r\n]\n", dyn_surf_switch);
  str2lc(dyn_surf_switch);
  if (!strncmp(dyn_surf_switch, "no", 3))
    dyn_surf = 0;
  else if (!strncmp(dyn_surf_switch, "yes", 4))
    dyn_surf = 1;
  if (dyn_surf == 1 && eromod == 0) {
    printf("%2d  No erosion, thus dyn_surf set to 0.\n", lest);
    dyn_surf = 0;
  }
  else
    printf("%2d  dyn_surf        = %d\n", lest, dyn_surf);

  if (ifv >= 2)                         /* Not present in v2020-06-23 */
    dummy += fscanf(ifp, "#\n# Numerical parameters\n");

  lest += fscanf(ifp, "#\nSimulation time (s) %lf\n", &t_max);
  printf("%2d  t_max           = %.2f\n", lest, t_max);
  lest += fscanf(ifp, "Minimum time step (s) %lf\n", &dt_min);
  printf("%2d  dt_min          = %6.4f\n", lest, dt_min);
  lest += fscanf(ifp, "Maximum time step (s) %lf\n", &dt_max);
  printf("%2d  dt_max          = %.4f\n", lest, dt_max);
  lest += fscanf(ifp, "Output interval (s) %lf\n", &dt_dump);
  printf("%2d  dt_dump         = %.2f\n", lest, dt_dump);
  lest += fscanf(ifp, "Write velocity vectors %3[^\r\n]\n", write_vectors);
  str2lc(write_vectors);
  printf("%2d  vectors         = %s\n", lest, write_vectors);
  lest += fscanf(ifp, "Write maximum pressure %3[^\r\n]\n", write_max_press);
  str2lc(write_max_press);
  printf("%2d  write_max_press = %s\n", lest, write_max_press);
  lest += fscanf(ifp, "Write instant. pressure %3[^\r\n]\n", write_press);
  str2lc(write_press);
  printf("%2d  write_press     = %s\n", lest, write_press);
  lest += fscanf(ifp, "Minimum flow depth (m) %lf\n", &h_min);
  printf("%2d  h_min           = %.4f\n", lest, h_min);
  lest += fscanf(ifp, "Minimum speed (m/s) %lf\n", &u_min);
  printf("%2d  u_min           = %.4f\n", lest, u_min);
  if (ifv < 4) {                        /* Versions <= 2024-09-10 */
    lest += fscanf(ifp, "Momentum threshold (kg m/s) %lf\n", &mom_thr);
    printf("%2d  mom_thr         = %.1f\n", lest, mom_thr);
  }
  else if (ifv >= 4) {                  /* Versions 2026-04-20 ff. */
    lest += fscanf(ifp, "Minimum momentum fraction (%%) %lf\n", &mom_fraction);
    printf("%2d  mom_fraction    = %.1f\n", lest, mom_fraction);
  }
  lest += fscanf(ifp, "Initial CFL number (-) %lf\n", &cfl);
  printf("%2d  CFL             = %5.3f\n", lest, cfl);

  n_items = (ifv == 5 ? 47 : (ifv >= 3 ? 46 : (ifv == 2 ? 45 : 41)));
  fclose(ifp);
  if (lest != n_items) {
     printf("   %d items read instead of %d. STOP!\n\n", lest, n_items);
     exit(13);
  }

  /* Check values for consistency and compute some derived quantities. */

  if ((strlen(u_fn) > 0 && strcmp(u_fn, "-") != 0)
      || (strlen(v_fn) > 0 && strcmp(v_fn, "-") != 0))
    restart = 1;                        /* File with start velocity present */

  utm_code = strtol(utm_str, &tail, 10);
  if (utm_code == 0)
    printf("   Invalid UTM zone. Set to 0.\n");
  else if (tail[0] != 'N' && tail[0] != 'n' \
           && tail[0] != 'S' && tail[0] != 's') {
    printf("   Invalid UTM hemisphere %s. Set UTM zone to 0.\n", tail);
    utm_code = 0;
  }
  else if (tail[0] == 'S' || tail[0] == 's') {
    utm_code *= (-1);
    printf("   UTM zone on southern hemisphere.\n");
  }
  if (epsg < 0 || epsg > 32767) {
    printf("   EPSG datum code outside allowed range, set to 0.\n");
    epsg = 0;
  }

  if (strlen(out_fn) == 0) {
    printf("   No output filename specified, write to ./result.\n");
    strncpy(out_fn, "result", 7);
  }

  /* Check densities: */
  if (rho <= 0.0) {
    printf("   Flow density has unphysical value %.1f kg/m^3. STOP!\n\n", rho);
    exit(17);
  }
  if (rho_a < 0.0 || rho_b <= 0.0 || rho_d <= 0.0) {
    printf("   Ambient, bed and deposit densities > 0 are required.\n\n");
    exit(18);
  }
  rra = rho_a / rho;                    /* Ratio ambient density / flow dens. */
  rrb = rho / rho_b;
  rrd = rho / rho_d;
  /* The Grigorian–Ostroumov erosion model requires rrb, sigma > 1: */
  if (eromod == 4 && rrb <= 1.0) {
    printf("\n   Grigorian–Ostroumov model requires rho > rho_b. STOP!\n\n");
    exit(28);
  }
  sigma = 1.0 / sqrt(rrb-1.0);

  if (g < 0.0) {
    printf("   Gravity constant has unphysical value %.2f m/s^2. STOP!\n\n", g);
    exit(19);
  }
  /* Account for buoyancy */
  g *= (1.0 - rra);                     /* Buoyancy-adjusted gravity */

  if (strncmp(rheology, "voellmy", 8)
      && !(!strncmp(rheology, "pcm", 4) && ifv > 4)) {
    printf("   Rheology \"%s\" not supported in this RCF version.\n\n",
           rheology);
    exit(20);
  }
  if (!strncmp(rheology, "pcm", 4))
    pcm = 1;

  if (ifv < 5 && strcmp(params, "constant") && strcmp(params, "variable")) {
    printf("   Parameters must be either \"constant\" or \"variable\".\n");
    printf("   Set to \"%s\". STOP!\n\n", params);
    exit(21);
  }
  if (!strcmp(params, "constant") && (mu_g < 0.0 || k_g < 0.0 || coh_g < 0.0)) {
    printf("   mu, k, coh >= 0 required.\n\n");
    exit(22);
  }
  if (h_drag < 0.0)                     /* Effective flow depth in drag term */
    h_drag = 0.0;                       /* must be non-negative. */

  if (t_max < 0.0) {
    printf("   t_max must be >= 0.0.\n\n");
    exit(23);
  }
  if (dt_min <= 0.0 || dt_min > dt_max) {
    printf("   0.0 < dt_min <= dt_max required. STOP!\n\n");
    exit(24);
  }

  if (strncmp(write_vectors, "yes", 4) && strncmp(write_vectors, "no", 3)) {
    printf("   Value of \'Write velocity vectors\' must be \'yes\'");
    printf(" or \'no\'.\n\n");
    exit(25);
  }
  if (strncmp(write_max_press, "yes", 4) && strncmp(write_max_press, "no", 3)) {
    printf("   Value of \'Write maximum pressure\' must be \'yes\'");
    printf(" or \'no\'.\n\n");
    exit(25);
  }
  if (strncmp(write_press, "yes", 4) && strncmp(write_press, "no", 3)) {
    printf("   Value of \'Write pressure\' must be \'yes\'");
    printf(" or \'no\'.\n\n");
    exit(25);
  }

  if (h_min <= 0.0 || u_min <= 0.0) {
    printf("   h_min, u_min > 0 required. STOP!\n\n");
    exit(26);
  }

  if (ifv <= 3) {
    if (mom_thr < 0.0) {
      mom_thr = 0.0;
      printf("   mom_thr >= 0 required, set to 0.0\n");
    }
    mom_thr /= rho;                     /* Convert to volume*speed (m⁴/s) */
  }
  else {                                /* Versions 2026-04-20 ff. */
    if (0.0 <= mom_fraction && mom_fraction < 100.0)
      mom_fraction *= 0.01;             /* Convert from percent to fraction */
    else {
      printf("   Min. momentum fraction must be in [0, 100]%%, set to 5%%\n");
      mom_fraction = 0.05;
    }
  }

  strcpy(max_fn, out_fn);
  if ((strrchr(max_fn, '.') == NULL && strlen(max_fn) > 252)
      || (strrchr(max_fn, '.') != NULL
          && (int) (strrchr(max_fn, '\0') - max_fn) > 251)) {
    printf("   Cannot create filename for max. values. STOP!\n\n");
    exit(27);
  }
  else if (strrchr(max_fn, '.') == NULL)
    strcat(max_fn, ".max");
  else
    strcpy(strrchr(max_fn, '.'), ".max");

  /* Create needed directories that do not exist yet. */

  /* Extract the name of the root folder for simulation results and create it
     if it does not exist yet: */
  strncpy(line, out_fn, 512);
  strncpy(out_path, dirname(line), 511);
  create_dir(out_path, "");

  /* If time slices are to be written, further subfolders are needed: */
  if (dt_dump < t_max) {
    create_dir(out_path, "h");          /* Folder for flow depth */
    create_dir(out_path, "s");          /* Folder for speed */
    if (!strncmp(write_vectors, "yes", 4)) {
      create_dir(out_path, "u");        /* Folders for velocity components */
      create_dir(out_path, "v");
    }
    if (!strncmp(write_press, "yes", 4))
      create_dir(out_path, "p");        /* Folder for stagnation pressure */
    if (dep > 0)
      create_dir(out_path, "d");        /* Folder for deposit depth */
    if (eromod > 0)
      create_dir(out_path, "b");        /* Folder for erodible snow depth */
    if (forest > 0)
      create_dir(out_path, "n");        /* Folder for stand density */
  }
  printf("\n   read_command_file:  Completed.\n");

}

/******************************/
/* End of read_command_file() */
/******************************/

