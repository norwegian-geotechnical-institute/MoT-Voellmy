/*****************************************************************************/
/*                                                                           */
/*  File:   MoT-Voellmy.2016-07-31.c             Dieter Issler, 2016-07-26   */
/*                                                                           */
/*  Simulation of the motion of a gravity mass flow on a surface composed    */
/*  of regular quadrangles that project onto rectangles in the horizontal    */
/*  plane. In this version, a simplified variant of Fey's cell-centered      */
/*  Method of Transport is implemented, where the decomposition according    */
/*  to the eigenvectors of the Jacobians of the fluxes is omitted and only   */
/*  the convective mode is considered. The scheme is first-order in time.    */
/*                                                                           */
/*  The code solves the shallow-water equations with friction, using the     */
/*  conservative formulation. The pressure distribution is hydrostatic and   */
/*  the earth pressure coefficients are 1. The Voellmy bed friction law is   */
/*  used in this version, but this is easy to modify. Entrainment can be     */
/*  included by modifying the source term for the flow height and removing   */
/*  the eroded mass from the bed.                                            */
/*                                                                           */
/*  The program is started with the name of the command file as argument.    */
/*  In the latter, the names of the grid, initialization and output files    */
/*  are specified along with all simulation paramaters. The grid file has    */
/*  to contain all pertinent geometrical information while the distribution  */
/*  of bed depth and strength, initial mass and velocity are specified in    */
/*  the initialization file. In this version, formatted ASCII input/output   */
/*  is used. The time steps are determined adaptively within given bounds.   */
/*  If negative flow heights occur, the CFL number is reduced and the time   */
/*  step repeated. The computation is limited to the area where the flow     */
/*  exceeds a (low) threshold and is stopped when the total flow momentum    */
/*  drops below a user-specified threshold value.                            */
/*                                                                           */
/*  Version 2012-09-01 implements from version 2012-09-15 only the option    */
/*  of variable friction parameters, but without any actual possibility of   */
/*  reading them in from the initialization file. Version 2012-09-02 has     */
/*  the code for reading and writing raster files, and 2012-09-03 allows     */
/*  for explicitly specifying the friction parameter files. Version          */
/*  2012-09-05 introduces a minimum velocity to the determination of the     */
/*  active flow domain.                                                      */
/*                                                                           */
/*  Version 2013-04-05 introduces an erosion module based on the models      */
/*  implemented in RAMMS or proposed by Issler and Jóhannesson (IsJo) or     */
/*  Issler and Pastor (IsPa). The user needs to supply one (two) files in    */
/*  ESRI ASCII grid format that specify the depth of the erodible snow       */
/*  cover and (for IsJo and IsPa only) its shear strength in Pa. The option  */
/*  "RAMMS" requires a global parameter k_erod taking values between 0 (no   */
/*  erosion) and 1 (erosion speed = avalanche speed, i.e., all the erodible  */
/*  snow is entrained at the front). The input file specification 2013-04-05 */
/*  differs from 2012-09-05 only wrt k_erod. This version also fixes a bug   */
/*  in the treatment of the drag term.                                       */
/*                                                                           */
/*  Version 2013-05-06 makes writing u and v optional and drops support for  */
/*  input/output modes other than ascii (also implies revised command file   */
/*  format). The new feature in v. 2013-06-07 is testing for the locale of   */
/*  the input files, assuming that the command file and the data files use   */
/*  the same locale. In v. 2013-09-17, the erodible snow depth is set to 0   */
/*  in the release area irrespective of the value from the input file. This  */
/*  makes it easier to handle multiple release areas within the same         */
/*  computational domain in the user interface in ArcGIS. Version 2013-11-30 */
/*  corrects an error in the pressure terms and incorporates corrections     */
/*  for the non-orthogonality of the coordinate system in the computation    */
/*  of the speed as well as the leading curvature effects, namely extra dry  */
/*  friction due to centrifugal forces (the latter code modifications        */
/*  contributed by Jan-Thomas Fischer). The IsPa erosion model is not        */
/*  compatible with the Voellmy friction law and was removed. The code is    */
/*  to be used with a slightly changed input file specification. An error    */
/*  in the implementation of the IsJo entrainment model (with erosion, the   */
/*  bed shear stress should be fixed at the shear strength of the snow       */
/*  cover) is amended in version 2013-12-10.                                 */
/*                                                                           */
/*  Version 2014-05-01 incorporates additions from J.-T. Fischer's version   */
/*  of 2014-02-17:                                                           */
/*    - read_raster -- NaN now read as double to prevent input errors.       */
/*    - main -- Correct upper limit of loops that update the surface.        */
/*    - main -- Pressure gradient applied only to cells with minimum mass.   */
/*    - Possibility to include deposition (also without erosion).            */
/*  In order to speed up the output routine, the option for binary output    */
/*  in Binary Terrain 1.3 format is reintroduced in version 2014-05-07. A    */
/*  more careful treatment of the boundaries in v. 2014-05-16 fixes small    */
/*  problems at the northern and eastern boundaries. Moreover, the I/O       */
/*  routines are modified so that the x-axis (i) runs from West to East and  */
/*  the y-axis (j) from South to North internally, without change in the     */
/*  output.                                                                  */
/*                                                                           */
/*  Version 2016-06-23 is based on 2014-05-16 and does not incorporate any   */
/*  changes made in between. It implements the new formulas for friction     */
/*  due to trees. To this end, a file containing the product of the average  */
/*  tree diameter and the number of trees per ha is read in. This requires   */
/*  a change in the input file format (switch for forest effects, name of    */
/*  forest file, passive earth pressure, cD of trees). To reduce lateral     */
/*  spreading, the release volume is now embedded in the snowcover instead   */
/*  of sitting on top of it, with corresponding changes to the slope         */
/*  angles. More complete implementation of ESRI ASCII Grid format: Both     */
/*  xllcorner and xllcenter can be handled in input; output uses xllcorner.  */
/*  Output files cover only the presently active domain for efficiency.      */
/*  On 2017-03-13, writeout() was modified to handle pathnames without '/'.  */
/*  The function read_raster() was modified on 2017-03-19 to perform some    */
/*  bound checks on the input data. That version is called 2016-06-24 to     */
/*  indicate that changes after June 2016 and before March 2017 are not      */
/*  incorporated.                                                            */
/*                                                                           */
/*  Version 2016-07-31 belongs to the MoT-ICE branch of MoT-Voellmy, which   */
/*  aims at avoiding checkerboard oscillations by means of a diagonally      */
/*  staggered grid. In constrast to the earlier versions of this branch      */
/*  (2014-06-03 and 2015-09-25), the improvements in the MoT-CCE branch up   */
/*  to v.2016-06-24 (braking effect of trees, better scanning of raster      */
/*  files, smaller output files, release volume embedded in the snow cover,  */
/*  correct handling of pathnames without '/') are incorporated.             */
/*                                                                           */
/*****************************************************************************/



/* Compiler flags */
/* #define TCC */
#define GCC
/* #define WINDOWS */
#define LINUX

/* Code version */
#define VERSION         "2016-07-31"
#define INPUT_VERSION   "2016-06-23"

/* Include files */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>
#include <locale.h>

/* General constants and simple functions */

#define SQ(A)       ((A) * (A))
#define MAX(a,b)    ((a) > (b) ? (a) : (b))
#define MIN(a,b)    ((a) < (b) ? (a) : (b))

/* The following variables are declared before main(...) to make them
   accessible to other subroutines within the same file, in particular the
   ones responsible for reading the input file and for memory allocation. */
   
/* File names and handles */

char version[11] = VERSION;         /* Designation of program version */
char topo_name[256];                /* Name of avalanche path */
char run_name[256];                 /* Name of this specific simulation */
char grid_fn[256];                  /* Name of grid file */
char h_fn[256];                     /* Name of release depth raster file*/
char u_fn[256], v_fn[256];          /* Name of initial velocity raster files */
char b_fn[256];                     /* Name of bed depth raster file */
char tauc_fn[256];                  /* Name of bed shear strength raster file */
char mu_s_fn[256];                  /* Name of bed frict. coeff. raster file */
char mu_fn[256], k_fn[256];         /* Names of friction coefficient files */
char nD_fn[256];                    /* Name of file with forest properties nD */
char erod_tab_fn[256];              /* Name of file with IsPa erosion table */
char out_fn[256];                   /* Name of output file */
char max_fn[256];                   /* Name of file with maximum values */
char comment[880-5*sizeof(int)];    /* Can be used for comments */
char field_names[5][16];            /* Array with names of output fields */
FILE *cfp, *gfp, *dfp, *ofp, *mfp;  /* Pointers to files with commands,   */
FILE *hfp, *ufp, *vfp, *sfp, *bfp;  /* grid data, initialization data,    */
                                    /* time slice data and maximum values */

/* Variables concerning the numerics */

long   loc_dump_num;                /* Location of # dumps in output file */
int    n_dump;                      /* Number of time slices written */
int    nts = 0;                     /* Time step number */
double t;                           /* Simulated time (s) */
double dt;                          /* Time step (s) */
double dt_min = 0.0001;             /* Minimum admissible time step */
double dt_max = 0.2;                /* Maximum admissible time step */
double t_max = 1000.0;              /* Maximum time for a model run (s) */
double t_dump = 0.0;                /* Next time for writing field values */
double dt_dump = 1.0;               /* Write interval for results (s) */
double cfl = 0.7;                   /* Courant-Friedrichs-Levy number */
double mov_vol;                     /* Total volume in motion */
double h_min = 0.05;                /* Minimum flow height in active cells */
double u_min = 0.01;                /* Minimum flow speed in active cells */
double mom_thr;                     /* Stop criterion for flow momentum */
char   output_format_flag = 'b';    /* a: ESRI_ASCII_Grid, b: Binary_Terrain */
char   write_vectors[4];            /* Switch for writing u, v components */
char   header[512];                 /* Header of ASCII raster files */

/* Grid-related variables */

int    m, n;                        /* Number of grid nodes */
int    i_min, i_max, j_min, j_max;  /* Boundaries of active grid domain */
double xllcorner, yllcorner;        /* Lower left corner of grid */
double cellsize;                    /* Projected size of square cell */
double **dx, **dy, **dA;            /* Cell lengths and areas */

/* Physical constants and material properties */

double g = 9.81;                    /* Gravitational acceleration (m/s^2) */
double **gx, **gy, **gz, **gz0;     /* Components of grav. accel. */
double **kxx, **kyy, **kxy;         /* Components of curvature tensor */
double **G_xy;                      /* Rescaled off-diagonal element of
                                       metric tensor */
double rho   = 250.0;               /* Flow density (kg/m^3) */
double rho_b = 200.0;               /* Bed (snow cover) density */
double rho_d = 200.0;               /* Deposit density */
double rrb = 1.25;                  /* Ratio rho / rho_b */
double rrd = 1.25;                  /* Ratio rho / rho_d */
double mu_g;                        /* Tangent of friction angle in flow */
double mu_s0;                       /* Constant bed friction coefficient */
double k_g;                         /* Dimensionless turb. friction coeff. */
double kp = 1.0;                    /* Passive earth-pressure coefficient */
double cD = 1.0;                    /* Drag coefficient of a tree */
double k_erod;                      /* Erosion coefficient à la RAMMS */
char   rheology[16];                /* Type of friction law / rheology */
char   params[9];                   /* Friction parameters can be
                                       "constant" or "variable" */
char   curveff[4];                  /* Curvature effects (yes/no) */
char   foresteff[4];                /* Drag in forest (yes/no) */
int    restart = 0;                 /* Flag for non-zero initial velocity */
int    para = 0;                    /* Const./variable friction param. (0/1) */
int    curve = 0;                   /* Curvature effects (1/0) */
int    forest = 0;                  /* Drag in forest (1/0) */
int    dyn_surf = 0;                /* Dynamic surface flag (1/0) */
int    dep = 0;                     /* Deposition flag (1/0) */
int    eromod;                      /* Numerical code for erosion model */
int    grad;                        /* Switch for shear strength profile */
long   utm_code;                    /* Coded UTM zone, between -60 and 60 */
int    epsg;                        /* EPSG code for geodetic datum */

/* Field variables, declared as pointers for dynamic memory allocation. */

double **h, **u, **v;               /* Flow height, velocity components */
double ***f_old, ***f_new;          /* Old and new conserved fields */
double ***src;                      /* Area-integrated source terms */
double **d, **z, **z0;              /* Deposition depth, surface elevation */
double **b, **tau_c;                /* Bed depth and bed shear strength */
double **mu, **k, **mu_s;           /* Spatially variable friction params. */
double **h_max, **s_max, **p_max;   /* Fields of maximum values */
double **u_max, **v_max;            /* Velocity components at max. speed */
double **b_min, **d_max;            /* Minimum bed depth (due to erosion) */
double **nD;                        /* Trees per unit area times diameter */
float  *data1, *data2;              /* Array holding data to be written */

/* Subroutines */

double **allocate2(int, int);
double ***allocate3(int, int, int);
void   deallocate2(double **, int);
void   deallocate3(double ***, int, int);
void   allocate(void);
void   deallocate(void);
void   read_command_file(char *);
void   read_grid_file(char *);
void   update_surface(double **);
void   read_init_file(int, int);
int    read_raster(char *, double **, int, int, double, double, double, int);
void   writeout(double, double **, double **, double **, double **,
                double **, int, char);
void   primivar(double ***, double **, double **, double **);
double ***source_terms(double ***, double **, double **, double **);
double find_dt(double **, double **, double **, double **, double);
double update_boundaries(double ***);



/*******************/
/*                 */
/*  Main function  */
/*                 */
/*******************/

int main(int argc, char *argv[])

{

  char reason[24];
  int i, j, p, q, di, dj;
  int n_step = 0;
  int repeat_flag;
  double press, aux, auy;               /* Auxiliary quantities */
  double dAx, dAy, dAd;                 /* Area fluxes to neighboring cells */
  double uW, uE, vS, vN;                /* Velocities at cell edges */
  double qhx, qhy, qhd;                 /* Mass flows btw. cells */
  double qxx, qxy, qxd, qyx, qyy, qyd;  /* Momentum fluxes to neighbor cells */
  double mom_tot;                       /* Approx. total avalanche momentum */


  printf("\n");
  printf("*****************************************************************\n");
  printf("*                                                               *\n");
  printf("*  MoT-Voellmy v. %10s                Dieter Issler, NGI  *\n", version);
  printf("*                                                               *\n");
  printf("*  Quasi-3D simulation of snow avalanches over complex terrain, *\n");
  printf("*  based on the Voellmy friction law and the interface-centered *\n");
  printf("*  formulation of the Method of Transport (with wave effects    *\n");
  printf("*  currently neglected). Various erosion models are implemented.*\n");
  printf("*  Curvature-induced friction and dynamic surface can be taken  *\n");
  printf("*  into account.                                                *\n");
  printf("*                                                               *\n");
  printf("*****************************************************************\n");
  printf("\n\n");

  if (argc != 2) {
    printf("   Usage:  MoT-Voellmy <input filename>\n\n");
    exit(1);
  }

  /* Set up the calculation. */

  read_command_file(argv[1]);
  read_grid_file(grid_fn);      /* Load z0 and reference raster header. */
  read_init_file(m, n);
  
  t = 0.0;
  t_dump = 0.0;
  n_dump = 0;
  i_min = j_min = 0;
  i_max = m;                    /* (m+1) x (n+1) nodes, m x n cells! */
  j_max = n;
  strncpy(reason, "time limit was reached", 23);

  if (dyn_surf)
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        z[i][j] = z0[i][j];
  

  /* Time loop: */

  while (t < t_max) {

    printf("   main:  Step %5d,  t = %8.4f s,  %.0f m^3,  [%d,%d]x[%d,%d]\n",
           n_step, t, mov_vol, i_min, i_max, j_min, j_max);
    if (t >= t_dump) {
      writeout(t, h, b, z, u, v, 1, output_format_flag);
      t_dump += dt_dump;
      n_dump++;
    }

    /* Obtain the velocity at cell centers from velocities at nodes and the
       flow depths at nodes from the values at cell centers: */
    cc_huv(hn, uc, vc, h, u, v);

    for (i = i_min; i <= i_max; i++)
      for (j = j_min; j <= j_max; j++)
        memcpy(f_old[i][j], f_new[i][j], 3*sizeof(double));
        /* NB. f_old is needed in case the timestep needs to be repeated. */

    if (curve == 1)                     /* With curvature effcts */
      for (i = i_min; i < i_max; i++)
        for (j = j_min; j < j_max; j++)
          /* Normal force corrected for curvature effects */
          gz[i][j] = gz0[i][j] + 2.0*uc[i][j]*vc[i][j]*kxy[i][j]
                     + SQ(uc[i][j])*kxx[i][j] + SQ(vc[i][j])*kyy[i][j];

    if ((dt = find_dt(hn, u, v, gz, cfl)) < dt_min) {
      strncpy(reason, "timestep fell below lower bound", 32);
      printf("   main:  dt set to %.5f s.\n", dt);
      break;
    }

    src = source_terms(f_old, h, u, v, hn, uc, vc);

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
          break;                        /* Break out of i-loop; flag triggers */
                                        /* break statement below i-loop. */
        }
        continue;                       /* Start the i-loop over again; i is */
                                        /* incremented from i_min-1 to i_min */
      }

      for (j = j_min; j < j_max; j++) {

        /* Bed depth limits erosion, flow depth limits deposition: */
        if (eromod > 0 && src[i][j][0] > 0.0) {         /* Erosion */
          /* Check erosion rate limit: */
          src[i][j][0] = MIN( src[i][j][0], b[i][j]*dA[i][j]/(rrb*dt) );
          /* Update erosion reservoir: */
          b[i][j] -= src[i][j][0] * rrb * dt / dA[i][j];
        }
        else if (dep > 0 && src[i][j][0] < 0) {    /* Deposition */
          /* Check deposition rate limit: */
          src[i][j][0] = MAX( src[i][j][0], -f_old[i][j][0]/dt ); 
          /* Update deposit reservoir: */
          d[i][j] -= src[i][j][0] * rrd * dt / dA[i][j];
        }
        else src[i][j][0] = 0.0;

        /* Mass fluxes: */

        di = (u[i][j] > 0.0 ? -1 : 0);
        dj = (v[i][j] > 0.0 ? -1 : 0);

        dAx = (dy[i][j] - (MAX(0.0, v[i+di][j+1]) - MIN(0.0, v[i+di][j])) * dt)
              * u[i][j] * dt;
        dAy = (dx[i][j] - (MAX(0.0, u[i+1][j+dj]) - MIN(0.0, u[i][j+dj])) * dt)
              * v[i][j] * dt;
        dAd = abs(u[i+di][j+dj] * v[i+di][j+dj]) * SQ(dt);

        qhx = h[i+di][j] * dAx;
        qhy = h[i][j+dj] * dAy;
        qhd = h[i+di][j+dj] * dAd;

        f_new[i-1][j][0] -= qhx;
        f_new[i][j][0]   += (qhx + src[i][j][0]);
        f_new[i][j-1][0] -= qhy;
        f_new[i][j][0]   += qhx;
        f_new[i+di][j+dj][0] -= qhd;
        f_new[i-1-di][j-1-dj][0] += qhd;

        /* x-momentum fluxes: */

        uW = 0.5 * (u[i-1][j] + u[i][j]);
        uE = 0.5 * (u[i][j] + u[i+1][j]);
        vS = 0.5 * (v[i-1][j] + v[i][j]);
        vN = 0.5 * (v[i-1][j+1] + v[i][j+1]);
        di = (uW > 0.0 ? -1 : 0);
        dj = (vS > 0.0 ? -1 : 0);

        dAx = (dy[i-1][j] - (MAX(0.0, vN) - MIN(0.0, vS)) * dt) * uW * dt;
        dAy = (0.25 * (dx[i-1][j] + dx[i][j] + dx[i-1][j-1] + dx[i-1][j])
               - (MAX(0.0, uE) - MIN(0.0, uW)) * dt) * vS * dt;
        dAd = abs(uW * vS) * SQ(dt);

        qxx = f_new[i+di][j][1] * dAx;
        qxy = f_new[i][j+dj][1] * dAy;
        qxd = f_new[i+di][j+dj][1] * dAd;

        f_new[i-1][j][1] -= qxx;
        f_new[i][j][1]   += qxx;
        f_new[i][j-1][1] -= qxy;
        f_new[i][j][1]   += qxy;
        f_new[i+di][j+dj][1] -= qxd;
        f_new[i-1-di][j-1-dj][1] += qxd;
        
        /* y-momentum fluxes: */

        uW = 0.5 * (u[i][j-1] + u[i][j]);
        uE = 0.5 * (u[i+1][j-1] + u[i+1][j]);
        vS = 0.5 * (v[i][j-1] + v[i][j]);
        vN = 0.5 * (v[i][j] + v[i][j+1]);
        di = (uW > 0.0 ? -1 : 0);
        dj = (vS > 0.0 ? -1 : 0);

        dAx = (0.25 * (dy[i-1][j-1] + dy[i-1][j] + dy[i][j-1] + dy[i][j])
               - (MAX(0.0, vN) - MIN(0.0, vS)) * dt) * uW * dt;
        dAy = (dx[i][j]- (MAX(0.0, uE) - MIN(0.0, uW)) * dt) * vS * dt;
        dAd = abs(uW * vS) * SQ(dt);

        qyx = f_new[i+di][j][2] * dAx;
        qyy = f_new[i][j+dj][2] * dAy;
        qyd = f_new[i+di][j+dj][2] * dAd;

        f_new[i-1][j][2] -= qyx;
        f_new[i][j][2]   += qyx;
        f_new[i][j-1][2] -= qyy;
        f_new[i][j][2]   += qyy;
        f_new[i+di][j+dj][2] -= qyd;
        f_new[i-1-di][j-1-dj][2] += qyd;

        /* Pressure force exerted by mass cell (i,j). Note that curvature
           effects are neglected here! */
        press = 0.5 * gz[i][j] * SQ(h[i][j]) * dt;
        aux = press * dy[i][j];
        auy = press * dx[i][j];
        f_new[i][j][1]   -= (aux - src[i][j][1]*dt);
        f_new[i+1][j][1] += aux;
        f_new[i][j][2]   -= (auy - src[i][j][2]*dt);
        f_new[i][j+1][2] += auy;

        /* Test for negative flow heights: */
        if (f_new[i][j][0] < 0.0) {
          repeat_flag = 1;
          break;                        /* Break out of j-loop, start next */
        }                               /* iteration of i-loop. */

        /* Now apply the pressure gradient: */
/*        aux = dy[i+1][j] * press; */          /* Pressure to E and W */
/*        f_new[i+1][j][1] += aux; 
        f_new[i][j][1] -= aux; 
        auy = dx[i][j+1] * press; */          /* Pressure to N and S */
/*        f_new[i][j+1][2] += auy;
        f_new[i][j][2] -= auy; */

        /* Reset boundary cells if necessary: */
        if (i_min == 1) {
          f_new[0][j][0] = 0.0;
          f_new[0][j][1] = 0.0;
          f_new[0][j][2] = 0.0;
        }
        if (i_max == m+1) {
          f_new[m+1][j][0] = 0.0;
          f_new[m+2][j][1] = 0.0;
          f_new[m+1][j][2] = 0.0;
        }
      }
    }

    /* Reset boundary cells if necessary: */
    if (j_min == 1)
      for (i = 0; i < m+2; i++) {
        f_new[i][0][0] = 0.0;
        f_new[i][0][1] = 0.0;
        f_new[i][0][2] = 0.0;
      }

    if (j_max == n+1)
      for (i = 0; i < m+2; i++) {
        f_new[i][n+1][0] = 0.0;
        f_new[i][n+1][1] = 0.0;
        f_new[i][n+2][2] = 0.0;
      }

    /* If the momentum vector in a cell reverses direction, arrest
       the cell unless the new direction is downhill: */
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        if (f_old[i][j][1]*f_new[i][j][1]
                  + f_old[i][j][2]*f_new[i][j][2] < 0.0
            && f_new[i][j][1]*gx[i][j] + f_new[i][j][2]*gy[i][j] < 0.0) {
          if (dep == 1) {
            d[i][j] += f_new[i][j][0] / dA[i][j];
            printf("dc = %f ", d[i][j]);
            f_new[i][j][0] = 0.0;
          }
          f_new[i][j][1] = 0.0;
          f_new[i][j][2] = 0.0;
        }
    
    /* Update surface elevation for dynamic bed computation: */
    if (dyn_surf) {
      for (i = i_min; i <= i_max; i++)
        for (j = j_min; j <= j_max; j++)
          /* Add bed layer and deposited layer to surface. */
          z[i][j] = z0[i][j] + (b[i][j] + d[i][j]) * g / gz0[i][j]; 
      update_surface(z); 
    }   

    /* Update boundaries and test if avalanche still moves: */
    primivar(f_new, h, u, v);
    mom_tot = update_boundaries(f_new);
    if (mom_tot < mom_thr && n_step > 10) {
      strncpy(reason, "avalanche has stopped", 24);
      break;                            /* Break out of time loop. */
    }

    /* Update time: */
    t += dt;
    n_step++;
  }

  /* End of time loop */

  
  writeout(t, h, b, z, u, v, 2, output_format_flag);
  deallocate();
  
  printf("\n   Simulation terminated because %s.\n\n", reason);
  exit(0);

}

/**********************/
/*  End of main(...)  */
/**********************/


/*******************/
/*                 */
/*  primivar(...)  */
/*                 */
/*******************/

/* Computes the primitive variables h, u, v from the conservative quantities
   h dA, h u dA, h v dA. */

void primivar(double ***f, double **h, double **u, double **v)

{
  int i, j;

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      h[i][j] = f[i][j][0] / dA[i][j];
      /* u[0][j] and v[i][0] need special treatment: */
      if (i_min > 0)
        u[i][j] = 2.0 * f[i][j][1] / MAX(h_min * (dA[i-1][j] + dA[i][j]),
                                         f[i-1][j][0] + f[i][j][0]);
      else
        u[0][j] = f[i][j][1] / MAX(h_min*dA[0][j], f[0][j][0]);
      if (j_min > 0)
        v[i][j] = 2.0 * f[i][j][2] / MAX(h_min * (dA[i][j-1] + dA[i][j]),
                                         f[i][j-1][0] + f[i][j][0]);
      else
        v[i][j] = f[i][j][2] / MAX(h_min*dA[i][j], f[i][j][0]);
    }
    /* Add the top row of v-values at j = j_max: */
    v[i][j_max] = 2.0 * f[i][j_max][2]
                  / MAX(h_min * (dA[i][j_max-1] + dA[i][j_max]),
                        f[i][j_max-1][0] + f[i][j_max][0]);
  }

  /* Add the right-most row of u-values at i = i_max: */
  for (j = j_min; j < j_max; j++)
    u[i_max][j] = 2.0 * f[i_max][j][1]
                  / MAX(h_min * (dA[i_max-1][j] + dA[i_max][j]),
                        f[i_max-1][j][0] + f[i_max][j][0]);
}

/**************************/
/*  End of primivar(...)  */
/**************************/


/*****************/
/*               */
/*  cc_huv(...)  */
/*               */
/*****************/

/* Find the velocity components at the cell centers and the flow depth at
   the cell corners by suitably weighted averaging. */

void cc_huv(double **hn, double **uc, double **vc, double **h, double **u,
            double **v)

{
  int i, j;

  for (i = i_min; i < i_max; i++)
    for (j = j_min; j < j_max; j++) {
      uc[i][j] = 0.25 * (u[i][j] + u[i][j+1] + u[i+1][j] + u[i+1][j+1]);
      vc[i][j] = 0.25 * (v[i][j] + v[i][j+1] + v[i+1][j] + v[i+1][j+1]);
    }

  for (i = i_min+1; i < i_max; i++)
    for (j = j_min+1; j < j_max; j++) {
      hn[i][j] = 0.25 * (h[i-1][j-1] + h[i-1][j] + h[i][j-1] + h[i][j]);
  /* West and east borders, i = i_min, i = i_max: */
  for (j = j_min+1; j < j_max; j++) {
    hn[i_min][j] = 0.25 * (h[i_min+1][j-1] + h[i_min+1][j]);
    hn[i_max][j] = 0.25 * (h[i_max-1][j-1] + h[i_max-1][j]);
  }
  /* South and north borders, j = j_min, j = j_max: */
  for (i = i_min+1; i < i_max; i++) {
    hn[i][j_min] = 0.25 * (h[i-1][j_min+1] + h[i][j_min+1]);
    hn[i][j_max] = 0.25 * (h[i-1][j_max-1] + h[i][j_max-1]);
  }
  /* SW, NW, SE, NE corner points: */
  hn[i_min][j_min] = 0.25 * h[i_min][j_min];
  hn[i_min][j_max] = 0.25 * h[i_min][j_max-1];
  hn[i_max][j_min] = 0.25 * h[i_max-1][j_min];
  hn[i_max][j_max] = 0.25 * h[i_max-1][j_max-1];
}

/************************/
/*  End of cc_huv(...)  */
/************************/


/***********************/
/*                     */
/*  source_terms(...)  */
/*                     */
/***********************/

/* Computes source terms in the equations for the conservative fields.
   The use of a staggered grid requires calculation of several parameters
   in cell centers and on nodes. */

double ***source_terms(double ***f, double **h, double **u, double **v)

{
  int    i, j, variant;
  double s, dir_cos, dir_sin, hdA, drag;
  double uS, sS, vW, sW;
  double gxW, gyW, gzW, gxS, gyS, gzS;
  double mu_loc;                        /* Including forest effects */

  variant = 2*para + forest;            /* 0: constant, no forest
                                           1: constant, with forest
                                           2: variable, no forest
                                           3: variable, with forest */

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      /* The coordinate system is non-orthogonal, thus the speed s must be
         calculated with the full metric tensor! */
      s = sqrt(0.25*SQ(u[i][j]+u[i+1][j]) + 0.25*SQ(v[i][j]+v[i][j+1])
               + 0.5*G_xy[i][j] * (u[i][j]+u[i+1][j]) * (v[i][j]+v[i][j+1]));

      switch(variant) {
        case 1 :
          mu_loc = mu_g + 0.5*kp * (1.0+SQ(mu[i][j])) * nD[i][j]*h[i][j];
          drag = (k_g + 0.5*cD*nD[i][j]*h[i][j]) * SQ(v_abs) * dA[i][j];
          break;
        case 3 :
          mu_loc = mu[i][j] + 0.5*kp * (1.0+SQ(mu[i][j])) * nD[i][j]*h[i][j];
          drag = (k[i][j] + 0.5*cD*nD[i][j]*h[i][j]) * SQ(v_abs) * dA[i][j];
          break;
        case 2 :
          mu_loc = mu[i][j];
          drag = k[i][j] * SQ(v_abs) * dA[i][j];
          break;
        case 0 :
          mu_loc = mu_g;
          drag = k_g * SQ(v_abs) * dA[i][j];
          break;
      }

      /* Erosion term: */
      if (eromod == 1)                          /* RAMMS erosion model */
        src[i][j][0] = k_erod * s * dA[i][j];

      else if (eromod == 2) {                 /* IsJo erosion model */
        if (s > 0.0)
          src[i][j][0]
          = (k[i][j] * s
             - (tau_c[i][j] - (mu[i][j]-mu_s[i][j])*gz[i][j]*h[i][j]) / s)
            * dA[i][j];
        else
          src[i][j][0] = 0.0;
      }
	    
      vW = 0.25 * (v[i-1][j] + v[i-1][j+1] + v[i][j] + v[i][j+1]);
      gxW = 0.5 * (gx[i-1][j] + gx[i][j]);
      gyW = 0.5 * (gy[i-1][j] + gy[i][j]);
      gzW = 0.5 * (gz[i-1][j] + gz[i][j]);
      hdA = 0.5 * (f_old[i-1][j][0] + f_old[i][j][0]);
      sW = sqrt(SQ(u[i][j]) + SQ(vW) + (G_xy[i-1][j]+G_xy[i][j])*u[i][j]*vW);

      uS = 0.25 * (u[i][j-1] + u[i][j] + u[i+1][j-1] + u[i+1][j]);
      gxS = 0.5 * (gx[i][j-1] + gx[i][j]);
      gyS = 0.5 * (gy[i][j-1] + gy[i][j]);
      gzS = 0.5 * (gz[i][j-1] + gz[i][j]);
      hdA = 0.5 * (f_old[i][j-1][0] + f_old[i][j][0]);
      sS = sqrt(SQ(uS) + SQ(v[i][j]) + (G_xy[i][j-1]+G_xy[i][j])*uS*v[i][j]);

      /* Momentum sources (gravity and friction), x-direction: */
      if (sW > 0.01) {
        dir_cos = u[i][j] / sW;
        src[i][j][1] = (gxW - dir_cos*mu[i][j]*gzW) * hdA
                        - dir_cos * k[i][j]*SQ(sW) * 0.5*(dA[i-1][j]+dA[i][j]);
      }
      else {
        dir_cos = gxW / sqrt(SQ(gxW) + SQ(gyW)
                             + (G_xy[i-1][j]+G_xy[i][j]) * gxW * gyW);
        src[i][j][1] = (gxW > 0.0 \
           ? MAX((gxW - dir_cos*mu[i][j]*gzW)*hdA, 0.0) \
           : MIN((gxW - dir_cos*mu[i][j]*gzW)*hdA, 0.0));
      }
    }

    /* Momentum sources (gravity and friction), y-direction: */
    if (sS > 0.01) {
      dir_sin = v[i][j] / sS;
      src[i][j][2] = (gyS - dir_sin*mu[i][j]*gzS)
                       * 0.5 * (f_old[i][j-1][0] + f_old[i][j][0])
                     - dir_sin * k[i][j]*SQ(sS) * 0.5*(dA[i][j-1]+dA[i][j]);
    }
    else {
      dir_sin = gyS / sqrt(SQ(gxS) + SQ(gyS)
                             + (G_xy[i][j-1]+G_xy[i][j]) * gxS * gyS);
      src[i][j][2] = (gyS > 0.0 \
           ? MAX((gyS - dir_sin*mu[i][j]*gzS)*hdA, 0.0) \
           : MIN((gyS - dir_sin*mu[i][j]*gzS)*hdA, 0.0));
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

/* The time step is computed on the basis of the maximum velocity of the
   forward "acoustic" wave. Note that source terms have the potential to
   "empty" a cell more quickly; the main routine checks for this and repeats
   a time step with reduced dt if necessary. The staggered grid makes it
   costly to compute velocities at a single point; therefore we use u and v
   with the same indices and also neglect the contribution from the mixed
   term in the metric. */

double find_dt(double **h, double **u, double **v, double **gz, double cfl)

{
  int i, j;
  double dt = 1000.0, aux;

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

/* This function is called to (i) determine whether the flow has effectively
   stopped, (ii) update the fields of maximum values, and (iii) determine the
   "active" region of the computational domain, i.e., the smallest rectangle
   outside of which the flow height or the speed are below user-specified
   thresholds. (One row of cells is added in every direction to prevent
   spurious effects.) */

double update_boundaries(double ***f)

{
  int    i, j, flag = 0;
  double mom = 0.0, speed, vsq, vol_min;

  mov_vol = 0.0;
  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      vol_min = h_min * dA[i][j];
      /* Speed^2 in the middle of h-cells */
      vsq = 0.25 * (SQ(u[i][j]+u[i+1][j]) + SQ(v[i][j]+v[i][j+1]));
      speed = sqrt(vsq);
      if (speed > 100.0)
        printf("   (%3d,%3d)  s = %f m/s  h = %f m\n", i, j, speed, h[i][j]);

      /* Boundaries of active domain */	    
      if (f[i][j][0] > vol_min && speed > u_min) {
        mov_vol += f[i][j][0];
        mom += speed * dA[i][j];
        /* Maximum fields, written to file(s) at end of run. */
        h_max[i][j] = MAX(h_max[i][j], h[i][j]);
        if (speed > s_max[i][j]) {
          s_max[i][j] = speed;
          u_max[i][j] = u[i][j];
          v_max[i][j] = v[i][j];
          p_max[i][j] = vsq;
        }
        if (eromod > 0)                   /* Update erodible snow depth */
          b_min[i][j] = MIN(b[i][j], b_min[i][j]);
        if (dep > 0)
          d_max[i][j] = MAX(d[i][j], d_max[i][j]);
      }
    }
  }

  /* Determine new i_min: */
  for (i = i_min; i < MIN(m, i_max+1); i++) {
    for (j = j_min; j < MIN(n, j_max+1); j++) {
      if ((h[i][j] > h_min && u[i][j] < -u_min)
          || (h[i-1][j] > h_min && u[i][j] > u_min)) {
        flag = 2;
        break;
      }
      if (h[i][j] > h_min
          && (u[i+1][j] > u_min || v[i][j] < -u_min || v[i][j+1] > u_min))
        flag = 1;
    }
    if (flag == 2) {
      i--;
      break;
    }
    else if (flag == 1)
      break;
  }
  i_min = MAX(1, i);

  /* Determine new i_max: */
  flag = 0;
  for (i = i_max; i > MAX(0, i_min-1); i--) {
    for (j = j_min; j < MIN(n, j_max+1); j++) {
      if ((h[i][j] > h_min && u[i+1][j] > u_min)
          || (h[i+1][j] > h_min && u[i+1][j] < -u_min)) {
        flag = 2;
        break;
      }
      if (h[i][j] > h_min
          && (u[i][j] < -u_min || v[i][j] < -u_min || v[i][j+1] > u_min))
        flag = 1;
    }
    if (flag == 2) {
      i++;
      break;
    }
    else if (flag == 1)
      break;
  }
  i_max = MIN(m, i);

  /* Determine new j_min: */
  flag = 0;
  for (j = j_min; j < MIN(n, j_max+1); j++) {
    for (i = i_min; i < i_max; i++) {
      if ((h[i][j] > h_min && v[i][j] < -u_min)
          || (h[i][j-1] > h_min && v[i][j] > u_min)) {
        flag = 2;
        break;
      }
      if (h[i][j] > h_min
          && (v[i][j+1] > u_min || u[i][j] < -u_min || u[i+1][j] > u_min))
        flag = 1;
    }
    if (flag == 2) {
      j--;
      break;
    }
    else if (flag == 1)
      break;
  }
  j_min = MAX(1, j);

  /* Determine new j_max: */
  flag = 0;
  for (j = j_max; j > MAX(0, j_min-1); j--) {
    for (i = i_min; i < i_max; i++) {
      if ((h[i][j] > h_min && v[i][j+1] > u_min)
          || (h[i][j+1] > h_min && v[i][j+1] < -u_min)) {
        flag = 2;
        break;
      }
      if (h[i][j] > h_min
          && (v[i][j] < -u_min || u[i][j] < -u_min || u[i+1][j] > u_min))
        flag = 1;
    }
    if (flag == 2) {
      j++;
      break;
    }
    else if (flag == 1)
      break;
  }
  j_max = MIN(n, j);

  return(mom);
}

/***********************************/
/*  End of update_boundaries(...)  */
/***********************************/


/****************************/
/*                          */
/*  read_command_file(...)  */
/*                          */
/****************************/

/* The command file given on the command line is parsed for the values of
   variables and some basic consistency checks are performed. The parameters
   have to appear in a specific order and must be preceded by the correct
   keyword, but the amount of white space is free. */

void read_command_file(char *ifn)

{
  FILE   *ifp;                      /* Pointer to input file handle */
  char   file_version[20], tstr[20];
  char   utm_str[5];                /* String with number of UTM zone */
  char   *tail;                     /* Ptr. to hemisphere attr. of UTM_str */
  char   output_format[32];         /* String designating output format
                                       ESRI_ASCII_Grid or Binary_Terrain */
  char   erosion[20];               /* Type of entrainment law:
                                       "none", "RAMMS", "IsJo". */
  char   gradient[16];              /* Local/global bed friction coefficient */
  char   dep_flag[16];              /* Flag for deposition (no, yes)*/
  char   dyn_surf_switch[16];       /* Flag for dynamical surface (no, yes) */
  int    lest = 0;                  /* Counts # variables read */

  if ((ifp = fopen(ifn, "r")) == NULL) {
    printf("   Failed to open %s. STOP!\n\n", ifn);
    exit(1);
  }

  /* Read parameter values.
     This is a less safe scanning routine than in SL-1D, but it should do
     for this purpose. */
  
  fscanf(ifp, "MoT-Voellmy input file version %s\n#\n", file_version);
  if (strcmp(file_version, INPUT_VERSION)) {
    printf("   Input file format version %s not supported. STOP!\n\n",
           file_version);
    exit(11);
  }
  lest += fscanf(ifp, "Area of Interest %s\n", topo_name);
  printf("   %2d  topo_name = %s\n", lest, topo_name);
  lest += fscanf(ifp, "UTM zone %s\n", utm_str);
  printf("   %2d  utm_str   = %s\n", lest, utm_str);
  lest += fscanf(ifp, "EPSG geodetic datum code %d\n", &epsg);
  printf("   %2d  epsg      = %d\n", lest, epsg);
  lest += fscanf(ifp, "Run name %s\n#\n", run_name);
  printf("   %2d  run_name  = %s\n", lest, run_name);
  lest += fscanf(ifp, "Grid filename %s\n", grid_fn);
  printf("   %2d  grid_fn   = %s\n", lest, grid_fn);
  lest += fscanf(ifp, "Release depth filename %s\n", h_fn);
  printf("   %2d  h_fn      = %s\n", lest, h_fn);
  lest += fscanf(ifp, "Bed depth filename %s\n", b_fn);
  printf("   %2d  b_fn      = %s\n", lest, b_fn);
  lest += fscanf(ifp, "Bed shear strength filename %s\n", tauc_fn);
  printf("   %2d  tauc_fn   = %s\n", lest, tauc_fn);
  lest += fscanf(ifp, "Forest data filename %s\n", nD_fn);
  printf("   %2d  nD_fn     = %s\n", lest, nD_fn);
  lest += fscanf(ifp, "Start velocity u filename %s\n", u_fn);
  printf("   %2d  u_fn      = %s\n", lest, u_fn);
  lest += fscanf(ifp, "Start velocity v filename %s\n", v_fn);
  printf("   %2d  v_fn      = %s\n", lest, v_fn);
  
  lest += fscanf(ifp, "Output filename root %s\n", out_fn);
  printf("   %2d  out_fn    = %s\n", lest, out_fn);
  lest += fscanf(ifp, "Output format %s\n#\n", output_format);
  if (!strncmp(output_format, "ESRI_ASCII_Grid", 16))
    output_format_flag = 'a';
  else if (!strncmp(output_format, "Binary_Terrain", 15))
    output_format_flag = 'b';
  else {
    printf("   read_command_file:  Output format %s not supported. STOP!\n\n",
           output_format);
    exit(11);
  }
  printf("   %2d  output_format_flag = %c\n", lest, output_format_flag);

  /* Read the value of the gravitational constant as a string, check for the
     decimal sign (period or comma) and set the locale to "C" for the former
     and to "nb-NO" for the latter. */
  lest += fscanf(ifp, "Gravitational acceleration (m/s^2) %s\n", tstr);
  if (strchr(tstr, '.') != NULL) {
    setlocale(LC_NUMERIC, "C");         /* Locale is guaranteed to exist. */
    printf("   %2d  read_command_file:  LC_NUMERIC set to C.\n", lest);
  }
  #ifdef WINDOWS
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "no_NO.UTF-8") != NULL)
      printf("   read_command_file:  LC_NUMERIC set to no_NO.UTF-8.\n", lest);
    else {
      printf("   read_command_file:  Cannot switch to nb-NO. STOP!\n\n", lest);
      exit(98);
    }
  }
  #endif /* defined WINDOWS */
  #ifdef LINUX
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "nb_NO.UTF-8") != NULL)
      printf("   read_command_file:  LC_NUMERIC set to nb_NO.\n");
    else {
      printf("   read_command_file:  Cannot switch to nb_NO.UTF-8. STOP!\n\n");
      exit(98);
    }
  }
  #endif /* defined LINUX */
  else {
    printf("   read_command_file:  No decimal sign in value of g. STOP!\n\n");
    printf("                       g = %s\n", tstr);
    exit(99);
  }
  sscanf(tstr, "%lf", &g);
  printf("   %2d  g   = %f\n", lest, g);

  /* Continue to read normally. */
  lest += fscanf(ifp, "Density (kg/m^3) %lf\n", &rho);
  printf("   %2d  rho = %f\n", lest, rho);
  lest += fscanf(ifp, "Rheology %s\n", rheology);
  printf("   %2d  rheology  = %s\n", lest, rheology);
  lest += fscanf(ifp, "Parameters %s\n", params);
  printf("   %2d  params    = %s\n", lest, params);
  if (!strncmp(params, "constant", 9)) {
    para = 0;
    lest += fscanf(ifp, "Dry-friction coefficient (-) %lf\n", &mu_g);
    lest += fscanf(ifp, "Turbulent drag coefficient (-) %lf\n", &k_g);
    printf("   %2d  mu  = %f\n", lest-1, mu_g);
    printf("   %2d  k   = %f\n", lest, k_g);
  }
  else {
    para = 1;
    lest += fscanf(ifp, "Dry-friction coefficient (-) %s\n", mu_fn);
    lest += fscanf(ifp, "Turbulent drag coefficient (-) %s\n#\n", k_fn);
    printf("   %2d  mu_fn   = %s\n", lest-1, mu_fn);
    printf("   %2d  k_fn    = %s\n", lest, k_fn);
  }

  lest += fscanf(ifp, "Centrifugal effects %s\n", curveff);
  printf("   %2d  curveff   = %s\n", lest, curveff);
  if (!strncmp(curveff, "yes", 4) || !strncmp(curveff, "Yes", 4))
    curve = 1;

  lest += fscanf(ifp, "Forest effects %s\n", foresteff);
  printf("   %2d  foresteff = %s\n", lest, foresteff);
  if (!strncmp(foresteff, "yes", 4) || !strncmp(foresteff, "Yes", 4))
    forest = 1;
  lest += fscanf(ifp, "Passive earth-pressure coeff. (-) %lf\n", &kp);
  printf("   %2d  kp        = %f\n", lest, kp);
  lest += fscanf(ifp, "Tree drag coefficient (-) %lf\n", &cD);
  printf("   %2d  cD        = %f\n", lest, cD);

  lest += fscanf(ifp, "Entrainment %s\n", erosion);
  printf("   %2d  erosion   = %s\n", lest, erosion);
  if (!strncmp(erosion, "none", 5))
    eromod = 0;
  else if (!strncmp(erosion, "RAMMS", 6))
    eromod = 1;
  else if (!strncmp(erosion, "IsJo", 5))
    eromod = 2;
  else {
    printf("   Entrainment model \"%s\" not implemented.\n", erosion);
    printf("   Calculation is carried out without entrainment.\n\n");
    eromod = 0;
  }
  printf("   %2d  eromod    = %1d\n", lest, eromod);
  lest += fscanf(ifp, "Erosion coefficient (-) %lf\n", &k_erod);
  if (eromod == 0 || eromod == 2)
    k_erod = 0.0;                       /* No need for erosion coefficient */
  else if (eromod == 1 && k_erod <= 0.0) {
    printf("   Warning:  You need k_erod > 0 to obtain erosion!\n");
    k_erod = 0.0;
  }
  printf("   %2d  k_erod    = %5.3f\n", lest, k_erod);

  lest += fscanf(ifp, "Bed strength profile %s\n", gradient);
  printf("   %2d  gradient  = %s\n", lest, gradient);
  if (!strncmp(gradient, "constant", 9))
    grad = 0;
  else if (!strncmp(gradient, "global", 7))
    grad = 1;
  else if (!strncmp(gradient, "local", 6))
    grad = 2;
  else {
    printf("   Bad property %s of bed strength profile. STOP!\n\n", gradient);
    exit(12);
  }
  if (grad < 2) {
    lest += fscanf(ifp, "Bed friction coefficient (-) %lf\n", &mu_s0);
    if (grad == 0 && mu_s0 != 0.0) {
      mu_s0 = 0.0;
      printf("   %2d  mu_s0 set to 0.\n", lest);
    }
    else
      printf("   %2d  mu_s0     = %6.4f\n", lest, mu_s0);
  }
  else {
    lest += fscanf(ifp, "Bed friction coefficient (-) %s\n", mu_s_fn);
    printf("   %2d  mu_s_fn = %s\n", lest, mu_s_fn);
  }
  lest += fscanf(ifp, "Bed density (kg/m^3) %lf\n", &rho_b);
  printf("   %2d  rho_b     = %.2f\n", lest, rho_b);

  lest += fscanf(ifp, "Deposition %s\n", dep_flag);
  if (!strncmp(dep_flag, "no", 3))
    dep = 0;
  else if (!strncmp(dep_flag, "yes", 4))
    dep = 1;
  else {
    printf("   Invalid value of dep_flag -- %s, dep set to 0.\n", dep_flag);
    dep = 0;
  }
  printf("   %2d  dep       = %d\n", lest, dep);

  lest += fscanf(ifp, "Evolving geometry %s\n#\n", dyn_surf_switch);
  if (!strncmp(dyn_surf_switch, "no", 3))
    dyn_surf = 0;
  else if (!strncmp(dyn_surf_switch, "yes", 4))
    dyn_surf = 1;
  if (dyn_surf == 0 || (dyn_surf == 1 && eromod == 0)) {
    printf("   %2d  dyn_surf changed from %d to 0.\n", lest, dyn_surf);
    dyn_surf = 0;
  }
  else
    printf("   %2d  dyn_surf  = %d\n", lest, dyn_surf);

  lest += fscanf(ifp, "Simulation time (s) %lf\n", &t_max);
  printf("   %2d  t_max     = %f\n", lest, t_max);
  lest += fscanf(ifp, "Minimum time step (s) %lf\n", &dt_min);
  printf("   %2d  dt_min    = %f\n", lest, dt_min);
  lest += fscanf(ifp, "Maximum time step (s) %lf\n", &dt_max);
  printf("   %2d  dt_max    = %f\n", lest, dt_max);
  lest += fscanf(ifp, "Output interval (s) %lf\n", &dt_dump);
  printf("   %2d  dt_dump   = %f\n", lest, dt_dump);
  lest += fscanf(ifp, "Write velocity vectors %s\n", write_vectors);
  printf("   %2d  vectors   = %s\n", lest, write_vectors);
  lest += fscanf(ifp, "Minimum flow depth (m) %lf\n", &h_min);
  printf("   %2d  h_min     = %f\n", lest, h_min);
  lest += fscanf(ifp, "Minimum speed (m/s) %lf\n", &u_min);
  printf("   %2d  u_min     = %f\n", lest, u_min);
  lest += fscanf(ifp, "Momentum threshold (kg m/s) %lf\n", &mom_thr);
  printf("   %2d  mom_thr   = %f\n", lest, mom_thr);
  lest += fscanf(ifp, "Initial CFL number (-) %lf\n", &cfl);
  printf("   %2d  CFL       = %f\n", lest, cfl);

  fclose(ifp);

  if (lest != 39) {
     printf("   %d items read instead of 35. STOP!\n\n", lest);
     exit(21);
  }
  
  /* Check values for consistency and compute some derived quantities. */

  if (strlen(u_fn) > 0 || strlen(v_fn) > 0)
    restart = 1;                        /* File with start velocity present */
  
  utm_code = strtol(utm_str, tail, 10);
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
  
  if (rho <= 0.0) {
    printf("   Density has unphysical value %.1f kg/m^3. STOP!\n\n", rho);
    exit(13);
  }
  if (rho_b <= 0.0) {
    printf("   Bed density > 0 is required. STOP!\n\n");
    exit(13);
  }
  if (g < 0.0) {
    printf("   Gravity constant has unphysical value %.2f m/s^2. STOP!\n\n", g);
    exit(13);
  }

  if (strcmp(rheology, "Voellmy")) {
    printf("   Rheology \"%s\" not supported in this version. STOP!\n\n",
           rheology);
    exit(12);
  }
  if (strcmp(params, "constant") && strcmp(params, "variable")) {
    printf("   Parameters must be either \"constant\" or \"variable\".\n");
    printf("   Set to \"%s\". STOP!\n\n", params);
    exit(13);
  }
  if (!strcmp(params, "constant") && (mu_g < 0.0 || k_g < 0.0)) {
    printf("   mu >= 0 and k >= 0 required. STOP!\n\n");
    exit(15);
  }
  if (!strncmp(params, "variable", 9) && (strstr(mu_fn, "_mu.asc") == NULL)) {
    printf("   NB:  Dry-friction coefficient file does not end in '_mu.asc'.\n");
    printf("        %s\n", mu_fn);
  }
  if (!strncmp(params, "variable", 9) && (strstr(k_fn, "_k.asc") == NULL)) {
    printf("   NB:  Turb.-friction parameter file does not end in '_k.asc'.\n");
    printf("             %s\n", k_fn);
  }
  if (!strncmp(gradient, "local", 6) && (strstr(mu_s_fn, "_mu_s.asc") == NULL)) {
    printf("   NB:  Bed-friction coefficient file does not end in '_mu_s.asc'.\n");
    printf("        %s\n", mu_fn);
  }

  if (rho_b <= 0.0) {
    printf("   Bed density > 0 required, set to %.2f kg/m^3.\n", rho);
    rho_b = rho;
  }
  rrb = rho / rho_b;
  rrd = rho / rho_d;

  if (t_max < 0.0) {
    printf("   t_max must be >= 0.0, set to %.1f s. STOP!\n\n", t_max);
    exit(16);
  }
  if (dt_min <= 0.0 || dt_min > dt_max) {
    printf("   0.0 < dt_min <= dt_max required. STOP!\n\n");
    exit(17);
  }

  if (strncmp(write_vectors, "yes", 4) && strncmp(write_vectors, "no", 3)) {
    printf("   Value of \'Write velocity vectors\' must be \'yes\'");
    printf(" or \'no\'. STOP!\n\n");
    exit(18);
  }

  if (h_min <= 0.0 || u_min <= 0.0 || mom_thr <= 0.0) {
    printf("   h_min, u_min, mom_thr > 0 required. STOP!\n\n");
    exit(18);
  }
  mom_thr /= rho;
  
  strcpy(max_fn, out_fn);
  if ((strrchr(max_fn, '.') == NULL && strlen(max_fn) > 252)
      || (strrchr(max_fn, '.') != NULL
          && (int) (strrchr(max_fn, '\0') - max_fn) > 251)) {
    printf("   Cannot create filename for max. values. STOP!\n\n");
    exit(20);
  }
  else if (strrchr(max_fn, '.') == NULL)
    strcat(max_fn, ".max");
  else
    strcpy(strrchr(max_fn, '.'), ".max");
}

/******************************/
/* End of read_command_file() */
/******************************/


/*************************/
/*                       */
/*  read_grid_file(...)  */
/*                       */
/*************************/

/* Reads the grid file containing all the geometrical information needed. */

void read_grid_file(char *grid_fn)

{
  FILE   *gfp;
  char   nodeline[256], xll[10], yll[10];
  int    NaN;
  short  shorty;
  float  floaty;
  double doubl;

  if ((gfp = fopen(grid_fn, "r")) == NULL) {
    printf("   read_grid_file:  Failed to open %s. STOP!\n\n", grid_fn);
    exit(11);
  }

  /* Read the header, which will be used in the output files: */
  fscanf(gfp, "ncols %d\nnrows %d\n%s %lf\n%s %lf\n",
         &m, &n, xll, &xllcorner, yll, &yllcorner);
  fscanf(gfp, "cellsize %lf\nNODATA_value %d\n", &cellsize, &NaN);
  if (!strcmp(xll, "xllcenter"))            /* If necessary, convert cell */
    xllcorner -= (0.5*cellsize);            /* center to cell corner      */
  if (!strcmp(yll, "yllcenter"))            /* coordinates */
    yllcorner -= (0.5*cellsize);

  if (output_format_flag == 'a') {          /* Write ESRI ASCII Grid */
    sprintf(header, "ncols        %d\nnrows        %d\nxllcorner    %f\n",
            m, n, xllcorner);
    sprintf(nodeline, "yllcorner    %f\ncellsize     %f\nNODATA_value -9999\n",
            yllcorner, cellsize);
    strcat(header, nodeline);
  }
  else if (output_format_flag == 'b') {     /* Write Binary Terrain */
    strncpy(header, "binterr1.3", 10);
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
    doubl = xllcorner;
    memcpy(header+28, &doubl, 8);           /* bth.W_ext */
    doubl = xllcorner + m*cellsize;
    memcpy(header+36, &doubl, 8);           /* bth.E_ext */
    doubl = yllcorner;
    memcpy(header+44, &doubl, 8);           /* bth.S_ext */
    doubl = yllcorner + n*cellsize;
    memcpy(header+52, &doubl, 8);           /* bth.N_ext */
    shorty = (short) 0;
    memcpy(header+60, &shorty, 2);          /* bth.prj_flag */
    floaty = (float) 1.0;
    memcpy(header+62, &floaty, 4);          /* bth.scale */
    strncpy(header+66, "MoT-Voellmy "VERSION, 24);
    strncpy(header+150, " s", 2);           /* Time units */
  }

  fclose(gfp);
  
  /* Allocate all dynamic arrays and read the z-coordinates: */
  allocate();

  read_raster(grid_fn, z0, m, n, xllcorner, yllcorner, cellsize, 0);
  
  update_surface(z0); 
  
}

/***************************/
/* End of read_grid_file() */
/***************************/


/*************************/
/*                       */
/*  update_surface(...)  */
/*                       */
/*************************/

/* Compute slope and curvature components for given surface. */

void update_surface(double **Z)

{
  int i, j;
  double aux, auy, auz, dzdx, dzdy;
  double d2zdx2, d2zdy2, d2zdxy;
  double cs2 = SQ(cellsize);

  /* Calculate the quantities that are used in the simulation: */
  for (i = 0; i < m; i++)
    for (j = 0; j < n; j++) {
      /* Slope angles and cell sizes */
      if (i == 0)
        dzdx = (Z[1][j] - Z[0][j]) / cellsize;    /* dz/dx */
      else if (i == m-1)
        dzdx = (Z[m-1][j] - Z[m-2][j]) / cellsize;
      else
        dzdx = 0.5 * (Z[i+1][j]-Z[i-1][j]) / cellsize;
      if (j == 0)
        dzdy = (Z[i][1] - Z[i][0]) / cellsize;    /* dz/dy */
      else if (j == n-1)
        dzdy = (Z[i][n-1] - Z[i][n-2]) / cellsize;
      else 
        dzdy = 0.5 * (Z[i][j+1] - Z[i][j-1]) / cellsize;
      aux = sqrt(1.0 + SQ(dzdx));
      auy = sqrt(1.0 + SQ(dzdy));
      auz = 1.0 + SQ(dzdx) + SQ(dzdy);
      dx[i][j] = cellsize * aux;
      dy[i][j] = cellsize * auy;
      gx[i][j] = -g * dzdx * aux / auz;
      gy[i][j] = -g * dzdy * auy / auz;
      auz = sqrt(auz);
      gz0[i][j] = g / auz;      /* Count normal component of gravity positive */
      gz[i][j] = gz0[i][j];     /* May be modified for centripetal acceler. */
      dA[i][j] = cs2 * auz;

      /* Off-diagonal element of metric tensor (normalized for use with
         physical instead of contravariant velocity components) */
      G_xy[i][j] = dzdx * dzdy / (aux*auy);

      /* Curvature tensor */
      if ((i == 0) || (i == m-1))
        d2zdx2 = 0.0;                   /* d²z/dx² */
      else
        d2zdx2 = (Z[i+1][j] + Z[i-1][j] - 2.0 * Z[i][j]) / SQ(cellsize);
      if ((j == 0) || (j == n-1))
        d2zdy2 = 0;                     /* d²z/dy² */
      else 
        d2zdy2 = (Z[i][j+1] + Z[i][j-1] - 2.0 * Z[i][j]) / SQ(cellsize);
      if ((i == 0) || (i == m-1) || (j == 0) || (j == n-1))
        d2zdxy = 0.0;                   /* d²z/dxdy */
      else
        d2zdxy = (Z[i+1][j+1] + Z[i-1][j-1] - Z[i+1][j-1] - Z[i-1][j+1])
                 / (2 * SQ(cellsize));
      kxx[i][j] = d2zdx2 / ( SQ(aux) * auz ); 
      kyy[i][j] = d2zdy2 / ( SQ(auy) * auz );
      kxy[i][j] = d2zdxy / ( aux * auy * auz );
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

/* Reads the initialization file(s) containing all the start values. */

void read_init_file(int m, int n)

{
  int    i, j, ec;
  double cs2 = SQ(cellsize), g_inv = 1.0 / g;


  /* Release area and release depth (compulsory file) */
  ec = read_raster(h_fn, h, m, n, xllcorner, yllcorner, cellsize, 1);
  if (ec == 1) {
    printf("   read_init_file:  No file for release depth. STOP!\n");
    exit(22);
  }

  /* Initial velocities in x and y-direction (assume 0 if file not present).
     Velocities are interpolated to the cell edges. */
  ec =  read_raster(u_fn, u, m, n, xllcorner, yllcorner, cellsize, 1);
  ec += read_raster(v_fn, v, m, n, xllcorner, yllcorner, cellsize, 1);
  if (ec)
    printf("   read_init_file:  Could not read initial velocity files.\n");

  for (j = 1; j <= n; j++) {
    u[m+1][j] = u[m][j];
    for (i = m; i > 1; i--)
      u[i][j] = 0.5 * (u[i][j] + u[i-1][j]);
  }
  for (i = 1; i <= m; i++) {
    v[i][n+1] = v[i][n];
    for (j = n; j > 1; j--)
      v[i][j] = 0.5 * (v[i][j] + v[i][j-1]);
  }

  /* Erodible snow depth and erodibility */
  if (eromod > 0) {
    ec = read_raster(b_fn, b, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec == 1) {
      printf("   read_init_file:  No file for erodible snow depth. STOP!\n");
      exit(23);
    }
    for (i = 0; i < m; i++)             /* No erodible snow in release area */
      for (j = 0; j < n; j++)
        if (h[i][j] > 0.0)
          b[i][j] = 0.0;
  }

  if (dep > 0) {
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        d[i][j] = 0.0;   /* Initially, deposition is zero but previous
                            avalanches could be read from file. */
  }

  if (eromod == 2) {                    /* IsJo erosion model */
    ec = read_raster(tauc_fn, tau_c, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec == 1) {
      printf("   read_init_file:  No file for bed shear strength. STOP!\n");
      exit(24);
    }
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        tau_c[i][j] /= rho;             /* Scale tau_c by flow density */

    if (grad == 2) {                    /* Local bed friction angle from file */
      ec = read_raster(mu_s_fn, mu_s, m, n, xllcorner, yllcorner, cellsize, 1);
      if (ec == 1) {
        printf("   read_init_file:  No file for bed friction coeff. STOP!\n");
        exit(24);
      }
    } else {                            /* Constant bed friction angle */
      for (i = 0; i <= m; i++)
        for (j = 0; j <= n; j++)
          mu_s[i][j] = mu_s0;
    }
  }

  /* Embed the release area in the snowcover if avalanche starts from rest: */
  if (!restart) {
    if (eromod == 0) {                  /* Subtract h0 from z0 */
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          z0[i][j] -= (h[i][j] * gz[i][j] * g_inv);
    }
    else {                              /* Add b0 to z0, subtract h0 */
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++)
          z0[i][j] += ((b[i][j] - h[i][j]) * gz[i][j] * g_inv);
    }
    update_surface(z0);                 /* Compute new slope/curvature */
  }

  /* Friction parameters */
  if (!strcmp(params, "variable")) {
    ec = read_raster(mu_fn, mu, m, n, xllcorner, yllcorner, cellsize, 1);
    ec += read_raster(k_fn, k, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file(s) for mu, k. STOP!\n");
      exit(25);
    }
    for (i = 0; i < m; i++) {
      mu[i][n] = mu[i][n-1];
      k[i][n]  = k[i][n-1];
    }
    for (j = 0; j <= n; j++) {
      mu[m][j] = mu[m-1][j];
      k[m][j]  = k[m-1][j];
    }
  }
  else {
    for (i = 0; i <= m; i++)
      for (j = 0; j <= n; j++) {
        mu[i][j] = mu_g;
        k[i][j] = k_g;
      }
  }
  
  /* Forest parameter tree density times diameter
     Note that the input file refers to horizontally projected area. */
  if (forest == 1) {
    ec = read_raster(nD_fn, nD, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file for nD. STOP!\n");
      exit(26);
    }
    for (i = 0; i < m; i++)
      nD[i][n] = nD[i][n-1];
    for (j = 0; j <= n; j++)
      nD[m][j] = nD[m-1][j];
    for(i = 0; i <= m; i++)
      for (j = 0; j <= n; j++)
        nD[i][j] *= (cs2 / dA[i][j]);
  }
      
  /* Impenetreable areas */
  /* Not implemented yet! */

  /* Initialize the conservative field variables: */
  mov_vol = 0.0;

  f_new[1][1][0]   = h[1][1] * dA[1][1];  /* Corner points of domain */
  f_new[1][n][0]   = h[1][n] * dA[1][n];
  f_new[m][1][0]   = h[m][1] * dA[m][1];
  f_new[m][n][0]   = h[m][n] * dA[m][n];
  f_new[1][1][1]   = f_new[1][1][0] * u[1][1];
  f_new[1][n][1]   = f_new[1][n][0] * u[1][n];
  f_new[m][1][1]   = 0.5 * (f_new[m-1][1][0] + f_new[m][1][0]) * u[m][1];
  f_new[m][n][1]   = 0.5 * (f_new[m-1][n][0] + f_new[m][n][0]) * u[m][n];
  f_new[m+1][1][1] = f_new[m][1][0] * u[m+1][1];
  f_new[m+1][n][1] = f_new[m][n][0] * u[m+1][n];
  f_new[1][1][2]   = f_new[1][1][0] * v[1][1];
  f_new[1][n][2]   = 0.5 * (f_new[1][n-1][0] + f_new[1][n][0]) * v[1][n];
  f_new[1][n+1][2] = f_new[1][n][0] * v[1][n+1];
  f_new[m][1][2]   = f_new[m][1][0] * v[m][1];
  f_new[m][n][2]   = 0.5 * (f_new[m][n-1][0] + f_new[m][n][0]) * v[m][n];
  f_new[m][n+1][2] = f_new[m][n][0] * v[m][n+1];

  for (j = 2; j < n; j++) {             /* West and east edges of domain */
    f_new[1][j][0]   = h[1][j] * dA[1][j];
    f_new[m][j][0]   = h[m][j] * dA[m][j];
    f_new[1][j][1]   = f_new[1][j][0] * u[1][j];
    f_new[m][j][1]   = 0.5 * (f_new[m-1][j][0] + f_new[m][j][0]) * u[m][j];
    f_new[m+1][j][1] = f_new[m][j][0] * u[m+1][j];
    f_new[1][j][2]   = 0.5 * (f_new[1][j-1][0] + f_new[1][j][0]) * v[1][j];
    f_new[m][j][2]   = 0.5 * (f_new[m][j-1][0] + f_new[m][j][0]) * v[m][j];
  }

  for (i = 2; i < m; i++) {
    f_new[i][0][2]   = f_new[i][0][0] * v[i][0];
    f_new[i][n][2]   = f_new[i][n-1][0] * v[i][n];
    f_new[i][0][1]   = 0.5 * (f_new[i-1][0][0] + f_new[i][0][0]) * u[i][1];
    f_new[i][n-1][1] = 0.5 * (f_new[i-1][n-1][0]+f_new[i][n-1][0])* u[i][n-1];

    for (j = 2; j < n; j++) {
      f_new[i][j][0] = h[i][j] * dA[i][j];
      f_new[i][j][1] = 0.5 * (f_new[i-1][j][0] + f_new[i][j][0]) * u[i][j];
      f_new[i][j][2] = 0.5 * (f_new[i][j-1][0] + f_new[i][j][0]) * v[i][j];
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
 
  printf("   read_init_file:  Finished.\n");
}

/***************************/
/* End of read_init_file() */
/***************************/


/********************/
/*                  */
/* read_raster(...) */
/*                  */
/********************/

int read_raster(char *raster_fn, double** X, int m, int n,
                double xll, double yll, double cs, int pass) 
{
  FILE   *ifp;
  char   a[10], b[10];
  int    mr, nr, i, j, lest;
  double xll_read, yll_read, cs_read, nan;

  /* Open raster file for reading. */
  if ((ifp = fopen(raster_fn, "r")) == NULL) {
    printf("   read_raster:  Could not open file %s.\n", raster_fn);
    return 1;
  }

  /* Read file header and check values for consistency. */
  if (fscanf(ifp, "ncols %d nrows %d %s %lf %s %lf \
             cellsize %lf NODATA_value %lf\n",
             &mr, &nr, a, &xll_read, b, &yll_read, &cs_read, &nan) != 8) {
    printf("   Error reading header of file %s. STOP!\n\n", raster_fn);
    exit(22);
      }
  if (pass > 0 && (mr != m || nr != n || cs_read != cellsize)) {
    printf("   read_raster:  Contradiction in header data of %s. STOP!\n",
           raster_fn);
    printf("      m = %d, mr = %d;  n = %d, nr = %d;  cs = %.3f, csr = %.3f\n",
           m, mr, n, nr, cellsize, cs_read);
    exit(23);
  }

  /* Read data one by one, taking into account the boundary cell layer: */
  for (j = n; j > 0; j--) {
    for (i = 1; i <= m; i++) {
      lest = fscanf(ifp, "%lf", X[i]+j);
      if (lest == 0) {
        printf("   Error reading data from file %s at (%d,%d). STOP!\n\n",
               raster_fn, i, j);
        exit(24);
      }
    }
  }
  fclose(ifp);
  return 0;
}

/***************************/
/* End of read_raster(...) */
/***************************/


/*******************/
/*                 */
/*  writeout(...)  */
/*                 */
/*******************/

/* For each variable and each timestep, a separate file with a 6-line header
   in Binary Terrain 1.3 or ESRI ASCII grid format is written (pass = 1).
   At the end of the simulation (pass = 2), corresponding files of maximum
   values are written as well. */

void writeout(double tid, double **h, double **b, double **d,
              double **u, double **v, int pass, char fmt)
    strncpy(header, "binterr1.3", 10);
    memcpy(header+10, &m, 4);           /* bth.xdim */
    memcpy(header+14, &n, 4);           /* bth.ydim */
    shorty = (short) 4;
    memcpy(header+18, &shorty, 2);      /* bth.datasize */
    shorty = (short) 1;
    memcpy(header+20, &shorty, 2);      /* bth.fp_flag  */
    memcpy(header+22, &shorty, 2);      /* bth.horiz_unit */
    shorty = (short) utm_code;
    memcpy(header+24, &shorty, 2);      /* bth.utm */ 
    shorty = (short) epsg;
    memcpy(header+26, &shorty, 2);      /* bth.epsg */
    doubl = xllcorner;
    memcpy(header+28, &doubl, 8);       /* bth.W_ext */
    doubl = xllcorner + m*cellsize;
    memcpy(header+36, &doubl, 8);       /* bth.E_ext */
    doubl = yllcorner;
    memcpy(header+44, &doubl, 8);       /* bth.S_ext */
    doubl = yllcorner + n*cellsize;
    memcpy(header+52, &doubl, 8);       /* bth.N_ext */
    shorty = (short) 0;
    memcpy(header+60, &shorty, 2);      /* bth.prj_flag */
    floaty = (float) 1.0;
    memcpy(header+62, &floaty, 4);      /* bth.scale */
    strncpy(header+66, "MoT-Voellmy "VERSION, 24);
    strncpy(header+150, " s", 2);       /* Time units */

{
  int    i, j, l, pts;
  float  tempus, doubl;
  char   step[9], hfn[267], ufn[267], vfn[267], sfn[267], bfn[267], dfn[267];
  char   fmod[3];               /* Mode of file access: 'w' or 'wb' */
  char   line[32];              /* Temporary variable for ASCII format */
  time_t now;                   /* Date and time of run */
 
  tempus = (float) tid;
  printf("   writeout:  Output %04d at time %3.2f. \n", n_dump, tempus);

  /* Create file names and open output files: */
  if (fmt == 'a') {
    sprintf(step, "%04d.asc", n_dump);
    strncpy(fmod, "w", 2);
  }
  else if (fmt == 'b') {
    sprintf(step, "%04d.bt", n_dump);
    strncpy(fmod, "wb", 3);
  } 
  strcpy(hfn, out_fn);
  strcpy(sfn, out_fn);
  strcat(hfn, "_h_");
  strcat(sfn, "_s_");
  strcat(hfn, step);
  strcat(sfn, step);
  if ((hfp = fopen(hfn,fmod)) == NULL || (sfp = fopen(sfn,fmod)) == NULL) {
    printf("   Failed to open output file %s. STOP!\n\n", hfn);
    exit(64);
  }

  /* Write the file headers: */
  if (fmt == 'a') {                     /* ESRI ASCII Grid */
    sprintf(header, "ncols        %d\nnrows        %d\nxllcorner    %.1f\n",
            i_max-i_min, j_max-j_min, xllcorner + i_min*cellsize);
    sprintf(line, "yllcorner    %.1f\ncellsize     %.2f\nNODATA_value -9999\n",
            yllcorner + j_min*cellsize, nodeline);
    strcat(header, line);
    fprintf(hfp, "%s", header);
    fprintf(sfp, "%s", header);

    /* Write data to the files and then close them: */
    for (j = j_max-1; j >= j_min; j--) {
      for (i = i_min; i < i_max-1; i++) {
        fprintf(hfp, "%.3f ", h[i][j]);
        fprintf(sfp, "%.3f ",
                0.5 * sqrt(SQ(u[i][j]+u[i+1][j])+SQ(v[i][j]+v[i][j+1])));
      }
      fprintf(hfp, "%.3f\n", h[m][j]);
      fprintf(sfp, "%.3f\n",
              0.5 * sqrt(SQ(u[m][j]+u[m+1][j])+SQ(v[m][j]+v[m][j+1])));
    }
  }
  else {                                /* Binary Terrain */
    /* Simulation time and current real time  */
    i = i_max - i_min;
    j = j_max - j_min;
    pts = (i+1)*(j+1);
    memcpy(header+10, &i, 4);               /* bth.xdim */
    memcpy(header+14, &j, 4);               /* bth.ydim */
    doubl = xllcorner + i_min*cellsize;
    memcpy(header+28, &doubl, 8);           /* bth.W_ext */
    doubl = xllcorner + i_max*cellsize;
    memcpy(header+36, &doubl, 8);           /* bth.E_ext */
    doubl = yllcorner + j_min*cellsize;
    memcpy(header+44, &doubl, 8);           /* bth.S_ext */
    doubl = yllcorner + j_max*cellsize;
    memcpy(header+52, &doubl, 8);           /* bth.N_ext */
    memcpy(header+146, &tempus, sizeof(float));
    now = time(NULL);
    strftime(header+90, 24, "%Y-%m-%d %H:%M:%S", localtime(&now));
    strncpy(header+114, "h -- Flow depth (m)    ", 32);
    strncpy(header+152, strrchr(hfn, '/')+1, 104);
    fwrite(header, 1, 256, hfp); 
    strncpy(header+152, strrchr(sfn, '/')+1, 104);
    strncpy(header+114, "s -- Speed (m/s)       ", 32);
    fwrite(header, 1, 256, sfp);
    for (i = i_min, l = 0; i <= i_max; i++)
      for (j = j_min; j <= j_max; j++, l++) {
        *(data1+l) = (float) h[i][j];
        *(data2+l) = (float)
                     (0.5 * sqrt(SQ(u[i][j]+u[i+1][j])+SQ(v[i][j]+v[i][j+1])));
      }
    fwrite(data1, sizeof(float), pts, hfp);
    fwrite(data2, sizeof(float), pts, sfp);
  }

  fclose(hfp);
  fclose(sfp);

  /* Write snow-cover file only if an erosion model was specified: */
  if (eromod > 0) {
    strcpy(bfn, out_fn);
    strcat(bfn, "_b_");
    strcat(bfn, step);
    if ((bfp = fopen(bfn, fmod)) == NULL) {
      printf("   Failed to open output file at step %s. STOP!\n\n", step);
      exit(64);
    }

    if (fmt == 'a') {                     /* ESRI ASCII Grid */
      fprintf(bfp, "%s", header);
      for (j = j_max-1; j >= j_min; j--) {
        for (i = i_min; i < i_max-1; i++)
          fprintf(bfp, "%.3f ", b[i][j]);
        fprintf(bfp, "%.3f\n", b[i_max-1][j]);
      }
    }
    else {
      strncpy(header+114, "b -- Erodible snow depth (m) ", 32);
      strncpy(header+152, strrchr(bfn, '/')+1, 104);
      fwrite(header, 1, 256, bfp); 
      for (i = i_min, l = 0; i <= i_max; i++)
        for (j = j_min; j <= j_max; j++, l++)
          *(data1+l) = (float) b[i][j];
      fwrite(data1, sizeof(float), pts, bfp);
    }

    fclose(bfp);
  }

  /* Write deposition file only if deposition is activated */
  if (dep > 0) {
    strcpy(dfn, out_fn);
    strcat(dfn, "_d_");
    strcat(dfn, step);
    if ((dfp = fopen(dfn, fmod)) == NULL) {
      printf("   Failed to open output file at step %s. STOP!\n\n", step);
      exit(64);
    }

    if (fmt == 'a') {
      fprintf(dfp, "%s", header);
      for (j = j_max; j > j_min; j--) {
        for (i = i_min; i < i_max; i++)
          fprintf(dfp, "%.3f ", d[i][j]);
        fprintf(dfp, "%.3f\n", d[i_max][j]);
      }
    }
    else {
      strncpy(header+114, "d -- Deposited snow depth (m)", 32);
      strncpy(header+152, strrchr(dfn, '/')+1, 104);
      fwrite(header, 1, 256, dfp); 
      for (i = i_min, l = 0; i <= i_max; i++)
        for (j = j_min; j <= j_max; j++, l++)
          *(data1+l) = (float) d[i][j];
      fwrite(data1, sizeof(float), pts, dfp);
    }

    fclose(dfp);
  }

  /* Write files for u, v only if requested: */
  if (!strncmp(write_vectors, "yes", 4)) {
    strcpy(ufn, out_fn);
    strcpy(vfn, out_fn);
    strcat(ufn, "_u_");
    strcat(vfn, "_v_");
    strcat(ufn, step);
    strcat(vfn, step);
    if ((ufp = fopen(ufn,fmod)) == NULL || (vfp = fopen(vfn,fmod)) == NULL) {
      printf("   Failed to open output file %s. STOP!\n\n", ufn);
      exit(64);
    }

    if (fmt == 'a') {
      fprintf(ufp, "%s", header);
      fprintf(vfp, "%s", header);
      for (j = j_max; j > j_min; j--) {
        for (i = i_min; i <= i_max; i++)
          fprintf(ufp, "%.3f ", u[i][j]);
        fprintf(ufp, "%.3f\n", u[i_max+1][j]);
      }
      for (j = j_max+1; j > j_min; j--) {
        for (i = i_min; i < i_max; i++)
          fprintf(vfp, "%.3f ", v[i][j]);
        fprintf(vfp, "%.3f\n", v[i_max][j]);
      }
    }
    else {
      strncpy(header+114, "u -- x-velocity (m/s)  ", 32);
      strncpy(header+152, strrchr(ufn, '/')+1, 104);
      fwrite(header, 1, 256, ufp); 
      strncpy(header+114, "v -- y-velocity (m/s)  ", 32);
      strncpy(header+152, strrchr(vfn, '/')+1, 104);
      fwrite(header, 1, 256, vfp); 
      for (i = i_min, l = 0; i <= i_max+1; i++)
        for (j = j_min; j <= j_max; j++, l++)
          *(data1+l) = (float) u[i][j];
      fwrite(data1, sizeof(float), (m+1)*n, ufp);
      for (i = i_min, l = 0; i <= i_max; i++)
        for (j = j_min; j <= j_max+1; j++, l++)
          *(data2+l) = (float) v[i][j];
      fwrite(data2, sizeof(float), m*(n+1), vfp);
    }

    fclose(ufp);
    fclose(vfp);
  }

  if (pass == 2) {                    /* Write files with maximum values */

    /* Create file names and open output files: */
    strcpy(hfn, out_fn);
    strcpy(sfn, out_fn);
    if (fmt == 'a') {
      strncpy(fmod, "w", 2);
      strcat(hfn, "_h_max.asc");
      strcat(sfn, "_s_max.asc");
    }
    else {
      strncpy(fmod, "wb", 3);
      strcat(hfn, "_h_max.bt");
      strcat(sfn, "_s_max.bt");
      /* Set simulation time to INFINITY: */
      tempus = INFINITY;
      memcpy(header+146, &tempus, sizeof(float));

    }
    if ((hfp = fopen(hfn, fmod)) == NULL || (sfp = fopen(sfn,fmod)) == NULL) {
      printf("   Failed to open output file. STOP!\n\n");
      exit(64);
    }

    if (fmt == 'a') {
      fprintf(hfp, "%s", header);
      fprintf(sfp, "%s", header);
      for (j = n; j > 0; j--) {
        for (i = 1; i < m; i++) {
          fprintf(hfp, "%.3f ", h_max[i][j]);
          fprintf(sfp, "%.3f ", s_max[i][j]);
        }
        fprintf(hfp, "%.3f\n", h_max[m][j]);
        fprintf(sfp, "%.3f\n", s_max[m][j]);
      }
    }
    else {
      strncpy(header+114, "h_max -- Max. flow depth (m)", 32);
      strncpy(header+152, strrchr(hfn, '/')+1, 104);
      fwrite(header, 1, 256, hfp); 
      strncpy(header+114, "s_max -- Max. speed (m/s)  ", 32);
      strncpy(header+152, strrchr(sfn, '/')+1, 104);
      fwrite(header, 1, 256, sfp); 
      for (i = 1, l = 0; i <= m; i++)
        for (j = 1; j <= n; j++, l++) {
          *(data1+l) = (float) h_max[i][j];
          *(data2+l) = (float) s_max[i][j];
        }
      fwrite(data1, sizeof(float), m*n, hfp);
      fwrite(data2, sizeof(float), m*n, sfp);
    }

    fclose(hfp);
    fclose(sfp);

    /* Write min. snow cover depth only if erosion was specified: */
    if (eromod > 0) {
      strcpy(bfn, out_fn);
      if (fmt == 'a')
        strcat(bfn, "_b_min.asc");
      else
        strcat(bfn, "_b_min.bt");
      if ((bfp = fopen(bfn, fmod)) == NULL) {
        printf("   Failed to open output file for min. values. STOP!\n\n");
        exit(64);
      }

      if (fmt == 'a') {
        fprintf(bfp, "%s", header);
        for (j = n-1; j >= 0; j--) {
          for (i = 0; i < m-1; i++)
            fprintf(bfp, "%.3f ", b_min[i][j]);
          fprintf(bfp, "%.3f\n", b_min[m-1][j]);
        }
      }
      else {
        strncpy(header+114, "b -- Min. snowpack depth (m)  ", 32);
        strncpy(header+152, strrchr(bfn, '/')+1, 104);
        fwrite(header, 1, 256, bfp); 
        for (i = 0, l = 0; i < m; i++)
          for (j = 0; j < n; j++, l++)
            *(data1+l) = (float) b_min[i][j];
        fwrite(data1, sizeof(float), m*n, bfp);
      }

      fclose(bfp);
    }

    /* Write deposition only if it is activated */
    if (dep > 0) {
      strcpy(dfn, out_fn);
      if (fmt == 'a')
        strcat(dfn, "_d_max.asc");
      else
        strcat(bfn, "_d_max.bt");
      if ((dfp = fopen(dfn, fmod)) == NULL) {
        printf("   Failed to open output file at step %s. STOP!\n\n", step);
        exit(64);
      }

      if (fmt == 'a') {
        fprintf(dfp, "%s", header);
        for (j = n; j > 0; j--) {
          for (i = 1; i < m; i++)
            fprintf(dfp, "%.3f ", d_max[i][j]);
          fprintf(dfp, "%.3f\n", d_max[m][j]);
        }
      }  
      else {
        strncpy(header+114, "d_max -- Max. deposited depth (m)   ", 32);
        strncpy(header+152, strrchr(dfn, '/')+1, 104);
        fwrite(header, 1, 256, bfp); 
        for (i = 1, l = 0; i <= m; i++)
          for (j = 1; j <= n; j++, l++)
            *(data1+l) = (float) d_max[i][j];
        fwrite(data1, sizeof(float), m*n, dfp);
      }

      fclose(dfp);
    }

    /* Write files for u, v only if requested: */
    if (!strncmp(write_vectors, "yes", 4)) {
      strcpy(ufn, out_fn);
      strcpy(vfn, out_fn);
      if (fmt == 'a') {
        strcat(ufn, "_u_max.asc");
        strcat(vfn, "_v_max.asc");
      }
      else {
        strcat(ufn, "_u_max.bt");
        strcat(vfn, "_v_max.bt");
      }
      if ((ufp = fopen(ufn,"w")) == NULL || (vfp = fopen(vfn,"w")) == NULL) {
        printf("   Failed to open output file %s. STOP!\n\n", ufn);
        exit(64);
      }

      if (fmt == 'a') {      
        fprintf(ufp, "%s", header);
        fprintf(vfp, "%s", header);
        for (j = n; j > 0; j--) {
          for (i = 1; i <= m; i++)
            fprintf(ufp, "%.3f ", u_max[i][j]);
          fprintf(ufp, "%.3f\n", u_max[m+1][j]);
        }
        for (j = n+1; j > 0; j--) {
          for (i = 1; i < m; i++)
            fprintf(vfp, "%.3f ", v_max[i][j]);
          fprintf(vfp, "%.3f\n", v_max[m][j]);
        }
      }
      else {
        strncpy(header+114, "u_max -- Max. x-velocity (m/s) ", 32);
        strncpy(header+152, strrchr(ufn, '/')+1, 104);
        fwrite(header, 1, 256, ufp); 
        strncpy(header+114, "v_max -- Max. y-velocity (m/s) ", 32);
        strncpy(header+152, strrchr(vfn, '/')+1, 104);
        fwrite(header, 1, 256, vfp); 
        for (i = 1, l = 0; i <= m+1; i++)
          for (j = 1; j <= n; j++, l++)
            *(data1+l) = (float) u_max[i][j];
        for (i = 1, l = 0; i <= m; i++)
          for (j = 1; j <= n+1; j++, l++)
            *(data2+l) = (float) v_max[i][j];
        fwrite(data1, sizeof(float), (m+1)*n, ufp);
        fwrite(data2, sizeof(float), m*(n+1), vfp);
      }

      fclose(ufp);
      fclose(vfp);
    }
  }
}

/*********************/
/* End of writeout() */
/*********************/


/********************/
/*                  */
/*  allocate2(...)  */
/*                  */
/********************/

/*  Allocation of a two-dimensional double array using pointers to pointers. */

double **allocate2(int m, int n)


{
  int i;
  double **p;

  /* Allocate array of pointers to 1D subarrays first */
  p = (double**) malloc(m * sizeof(double*));

  /* Now allocate space for each of the 1D subarrays  */
  for (i = 0; i < m; i++)
    p[i] = (double*) malloc(n * sizeof(double));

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
   to pointers. */

double*** allocate3(int m, int n, int k)

{
  int i, j;
  double ***p;

  /* Allocate array of pointers to 2D subarrays first */
  p = (double***) malloc(m * sizeof(double**));

  /* Now allocate space for each of the 1D subarrays  */
  for (i = 0; i < m; i++) {
    p[i] = (double**) malloc(n * sizeof(double*));

    /* Finally allocate the space for  the m x n 1D subarrays themselves: */
    for (j = 0; j < n; j++)
      p[i][j] = (double*) malloc(k * sizeof(double));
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
   
void deallocate2(double **p, int m)

{
  int i;
  
  for (i = 0; i < m; i++)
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
   
void deallocate3(double ***p, int m, int n)

{
  int i, j;
  
  for (i = m-1; i >= 0; i--) {
    for (j = n-1; j >= 0; j--)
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

/* Allocates all the two- and three-dimensional arrays used in the program. */

void allocate(void)

{
  int p, q;
    
  p = m+2;
  q = n+2;

  f_old   = allocate3(p, q, 3);
  f_new   = allocate3(p, q, 3);
  src     = allocate3(p, q, 3);

  dx      = allocate2(p, q);
  dy      = allocate2(p, q);
  dA      = allocate2(p, q);
  gx      = allocate2(p, q);
  gy      = allocate2(p, q);
  gz      = allocate2(p, q);
  gz0     = allocate2(p, q);
  G_xy    = allocate2(p, q);
  kxx     = allocate2(p, q);
  kyy     = allocate2(p, q);
  kxy     = allocate2(p, q);
  h       = allocate2(p, q);
  u       = allocate2(p, q);
  v       = allocate2(p, q);
  h_max   = allocate2(p, q);
  s_max   = allocate2(p, q);
  u_max   = allocate2(p, q);
  v_max   = allocate2(p, q);
  p_max   = allocate2(p, q);
  mu      = allocate2(p, q);
  k       = allocate2(p, q);
  z0      = allocate2(p, q);

  if (output_format_flag == 'b') {
    data1   = (float*) malloc((m+1)*n * sizeof(float));
    data2   = (float*) malloc(m*(n+1) * sizeof(float));
  }

  if (eromod > 0) {                     	/* RAMMS, IsJo */
    b      = allocate2(p, q);
    b_min  = allocate2(p, q);
    if (eromod > 1) {                       /* IsJo */
      tau_c  = allocate2(p, q);
      mu_s   = allocate2(p, q);
    }
  }

  if (dep > 0) {
    d      = allocate2(p, q);
    d_max  = allocate2(p, q);
  }

  if (dyn_surf > 0)
    z      = allocate2(p, q);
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
  int p, q;

  p = m + 2;
  q = n + 2;

  if (dyn_surf > 0)
    deallocate2(z, p);

  if (dep > 0) {
    deallocate2(d, p);
    deallocate2(d_max, p);
  }

  
  if (eromod > 0) {
    if (eromod > 1) {                       /* IsJo */
      deallocate2(mu_s, p);
      deallocate2(tau_c, p);
    }
    deallocate2(b_min, p);
    deallocate2(b, p);
  }

  deallocate3(src, p, q);
  deallocate3(f_new, p, q);
  deallocate3(f_old, p, q);

  deallocate2(z0, m);
  deallocate2(nD, m);
  deallocate2(mu, p);
  deallocate2(k, p);
  deallocate2(dx, p);
  deallocate2(dy, p);
  deallocate2(dA, p);
  deallocate2(gx, p);
  deallocate2(gy, p);
  deallocate2(gz, p);
  deallocate2(gz0, p);
  deallocate2(G_xy, p);
  deallocate2(kxx, p);
  deallocate2(kyy, p);
  deallocate2(kxy, p);
  deallocate2(h, p);
  deallocate2(u, p);
  deallocate2(v, p);
  deallocate2(h_max, p);
  deallocate2(s_max, p);
  deallocate2(p_max, p);

  if (output_format_flag == 'b') {
    free(data1);
    free(data2);
  }
}

/*************************/
/*  End of deallocate()  */
/*************************/
