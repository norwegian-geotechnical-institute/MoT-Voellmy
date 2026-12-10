/****************************************************************************/
/*                                                                          */
/*  File:   MoT-JFP.2013-11-22.c                 Dieter Issler, 2013-11-22  */
/*                                                                          */
/*  Simulation of the motion of a gravity mass flow on a surface composed   */
/*  of regular quadrangles that project onto rectangles in the horizontal   */
/*  plane. In this version, a simplified variant of Fey's cell-centered     */
/*  Method of Transport is implemented, where the decomposition according   */
/*  to the eigenvectors of the Jaccobians of the fluxes is omitted and only */
/*  the convective mode is considered. The scheme is first-order in time.   */
/*                                                                          */
/*  The code solves the shallow-water equations with friction, using the    */
/*  conservative formulation. The pressure distribution is hydrostatic and  */
/*  the earth pressure coefficients are 1. The Jop--Forterre--Pouliquen     */
/*  rheology is implemented in this version. Entrainment can be included by */
/*  modifying the source term for the flow height and removing the eroded   */
/*  mass from the bed.                                                      */
/*                                                                          */
/*  The program is started with the name of the command file as argument.   */
/*  In the latter, the names of the grid, initialization and output files   */
/*  are specified along with all simulation paramaters. All files except    */
/*  the command file are ESRI ASCII-grid raster filesd. The time steps are  */
/*  determined adaptively within given bounds. If negative flow heights     */
/*  occur, the CFL number is reduced and the time step repeated. The compu- */
/*  tation is limited to the area where the flow exceeds a (low) threshold  */
/*  and is stopped when the total flow momentum drops below a user-specified*/
/*  threshold value.                                                        */
/*                                                                          */
/*  Version 2013-11-22 is based on MoT-Voellmy version 2013-09-17.implements from version 2012-09-15 only the option   */
/*  of variable friction parameters, but without any actual possibility of  */
/*  reading them in from the initialization file. Version 2012-09-02 has    */
/*  the code for reading and writing raster files, and 2012-09-03 allows    */
/*  for explicitly specifying the friction parameter files. Version         */
/*  2012-09-05 introduces a minimum velocity to the determination of the    */
/*  active flow domain.                                                     */
/*                                                                          */
/*  Version 2013-04-05 introduces an erosion module based on the models     */
/*  implemented in RAMMS or proposed by Issler and Jóhannesson (IsJo) or    */
/*  Issler and Pastor (IsPa). The user needs to supply one (two) files in   */
/*  ESRI ASCII grid format that specify the depth of the erodible snow      */
/*  cover and (for IsJo and IsPa only) its shear strength in Pa. The option */
/*  "RAMMS" requires a global parameter k_erod taking values between 0 (no  */
/*  erosion) and 1 (erosion speed = avalanche speed, i.e., all the erodible */
/*  snow is entrained at the front). The input file spec 2013-04-05 differs */
/*  from 2012-09-05 only wrt k_erod. This version also fixes a bug in the   */
/*  treatment of the drag term.                                             */
/*                                                                          */
/*  Version 2013-05-06 makes writing u and v optional and drops support for */
/*  input/output modes other than ascii (also implies revised command file  */
/*  format). The new feature in v. 2013-06-07 is testing for the locale of  */
/*  the input files, assuming that the command file and the data files use  */
/*  the same locale. In v. 2013-09-17, the erodible snow depth is set to 0  */
/*  irrespective of the value from the input file. This makes it easier to  */
/*  handle multiple release areas within the same computational domain in   */
/*  the user interface in ArcGIS.                                           */
/*                                                                          */
/****************************************************************************/



/* Compiler flags */
/* #define TCC */
#define GCC
/* #define WINDOWS */
#define LINUX

/* Code version */
#define VERSION         "2013-11-22"
#define INPUT_VERSION   "2013-11-22"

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
#define PI1MAX      3.0             /* Max. values of dimensionless flow */
#define PI2MAX      3.0             /* variables */
#define PI3MAX      3.0

/* The following variables are declared before main(...) to make them
   accessible to other subroutines within the same file, in particular the
   ones responsible for reading the input file and for memory allocation. */
   
/* File names and handles */

char topo_name[256];                /* Name of avalanche path */
char run_name[256];                 /* Name of this specific simulation */
char grid_fn[256];                  /* Name of grid file */
char init_fn[256];                  /* Name of initialization data file */
char h_fn[256];                     /* Name of release depth raster file*/
char u_fn[256], v_fn[256];          /* Name of initial velocity raster files */
char b_fn[256];                     /* Name of bed depth raster file */
char tauc_fn[256];                  /* Name of bed shear strength raster file */
char mu_fn[256], k_fn[256];         /* Names of friction coefficient files */
char erod_tab_fn[256];              /* Name of file with IsPa erosion table */
char out_fn[256];                   /* Name of output file */
char max_fn[256];                   /* Name of file with maximum values */
char comment[880-5*sizeof(int)];    /* Can be used for comments */
char field_names[5][16];            /* Array with names of output fields */
FILE *cfp, *gfp, *ifp, *ofp, *mfp;  /* Pointers to files with commands,   */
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
char   write_vectors[4];            /* Switch for writing u, v components */
char   header[256];                 /* Header of ASCII raster files */

/* Grid-related variables */

int    m, n;                        /* Number of grid nodes */
int    i_min, i_max, j_min, j_max;  /* Boundaries of active grid domain */
double xllcorner, yllcorner;        /* Lower left corner of grid */
double cellsize;                    /* Projected size of square cell */
double **dx, **dy, **dA;            /* Cell lengths and areas */

/* Physical constants and material properties */

double g = 9.81;                    /* Gravitational acceleration (m/s^2) */
double **gx, **gy, **gz;            /* Components of grav. accel. */
double rho = 250.0;                 /* Flow density (kg/m^3) */
double rho_b = 150.0;               /* Bed (snow cover) density */
double rrb = 1.0;                   /* Ratio rho / rho_b */
double mu_g;                        /* Tangent of friction angle in flow */
double k_g;                         /* Dimensionless turb. friction coeff. */
double k_erod;                      /* Erosion coefficient à la RAMMS */
char   rheology[16];                /* Type of friction law / rheology */
char   params[9];                   /* Friction parameters can be
                                       "constant" or "variable" */
char   erosion[20];                 /* Type of entrainment law: "none",
                                       "RAMMS", "IsJo" or "IsPa". */
int    eromod;                      /* Numerical code for erosion model */
int    nU = 50, nY = 50, nF = 50;   /* Dimensions of look-up tables for
				       erosion rate and Boussinesq coeff. */

/* Field variables, declared as pointers for dynamic memory allocation. */

double **h, **u, **v;               /* Flow height, velocity components */
double ***f_old, ***f_new;          /* Old and new conserved fields */
double ***src;                      /* Area-integrated source terms */
double **b, **tau_c;                /* Bed depth and bed shear strength */
double **mu, **k;                   /* Spatially variable friction params. */
double **h_max, **vel_max, **p_max; /* Fields of maximum values */
double **u_max, **v_max;            /* Velocity components at max. speed */
double **f3_min;                    /* Minimum bed depth (due to erosion) */
double ***k_IsPa;                   /* Look-up table for erosion rate */
double ***f_Bou;                    /* Look-up table for Boussinesq coeff. */
float  *data;                       /* Array holding data to be written */

/* Subroutines */

double **allocate2(int, int);
double ***allocate3(int, int, int);
void   deallocate2(double **, int);
void   deallocate3(double ***, int, int);
void   allocate(void);
void   deallocate(void);
void   read_command_file(char *);
void   read_grid_file(char *);
void   read_init_file(int, int);
int    read_raster(char *, double **, int, int, double, double, double, int);
void   writeout(double, double **, double **, double **, double **, int);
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
  double aup, aux, auy;                 /* Auxiliary quantities */
  double dAx, dAy, dAd;                 /* Area fluxes to neighboring cells */
  double qhx, qhy, qhd;                 /* Mass flows btw. cells */
  double qxx, qxy, qxd, qyx, qyy, qyd;  /* Momentum fluxes to neighbor cells */
  double mom_tot;                       /* Approx. total avalanche momentum */


  printf("\n");
  printf("*****************************************************************\n");
  printf("*                                                               *\n");
  printf("*  MoT-JFP v. 2013-11-22                    Dieter Issler, NGI  *\n");
  printf("*                                                               *\n");
  printf("*  Quasi-3D simulation of snow avalanches over complex terrain, *\n");
  printf("*  based on the Jop--Forterre--Pouliquen granular rheology and  *\n");
  printf("   the cell-centered formulation of the Method of Transport     *\n");
  printf("   (with wave effects currently neglected). Various erosion     *\n");
  printf("   models are implemented.                                      *\n");
  printf("*                                                               *\n");
  printf("*****************************************************************\n");
  printf("\n\n");

  if (argc != 2) {
    printf("   Usage:  MoT-JFP <input filename>\n\n");
    exit(1);
  }

  /* Set up the calculation. */

  read_command_file(argv[1]);
  read_grid_file(grid_fn);
  read_init_file(m, n);

  writeout(t, h, b, u, v, 0);
  

  t = 0.0;
  t_dump = 0.0;
  n_dump = 0;
  i_min = j_min = 0;
  i_max = m - 1;                /* m x n nodes, (m-1) x (n-1) cells! */
  j_max = n - 1;
  strncpy(reason, "time limit was reached", 23);


  /* Time loop: */

  while (t < t_max) {

    printf("   main:  Step %5d,  t = %8.4f s,  %.0f m^3,  [%d,%d]x[%d,%d]\n",
	   n_step, t, mov_vol, i_min, i_max, j_min, j_max);

    if (t >= t_dump) {
      writeout(t, h, b, u, v, 1);
      t_dump += dt_dump;
      n_dump++;
    }
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        memcpy(f_old[i][j], f_new[i][j], 4*sizeof(double));
    /* NB. f_old is needed in case the timestep needs to be repeated. */

    if ((dt = find_dt(h, u, v, gz, cfl)) < dt_min) {
      strncpy(reason, "timestep fell below lower bound", 32);
      printf("   main:  dt set to %.5f s.\n", dt);
      break;
    }
    src = source_terms(f_old, h, u, v);

    for (i = i_min; i < i_max; i++) {
      if (repeat_flag == 1) {
        printf("   t = %.3f s,  dt = %6.4f s:  CFL reduced, step repeated.\n",
               t, dt);
        for (p = i_min; p < i_max; p++)
          for (q = j_min; q < j_max; q++)
            memcpy(f_new[p][q], f_old[p][q], 4*sizeof(double));
        repeat_flag = 0;                /* Start i-loop again with reduced   */
        i = i_min - 1;                  /* timestep and f_new reset to f_old */
        dt *= 0.8;                      /* by jumping out of here.           */
        if (dt < dt_min) {
          strncpy(reason, "timestep fell below lower bound", 32);
          break;
        }
        continue;
      }

      for (j = j_min; j < j_max; j++) {

        /* Quantities used in all field components: */
        di = (u[i][j] >= 0.0 ? 1 : -1);
        dj = (v[i][j] >= 0.0 ? 1 : -1);
        aux = abs(u[i][j]) * dt;
        auy = abs(v[i][j]) * dt;
        dAx = aux * (dy[i][j] - 0.5*auy);
        dAy = auy * (dx[i][j] - 0.5*aux);
        dAd = aux * auy;

	/* Bed height limits erosion rate: */
        if (eromod > 0) {
          src[i][j][0] = MIN(src[i][j][0], f_new[i][j][3]/(rrb*dt));
          f_new[i][j][3] -= src[i][j][0] * rrb * dt;
        }
		
        /* Flow height: */
        qhx = h[i][j] * dAx;
        qhy = h[i][j] * dAy;
        qhd = h[i][j] * dAd;
        f_new[i][j][0] -= (qhx + qhy + qhd - src[i][j][0]*dt);
        if (i+di >= 0 && i+di < m)
          f_new[i+di][j][0] += qhx;
        if (j+dj >= 0 && j+dj < n)
          f_new[i][j+dj][0] += qhy;
        if (i+di >= 0 && i+di < m && j+dj >= 0 && j+dj < n)
          f_new[i+di][j+dj][0] += qhd;

        /* Test for negative flow heights: */
        if (f_new[i][j][0] < 0.0) {
          repeat_flag = 1;
          break;
        }

        /* Pressure force exerted by cell (i,j): */
        aup = 0.5 * gz[i][j] * SQ(h[i][j]) * dt;

        /* Momentum in x-direction: */
        qxx = h[i][j] * u[i][j] * dAx;
        qxy = h[i][j] * u[i][j] * dAy;
        qxd = h[i][j] * u[i][j] * dAd;
        f_new[i][j][1] -= (qxx + qxy + qxd - src[i][j][1]*dt
			   + (dy[i+1][j] - dy[i][j]) * aup);
        if (i+di >= 0 && i+di < m)
          f_new[i+di][j][1] += qxx;
        if (j+dj >= 0 && j+dj < n)
          f_new[i][j+dj][1] += qxy;
        if (i+di >= 0 && i+di < m && j+dj >= 0 && j+dj < n)
          f_new[i+di][j+dj][1] += qxd;
        if (i < m-1)                            /* Pressure on cell to E */
          f_new[i+1][j][1] += dy[i+1][j] * aup;
        if (i > 0)                              /* Pressure on cell to W */
          f_new[i-1][j][1] -= dy[i][j] * aup;

        /* Momentum in y-direction: */
        qyx = h[i][j] * v[i][j] * dAx;
        qyy = h[i][j] * v[i][j] * dAy;
        qyd = h[i][j] * v[i][j] * dAd;
        f_new[i][j][2] -= (qyx + qyy + qyd - src[i][j][2]*dt
                           + (dx[i][j+1] - dx[i][j]) * aup);
        if (i+di >= 0 && i+di < m)
          f_new[i+di][j][2] += qyx;
        if (j+dj >= 0 && j+dj < n)
          f_new[i][j+dj][2] += qyy;
        if (i+di >= 0 && i+di < m && j+dj >= 0 && j+dj < n)
          f_new[i+di][j+dj][2] += qyd;
        if (j < n-1)                            /* Pressure on cell to N */
          f_new[i][j+1][2] += dx[i][j+1] * aup;
        if (j > 0)                              /* Pressure on cell to S */
          f_new[i][j-1][2] -= dx[i][j] * aup;
      }
    }

    t += dt;
    n_step++;
	
    primivar(f_new, h, u, v);
    mom_tot = update_boundaries(f_new);
    if (mom_tot < mom_thr && n_step > 10) {
      strncpy(reason, "avalanche has stopped", 24);
      break;
    }
  }
  /* End of time loop */


  writeout(t, h, b, u, v, 2);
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
  int    i, j;
  double aux1, aux2;

  for (i = i_min; i < i_max; i++)
    for (j = j_min; j < j_max; j++) {
      aux1 = 1.0 / dA[i][j];
      aux2 = 1.0 / MAX(f[i][j][0], h_min*dA[i][j]);
      h[i][j] = f[i][j][0] * aux1;
      u[i][j] = f[i][j][1] * aux2;
      v[i][j] = f[i][j][2] * aux2;
      if (eromod > 0)
        b[i][j] = f[i][j][3] * aux1;

#ifndef TCC
      if (isnan(h[i][j]) || isnan(u[i][j]) || isnan(v[i][j])) {
        printf("\n   primivar:  Encountered NaN at (%d,%d)\n", i, j);
        printf("      f[0] = %5.3f  f[1] = %5.3f  f[2] = %5.3f  aux = %7.5f\n",
               f[i][j][0], f[i][j][1], f[i][j][2], aux);
        exit(32);
      }
#endif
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

/* Computes source terms in the equations for the conservative fields. */

double ***source_terms(double ***f, double **h, double **u, double **v)

{
  int    i, j, l, m, n;
  double v_abs, dir_cos, dir_sin, aux;
  double pi1, pi2, pi3;

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      v_abs = sqrt(SQ(u[i][j]) + SQ(v[i][j]));  /* "Turbulent" friction */
      aux = k[i][j] * SQ(v_abs) * dA[i][j];

      /* Erosion term: */
      if (eromod == 1)                          /* RAMMS erosion model */
        src[i][j][0] = k_erod * v_abs * dA[i][j];

      else if (eromod == 2)                     /* IsJo erosion model */
        src[i][j][0]
        = ( k[i][j]*SQ(v_abs) > tau_c[i][j] - mu[i][j]*gz[i][j]*h[i][j] ? \
            (k[i][j]*v_abs
             - (tau_c[i][j] - mu[i][j]*gz[i][j]*h[i][j]) / v_abs) * dA[i][j] : \
            0.0 );

      else if (eromod == 3) {                   /* IsPa erosion model */
        /* Compute dimensionless flow variables: */
        pi1 = 0.0;
        pi2 = 0.0;                              /* To be determined */
        pi3 = 0.0;

        /* Determine the closest table entry: */
        l = MAX(nU-1, floor(pi1 / PI1MAX * nU + 0.5));
        m = MAX(nY-1, floor(pi2 / PI2MAX * nY + 0.5));
        n = MAX(nF-1, floor(pi3 / PI3MAX * nF + 0.5));

        src[i][j][0] = k_IsPa[l][m][n] * v_abs * dA[i][j];
      }
	    
      /* Momentum sources (gravity and friction): */
      if (v_abs > 0.01) {
        dir_cos = u[i][j] / v_abs;
        dir_sin = v[i][j] / v_abs;
        src[i][j][1] = (gx[i][j] - dir_cos*mu[i][j]*gz[i][j])
		           * f_old[i][j][0]
		      - dir_cos * aux;
        src[i][j][2] = (gy[i][j] - dir_sin*mu[i][j]*gz[i][j])
                           * f_old[i][j][0]
                       - dir_sin * aux;
      }
      else {
        dir_cos = gx[i][j] / sqrt(SQ(gx[i][j]) + SQ(gy[i][j]));
        dir_sin = gy[i][j] / sqrt(SQ(gx[i][j]) + SQ(gy[i][j]));
        src[i][j][1] = (gx[i][j] > 0.0 \
	       ? MAX((gx[i][j] \
                  - dir_cos*mu[i][j]*gz[i][j])*f_old[i][j][0], 0.0) \
	       : MIN((gx[i][j] \
                  - dir_cos*mu[i][j]*gz[i][j])*f_old[i][j][0], 0.0));
        src[i][j][2] = (gy[i][j] > 0.0 \
	       ? MAX((gy[i][j] \
                  - dir_sin*mu[i][j]*gz[i][j])*f_old[i][j][0], 0.0) \
	       : MIN((gy[i][j] \
                  - dir_sin*mu[i][j]*gz[i][j])*f_old[i][j][0], 0.0));
      }

      /* Safety check for undefined results: */
#ifndef TCC
      if ((isnan(src[i][j][0]) || isnan(src[i][j][1]) || isnan(src[i][j][2])) {
        printf("\nNaN in src encountered at (%d,%d):\n", i, j);
        printf("   src[0] = %5.3f  src[1] = %5.3f  src[2] = %5.3f\n",
               src[i][j][0], src[i][j][1], src[i][j][2]);
        exit(33);
      }
#endif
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
   a time step with reduced dt if necessary. */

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
  int    i, j, west = m, east = 0, south = n, north = 0;
  double mom = 0.0, speed, vsq, vol_min;

  mov_vol = 0.0;
  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      vol_min = h_min * dA[i][j];
      vsq = (SQ(f[i][j][1]) + SQ(f[i][j][2]))
            / SQ(MAX(vol_min, f[i][j][0]));         /* Speed^2 */
      speed = sqrt(vsq);

      /* Boundaries of active domain */	    
      if (f[i][j][0] > vol_min && speed > u_min) {
        west  = MIN(west, i-1);
        east  = MAX(east, i+1);
        south = MIN(south, j-1);
        north = MAX(north, j+1);
      }

    /* Maximum fields, written to file(s) at end of run. */
      h_max[i][j]   = MAX(h_max[i][j], h[i][j]);
      if (speed > vel_max[i][j]) {
        vel_max[i][j] = speed;
        u_max[i][j] = u[i][j];
        v_max[i][j] = v[i][j];
        p_max[i][j] = vsq;
      }
      mom += speed * dA[i][j];
      if (speed > u_min)
        mov_vol += f[i][j][0];

      if (eromod > 0)                   /* Update erodible snow depth */
        f3_min[i][j] = MIN(f_new[i][j][3], f3_min[i][j]);
    }
  }

  i_min = MAX(0, west);
  i_max = MIN(m-1, east+1);             /* m x n nodes, (m-1) x (n-1) cells */
  j_min = MAX(0, south);
  j_max = MIN(n-1, north+1);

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
  FILE   *ifp;                  /* Pointer to input file handle */
  char   file_version[20], tstr[20];
  int    lest = 0;

  if ((ifp = fopen(ifn, "r")) == NULL) {
    printf("   Failed to open %s. STOP!\n\n", init_fn);
    exit(1);
  }

  /* Read parameter values.
     This is a less safe scanning routine than in SL-1D, but it should do
     for this purpose. */
  
  fscanf(ifp, "MoT-JFP input file version %s\n#\n", file_version);
  if (strcmp(file_version, INPUT_VERSION)) {
    printf("   Input file format version %s not supported. STOP!\n\n",
           file_version);
    exit(11);
  }
  lest += fscanf(ifp, "Area of Interest %s\n", topo_name);
  printf("   topo_name = %s\n", topo_name);
  lest += fscanf(ifp, "Run name %s\n#\n", run_name);
  printf("   run_name  = %s\n", run_name);
  lest += fscanf(ifp, "Grid filename %s\n", grid_fn);
  printf("   grid_fn   = %s\n", grid_fn);
  lest += fscanf(ifp, "Initialization filename %s\n", init_fn);
  printf("   init_fn   = %s\n", init_fn);
  lest += fscanf(ifp, "Release depth filename %s\n", h_fn);
  printf("   h_fn      = %s\n", h_fn);
  lest += fscanf(ifp, "Bed depth filename %s\n", b_fn);
  printf("   b_fn      = %s\n", b_fn);
  lest += fscanf(ifp, "Bed shear strength filename %s\n", tauc_fn);
  printf("   tauc_fn   = %s\n", tauc_fn);
  lest += fscanf(ifp, "Start velocity u filename %s\n", u_fn);
  printf("   u_fn      = %s\n", u_fn);
  lest += fscanf(ifp, "Start velocity v filename %s\n", v_fn);
  printf("   v_fn      = %s\n", v_fn);
  lest += fscanf(ifp, "Output filename root %s\n#\n", out_fn);
  printf("   out_fn    = %s\n", out_fn);

  /* Read the value of the gravitational constant as a string, check for the
     decimal sign (period or comma) and set the locale to "C" for the former
     and to "nb-NO" for the latter. */
  lest += fscanf(ifp, "Gravitational acceleration (m/s^2) %s\n", tstr);
  if (strchr(tstr, '.') != NULL) {
    setlocale(LC_NUMERIC, "C");         /* Locale is guaranteed to exist. */
    printf("   read_command_file:  LC_NUMERIC set to C.\n");
  }
  #ifdef WINDOWS
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "no_NO.UTF-8") != NULL)
      printf("   read_command_file:  LC_NUMERIC set to no_NO.UTF-8.\n");
    else {
      printf("   read_command_file:  Cannot switch to nb-NO. STOP!\n\n");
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
  printf("   g   = %f\n", g);

  /* Continue to read normally. */
  lest += fscanf(ifp, "Density (kg/m^3) %lf\n", &rho);
  printf("   rho = %f\n", rho);
  lest += fscanf(ifp, "Rheology %s\n", rheology);
  printf("   rheology  = %s\n", rheology);
  lest += fscanf(ifp, "Parameters %s\n", params);
  printf("   params    = %s\n", params);
  if (!strncmp(params, "constant", 9)) {
    lest += fscanf(ifp, "Static dry-friction coefficient (-) %lf\n", &mu_1);
    lest += fscanf(ifp, "Asymptotic friction coefficient (-) %lf\n", &mu_2);
    printf("   mu_1  = %f\n", mu_1);
    printf("   mu_2  = %f\n", mu_2);
  }
  else {
    lest += fscanf(ifp, "Static dry-friction coefficient (-) %s\n", mu1_fn);
    lest += fscanf(ifp, "Asymptotic friction coefficient (-) %s\n#\n", mu2_fn);
    printf("   mu1_fn   = %s\n", mu1_fn);
    printf("   mu2_fn   = %s\n", mu2_fn);
  }

  lest += fscanf(ifp, "Entrainment %s\n", erosion);
  printf("   erosion   = %s\n", erosion);
  if (!strncmp(erosion, "none", 5))
    eromod = 0;
  else if (!strncmp(erosion, "RAMMS", 6))
    eromod = 1;
  else if (!strncmp(erosion, "IsJo", 5))
    eromod = 2;
  else if (!strncmp(erosion, "IsPa", 5))
    eromod = 3;
  else {
    printf("   Entrainment model \"%s\" not implemented.\n", erosion);
    printf("   Calculation is carried out without entrainment.\n\n");
    eromod = 0;
  }
  printf("   eromod = %1d\n", eromod);
  if (eromod < 3) {
    lest += fscanf(ifp, "Erosion coefficient (-) %lf\n", &k_erod);
    if (k_erod <= 0.0) {
      printf("   Warning:  Set k_erod > 0 to obtain erosion! k_erod = 0 now.\n");
      k_erod = 0.0;
    }
    printf("   k_erod    = %5.3f\n", k_erod);
  }
  else {
    lest += fscanf(ifp, "Erosion coefficient (-) %s\n", erod_tab_fn);
    printf("   Erosion coefficients: %s\n", erod_tab_fn);
  }
    
  lest += fscanf(ifp, "Bed density (kg/m^3) %lf\n#\n", &rho_b);
  printf("   rho_b     = %7.2f kg/m^3\n", rho_b);
  lest += fscanf(ifp, "Simulation time (s) %lf\n", &t_max);
  printf("   t_max  = %f\n", t_max);
  lest += fscanf(ifp, "Minimum time step (s) %lf\n", &dt_min);
  printf("   dt_min = %f\n", dt_min);
  lest += fscanf(ifp, "Maximum time step (s) %lf\n", &dt_max);
  printf("   dt_max = %f\n", dt_max);
  lest += fscanf(ifp, "Output interval (s) %lf\n", &dt_dump);
  printf("   dt_dump = %f\n", dt_dump);
  lest += fscanf(ifp, "Write velocity vectors %s\n", write_vectors);
  lest += fscanf(ifp, "Minimum flow depth (m) %lf\n", &h_min);
  lest += fscanf(ifp, "Minimum speed (m/s) %lf\n", &u_min);
  lest += fscanf(ifp, "Momentum threshold (kg m/s) %lf\n", &mom_thr);
  lest += fscanf(ifp, "Initial CFL number (-) %lf\n", &cfl);

  fclose(ifp);

  if (lest != 27) {
     printf("   %d items read instead of 27. STOP!\n\n", lest);
     exit(21);
  }
  
  /* Check values for consistency and compute some derived quantities. */

  if (strlen(out_fn) == 0) {
    printf("   No output filename specified, write to ./result.\n");
    strncpy(out_fn, "result", 7);
  }
  
  if (rho <= 0.0) {
    printf("   Density has unphysical value %.1f kg/m^3. STOP!\n\n", rho);
    exit(13);
  }
  if (g < 0.0) {
    printf("   Gravity constant has unphysical value %.2f m/s^2. STOP!\n\n", g);
    exit(13);
  }

  if (strcmp(rheology, "JFP")) {
    printf("   Rheology \"%s\" not supported in this version. STOP!\n\n",
	   rheology);
    exit(12);
  }
  if (strcmp(params, "constant") && strcmp(params, "variable")) {
    printf("   Parameters must be either \"constant\" or \"variable\".\n");
    printf("   Set to \"%s\". STOP!\n\n", params);
    exit(13);
  }
  if (!strcmp(params, "constant") && (mu_1 < 0.0 || mu_2 <= mu_1)) {
    printf("   mu_1 >= 0 and mu_2 >= mu_1 required. STOP!\n\n");
    exit(15);
  }
  if (!strncmp(params, "variable", 9) && (strstr(mu1_fn, "_mu1.asc") == NULL)) {
    printf("   Static dry-friction parameter file does not end in '_mu1.asc'.\n");
    printf("   %s\n", mu1_fn);
  }
  if (!strncmp(params, "variable", 9) && (strstr(mu2_fn, "_mu2.asc") == NULL)) {
    printf("   Asymptotic friction parameter file does not end in '_mu2.asc'.\n");
    printf("   %s\n", mu2_fn);
  }

  if (rho_b <= 0.0) {
    printf("   Bed density > 0 required, set to %.2f kg/m^3.\n", rho);
    rho_b = rho;
  }
  rrb = rho / rho_b;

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

/* Reads the grid file containing all the geometrical information needed.
   If the input format is "gnuplot", the geometrical quantities are read
   from the file, in the case of ESRI format, they need to be computed. */

void read_grid_file(char *grid_fn)

{
  FILE *gfp;
  char nodeline[256];
  int i, j, NaN;
  double aux, auy, auz, dzdx, dzdy, **z;
	
  if ((gfp = fopen(grid_fn, "r")) == NULL) {
    printf("   read_grid_file:  Failed to open %s. STOP!\n\n", grid_fn);
    exit(11);
  }

  /* Read the header, which will be used in the output files: */
 
  fscanf(gfp, "ncols %d\nnrows %d\nxllcorner %lf\nyllcorner %lf\n",
         &n, &m, &xllcorner, &yllcorner);
  fscanf(gfp, "cellsize %lf\nNODATA_value %d\n", &cellsize, &NaN);
  sprintf(header, "ncols %d\nnrows %d\nxllcorner %f\nyllcorner %f\n",
          n, m, xllcorner, yllcorner);
  sprintf(nodeline, "cellsize %f\nNODATA_value -9999\n", cellsize);
  strcat(header, nodeline);
  fclose(gfp);

  /* Allocate all dynamic arrays and read the z-coordinates: */
  allocate();
  z = allocate2(m, n);
  read_raster(grid_fn, z, m, n, xllcorner, yllcorner, cellsize, 0);

  /* Calculate the quantities that are used in the simulation: */
  for (i = 0; i < m; i++)
    for (j = 0; j < n; j++) {
      if (i == 0)
        dzdx = (z[1][j] - z[0][j]) / cellsize;    /* dz/dx */
      else if (i == m-1)
        dzdx = (z[m-1][j] - z[m-2][j]) / cellsize;
      else
        dzdx = 0.5 * (z[i+1][j]-z[i-1][j]) / cellsize;
      if (j == 0)
        dzdy = (z[i][1] - z[i][0]) / cellsize;    /* dz/dy */
      else if (j == n-1)
        dzdy = (z[i][n-1] - z[i][n-2]) / cellsize;
      else 
        dzdy = 0.5 * (z[i][j+1]-z[i][j-1]) / cellsize;
      aux = sqrt(1.0 + SQ(dzdx));
      auy = sqrt(1.0 + SQ(dzdy));
      auz = 1.0 + SQ(dzdx) + SQ(dzdy);
      dx[i][j] = cellsize * aux;
      dy[i][j] = cellsize * auy;
      gx[i][j] = -g * dzdx * aux / auz;
      gy[i][j] = -g * dzdy * auy / auz;
      auz = sqrt(auz);
      gz[i][j] = g / auz;     /* Count normal component of gravity positive */
      dA[i][j] = SQ(cellsize) * auz;
    }
  deallocate2(z, m);

  printf("   read_grid_file:  Finished.\n");
}

/***************************/
/* End of read_grid_file() */
/***************************/


/*************************/
/*                       */
/*  read_init_file(...)  */
/*                       */
/*************************/

/* Reads the initialization file(s) containing all the start values. */

void read_init_file(int m, int n)

{
  FILE   *ifp;
  char   version[16];
  int    i, j, ec;

  /* Release area and release depth (compulsory file) */
  ec = read_raster(h_fn, h, m, n, xllcorner, yllcorner, cellsize, 1);
  if (ec == 1) {
    printf("   read_init_file:  No file for release depth. STOP!\n");
    exit(22);
  }

  /* Initial velocity in x-direction (assume 0 everywhere if not present) */
  ec = read_raster(u_fn, u, m, n, xllcorner, yllcorner, cellsize, 1);
  if (ec == 1)
    printf("   read_init_file:  No file for initial x-velocity.\n");

  /* Initial velocity in y-direction (assume 0 everywhere if not present) */
  ec = read_raster(v_fn, v, m, n, xllcorner, yllcorner, cellsize, 1);
  if (ec == 1)
    printf("   read_init_file:  No file for initial y-velocity.\n");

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
  if (eromod == 2 || eromod == 3) {     /* IsJo, IsPa erosion models */
    ec = read_raster(tauc_fn, tau_c, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec == 1) {
      printf("   read_init_file:  No file for bed shear strength. STOP!\n");
      exit(24);
    }
    for (i = 0; i < m; i++)
      for (j = 0; j< n; j++)
        tau_c[i][j] /= rho;             /* Scale tau_c by flow density */
  }

  /* Friction parameters, possibly including forest effects */
  if (!strcmp(params, "variable")) {
    ec = read_raster(mu_fn, mu, m, n, xllcorner, yllcorner, cellsize, 1);
    ec += read_raster(k_fn, k, m, n, xllcorner, yllcorner, cellsize, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file(s) for mu, k. STOP!\n");
      exit(25);
    }
  }
  else
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++) {
        mu[i][j] = mu_g;
        k[i][j] = k_g;
      }

  /* Impenetreable areas */
  /* Not implemented yet! */

  /* Initialize the conservative field variables: */
  mov_vol = 0.0;
  for (i = 0; i < m; i++) {
    for (j = 0; j < n; j++) {
      f_new[i][j][0] = h[i][j] * dA[i][j];
      f_new[i][j][1] = f_new[i][j][0] * u[i][j];
      f_new[i][j][2] = f_new[i][j][0] * v[i][j];
      if (eromod > 0)
        f_new[i][j][3] = f3_min[i][j] = b[i][j] * dA[i][j];
      mov_vol += f_new[i][j][0];
      /* Initialize erosion rate to 0 here so that it need not be computed
         again in each timestep when running without erosion. */
      src[i][j][0] = 0.0;
    }
  }
 
  /* If erosion model IsPa is chosen, read table of erosion coefficients: */
  if (eromod == 3) {
    if ((ifp = fopen(erod_tab_fn, "rb")) == NULL) {
      printf("   read_init_file:  Failed to open %s. STOP!\n\n", erod_tab_fn);
      exit(21);
    }
    i = fscanf(ifp,
               "Erosion coefficient table for IsPa module in MoT-Voellmy");
    j = fscanf(ifp, " version %s\n", version);
    if (i != 56 || j < 10) {
      printf("   read_init_file:  Incorrect header in erosion table.\n\n");
      exit(65);
    }
    else
      printf("   read_init_file:  Erosion table version %s.\n", version);

    for (i = 0; i < nU; i++)
      for (j = 0; j < nY; j++)
        fread(k_IsPa[i][j], sizeof(double), nF, ifp);
    fclose(ifp);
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
  int    mr, nr, i, j, lest;
  double xll_read, yll_read, cs_read;

  /* Open raster file for reading. */
  if ((ifp = fopen(raster_fn, "r")) == NULL)
    return 1;

  /* Read file header and check values for consistency. */
  if (fscanf(ifp, "ncols %d nrows %d xllcorner %lf yllcorner %lf \
             cellsize %lf NODATA_value -9999\n",
	     &nr, &mr, &xll_read, &yll_read, &cs_read) != 5) {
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

  /* Read data one by one. */
  for (i = 0; i < m; i++) {
    for (j = 0; j < n; j++) {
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

/* For each variable and each timestep, a separate file with a 6-line
   standard header in ESRI ASCII grid format is written (pass = 1).
   At the end of the simulation (pass = 2), corresponding files of maximum
   values are written as well. */

void writeout(double tid, double **h, double **b, double **u, double **v,
              int pass)

{
  int    i, j;
  char   step[9], hfn[267], ufn[267], vfn[267], sfn[267], bfn[267];

  /* Create file names and open output files: */
  sprintf(step, "%04d.asc", n_dump);
  strcpy(hfn, out_fn);
  strcpy(sfn, out_fn);
  strcat(hfn, "_h_");
  strcat(sfn, "_s_");
  strcat(hfn, step);
  strcat(sfn, step);
  if ((hfp = fopen(hfn,"w")) == NULL || (sfp = fopen(sfn,"w")) == NULL) {
    printf("   Failed to open output file %s. STOP!\n\n", hfn);
    exit(64);
  }
  fprintf(hfp, "%s", header);
  fprintf(sfp, "%s", header);

  /* Write data to the files and then close them: */
  for (i = 0; i < m; i++) {
    for (j = 0; j < n-1; j++) {
      fprintf(hfp, "%.3f ", h[i][j]);
      fprintf(sfp, "%.3f ", sqrt(SQ(u[i][j])+SQ(v[i][j])));
    }
    fprintf(hfp, "%.3f\n", h[i][n-1]);
    fprintf(sfp, "%.3f\n", sqrt(SQ(u[i][n-1])+SQ(v[i][n-1])));
  }
  fclose(hfp);
  fclose(sfp);

  /* Wite snow-cover file only if an erosion model was specified: */
  if (eromod > 0) {
    strcpy(bfn, out_fn);
    strcat(bfn, "_b_");
    strcat(bfn, step);
    if ((bfp = fopen(bfn, "w")) == NULL) {
      printf("   Failed to open output file at step %s. STOP!\n\n", step);
      exit(64);
    }
    fprintf(bfp, "%s", header);
    for (i = 0; i < m; i++) {
      for (j = 0; j < n-1; j++)
        fprintf(bfp, "%.3f ", b[i][j]);
      fprintf(bfp, "%.3f\n", b[i][n-1]);
    }
    fclose(bfp);
  }

  /* Write files for u, v only if requested: */
  if (!strncmp(write_vectors, "yes", 4)) {
    strcpy(ufn, out_fn);
    strcpy(vfn, out_fn);
    strcat(ufn, "_u_");
    strcat(vfn, "_v_");
    strcat(ufn, step);
    strcat(vfn, step);
    if ((ufp = fopen(ufn,"w")) == NULL || (vfp = fopen(vfn,"w")) == NULL) {
      printf("   Failed to open output file %s. STOP!\n\n", ufn);
      exit(64);
    }
    fprintf(ufp, "%s", header);
    fprintf(vfp, "%s", header);
    for (i = 0; i < m; i++) {
      for (j = 0; j < n-1; j++) {
        fprintf(ufp, "%.3f ", u[i][j]);
        fprintf(vfp, "%.3f ", v[i][j]);
      }
      fprintf(ufp, "%.3f\n", u[i][n-1]);
      fprintf(vfp, "%.3f\n", v[i][n-1]);
    }
    fclose(ufp);
    fclose(vfp);
  }

  if (pass == 2) {                    /* Write files with maximum values */

    /* Create file names and open output files: */
    sprintf(step, "max.asc");
    strcpy(hfn, out_fn);
    strcpy(sfn, out_fn);
    strcat(hfn, "_h_max.asc");
    strcat(sfn, "_s_max.asc");
    if ((hfp = fopen(hfn, "w")) == NULL || (sfp = fopen(sfn,"w")) == NULL) {
      printf("   Failed to open output file. STOP!\n\n");
      exit(64);
    }
    fprintf(hfp, "%s", header);
    fprintf(sfp, "%s", header);

    /* Write data to the files and then close them: */
    for (i = 0; i < m; i++) {
      for (j = 0; j < n-1; j++) {
        fprintf(hfp, "%.3f ", h_max[i][j]);
        fprintf(sfp, "%.3f ", sqrt(SQ(u_max[i][j])+SQ(v_max[i][j])));
      }
      fprintf(hfp, "%.3f\n", h_max[i][n-1]);
      fprintf(sfp, "%.3f\n", sqrt(SQ(u_max[i][n-1])+SQ(v_max[i][n-1])));
    }
    fclose(hfp);
    fclose(sfp);

    /* Write min. snow cover depth only if erosion was specified: */
    if (eromod > 0) {
      strcpy(bfn, out_fn);
      strcat(bfn, "_b_min.asc");
      if ((bfp = fopen(bfn, "w")) == NULL) {
        printf("   Failed to open output file for min. values. STOP!\n\n");
        exit(64);
      }
      fprintf(bfp, "%s", header);

      for (i = 0; i < m; i++) {
        for (j = 0; j < n-1; j++)
          fprintf(bfp, "%.3f ", f3_min[i][j]/dA[i][j]);
        fprintf(bfp, "%.3f\n", f3_min[i][n-1]/dA[i][n-1]);
      }
      fclose(bfp);
    }

    /* Write files for u, v only if requested: */
    if (!strncmp(write_vectors, "yes", 4)) {
      strcpy(ufn, out_fn);
      strcpy(vfn, out_fn);
      strcat(ufn, "_u_max.asc");
      strcat(vfn, "_v_max.asc");
      if ((ufp = fopen(ufn,"w")) == NULL || (vfp = fopen(vfn,"w")) == NULL) {
        printf("   Failed to open output file %s. STOP!\n\n", ufn);
        exit(64);
      }
      fprintf(ufp, "%s", header);
      fprintf(vfp, "%s", header);
      for (i = 0; i < m; i++) {
        for (j = 0; j < n-1; j++) {
          fprintf(ufp, "%.3f ", u_max[i][j]);
          fprintf(vfp, "%.3f ", v_max[i][j]);
        }
        fprintf(ufp, "%.3f\n", u_max[i][n-1]);
        fprintf(vfp, "%.3f\n", v_max[i][n-1]);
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
  f_old   = allocate3(m, n, 4);
  f_new   = allocate3(m, n, 4);
  src     = allocate3(m, n, 3);

  dx      = allocate2(m, n);
  dy      = allocate2(m, n);
  dA      = allocate2(m, n);
  gx      = allocate2(m, n);
  gy      = allocate2(m, n);
  gz      = allocate2(m, n);
  h       = allocate2(m, n);
  u       = allocate2(m, n);
  v       = allocate2(m, n);
  h_max   = allocate2(m, n);
  vel_max = allocate2(m, n);
  u_max   = allocate2(m, n);
  v_max   = allocate2(m, n);
  p_max   = allocate2(m, n);
  mu      = allocate2(m, n);
  k       = allocate2(m, n);

  if (eromod > 0) {
    b      = allocate2(m, n);
    f3_min = allocate2(m, n);
    tau_c  = allocate2(m, n);

    if (eromod == 3) {                  /* IsPa erosion model */
      k_IsPa = allocate3(nU, nY, nF);       /* Table of erosion rates */
      f_Bou  = allocate3(nU, nY, nF);       /* Table of Boussinesq coeffs. */
    }
  }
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
  if (eromod > 0) {
    if (eromod == 3) {
      deallocate3(k_IsPa, nU, nY);
      deallocate3(f_Bou, nU, nY);
    }
    deallocate2(b, m);
    deallocate2(f3_min, m);
    deallocate2(tau_c, m);
  }

  deallocate3(src, m, n);
  deallocate3(f_new, m, n);
  deallocate3(f_old, m, n);

  deallocate2(mu, m);
  deallocate2(k, m);
  deallocate2(dx, m);
  deallocate2(dy, m);
  deallocate2(dA, m);
  deallocate2(gx, m);
  deallocate2(gy, m);
  deallocate2(gz, m);
  deallocate2(h, m);
  deallocate2(u, m);
  deallocate2(v, m);
  deallocate2(h_max, m);
  deallocate2(vel_max, m);
  deallocate2(p_max, m);
}

/*************************/
/*  End of deallocate()  */
/*************************/
