/* Compiler flags */
/* #define TCC */
#define GCC
/* #define WINDOWS */
#define LINUX

#ifdef WINDOWS
  #define _CRT_RAND_S       /* Must be defined before including stdlib.h! */
  #include <limits.h>
#endif
#ifdef LINUX
  #include <sys/random.h>               /* To seed rand48() via getrandom() */
#endif

/* Code version */
#define VERSION         "2019-02-28"
#define INPUT_VERSION   "2019-02-28"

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
#include <omp.h>                    /* OpenMP for parallel processing */

/* General constants and simple functions */

#define SQ(A)       ((A) * (A))
#define MAX(a,b)    ((a) > (b) ? (a) : (b))
#define MIN(a,b)    ((a) < (b) ? (a) : (b))
#define EPS         3.0e-7          /* Stop criterion in beta_cont_frac */
#define ITMAX       200             /* Max. # iterations in beta_cont_frac */


/* The following variables are declared before main(...) to make them
   accessible to other subroutines within the same file, in particular the
   ones responsible for reading the input file and for memory allocation. */
   
/* File names and handles */

char topo_name[256];                /* Name of avalanche path */
char run_name[256];                 /* Name of this specific simulation */
char grid_fn[256];                  /* Name of grid file */
char h_fn[256];                     /* Name of release depth raster file*/
char b_fn[256];                     /* Name of bed depth raster file */
char tauc_fn[256];                  /* Name of bed shear strength raster file */
char mu_fn[256], k_fn[256];         /* Names of friction coefficient files */
char nD_fn[256];                    /* Name of file with forest properties nD */
char erod_tab_fn[256];              /* Name of file with IsPa erosion table */
char out_fn[256];                   /* Name of output file */
char comment[880-5*sizeof(int)];    /* Can be used for comments */
FILE *cfp, *gfp, *dfp, *ofp, *mfp;  /* Pointers to files with commands,   */
FILE *hfp, *ufp, *vfp, *sfp, *bfp;  /* grid data, initialization data,    */
                                    /* time slice data and maximum values */

/* Variables concerning the numerics */

char   *fmt;                        /* w: ESRI_ASCII_Grid, wb: BinaryTerrain */
char   header[512];                 /* Header of ASCII raster files */
int    nts = 0;                     /* Time step number */
int    n_proc = 1;                  /* Number of parallel threads */
int    nMC = 1;                     /* Number of Monte Carlo trials */
int    chunksize;                   /* # tasks assigned to threads at once */
double cfl = 0.8;                   /* Courant-Friedrichs-Levy number */
double dt_min = 0.0001;             /* Minimum admissible time step */
double dt_max = 0.2;                /* Maximum admissible time step */
double t_max = 1000.0;              /* Maximum time for a model run (s) */
double h_min = 0.05;                /* Minimum flow height in active cells */
double u_min = 0.01;                /* Minimum flow speed in active cells */
double mom_thr;                     /* Stop criterion for flow momentum */
/*double fac_h0_min, fac_h0_max;*/      /* */
/*double fac_mu_min, fac_mu_max;*/      /* Lower and upper bounds for PDFs of */
/*double fac_k_min, fac_k_max;*/        /*   h0, mu, k, tau_c */
/*double fac_tauc_min, fac_tauc_max;*/  /* */

/* Grid-related variables */

int    m, n;                        /* Number of grid nodes */
double xllcorner, yllcorner;        /* Lower left corner of grid */
double cellsize;                    /* Projected size of square cell */
double **dx, **dy, **dA;            /* Cell lengths and areas */

/* Physical constants and material properties */

double g = 9.81;                    /* Gravitational acceleration (m/s^2) */
double **gx, **gy, **gz0;           /* Components of grav. accel. */
double **kxx, **kyy, **kxy;         /* Components of curvature tensor */
double **G_xy;                      /* Rescaled off-diagonal element of
                                       metric tensor */
double rho   = 250.0;               /* Flow density (kg/m^3) */
double rho_b = 200.0;               /* Bed (snow cover) density */
double rrb = 1.25;                  /* Ratio rho / rho_b */
double mu_gm = 0.0;                 /* Coulomb friction coefficient in flow */
double k_gm = 0.0;                  /* Dimensionless turb. friction coeff. */
double kp = 1.0;                    /* Passive earth-pressure coefficient */
double cD = 1.0;                    /* Drag coefficient of a tree */
double k_erod;                      /* Erosion coefficient à la RAMMS */
char   rheology[16];                /* Type of friction law / rheology */
char   params[9];                   /* Friction parameters can be
                                       "constant" or "variable" */
char   curveff[4];                  /* Curvature effects (yes/no) */
char   foresteff[4];                /* Drag in forest (yes/no) */
int    para = 0;                    /* Const./variable friction param. (0/1) */
int    curve = 0;                   /* Curvature effects (1/0) */
int    forest = 0;                  /* Drag in forest (1/0) */
int    eromod;                      /* Numerical code for erosion model */
long   utm_code;                    /* Coded UTM zone, between -60 and 60 */
int    epsg;                        /* EPSG code for geodetic datum */

/* Variables related to Monte Carlo process */

char   tab_h0_fn[255];              /* Path names of tables of the CPDFs */
char   tab_mu_fn[255];              /* for the stochastic variables */
char   tab_k_fn[255];               /* fac_h0, fac_mu, fac_k, fac_tauc */
char   tab_tauc_fn[255];            /* multiplying h0_m, mu_m, k_m, tauc_m */
double h_thr;                       /* Min. flow/deposit depth for a "hit" */

/* Field variables, declared as pointers for dynamic memory allocation. */

double **z0;                        /* Surface elevation */
double **b0, **tauc_m, **tau_c;     /* Bed depth and bed shear strength */
double **mu_m, **k_m, **mu0, **k0;  /* Spatially variable friction params. */
double **h0_m, **h0;                /* Field of initial values of h */
double **hits;                      /* Counting # hits in each cell */
double **nD;                        /* Trees per unit area times diameter */
float  *data;                       /* Used for writing BinaryTerrain file */

/* Subroutines */

void   read_command_file(char *);
void   read_grid_file(char *);
void   update_surface(double **);
void   read_init_file(int, int, double, double, double);
int    read_raster(char *, double **, int, int, double, double, double,
                   double, int);
void   allocate(void);
void   deallocate(void);
double **allocate2(int, int);       /* Dynamical allocation of 2D arrays */
double ***allocate3(int, int, int); /* Dynamical allocation of 3D arrays */
void   deallocate2(double **, int);
void   deallocate3(double ***, int, int);
/*double beta_cont_frac(double, double, double, int);
double incomplete_beta(double, double, double);
double incomplete_beta_inv(double, double, double);
double random_draw(char *, double, double, double); */
int    voellmy(double **, double **, double **, double **, double **,
               double **, double, double);
                                    /* Computational kernel, Voellmy model */
double find_dt(double **, double **, double **, double **, double, int,
               int, int, int);      /* Dynamical determination of time step */
double ***source_terms(double ***, double ***, double **, double **, double **,
                       double **, double **, double **, double **, double **,
                       double, double, int, int, int, int);
void   primivar(double ***, double **, double **, double **, double **,
                int, int, int, int);
double update_boundaries(double ***, double **, double **, double **, double,
                         int, int, int, int);
void   writeout(double **, char *, char *, int, int, int, int, char *, char *);



/***************/
/*             */
/*  main(...)  */
/*             */
/***************/


int main(int argc, char *argv[])

{
  unsigned short seed16v[3];
  int    nMC_good = 0, nMC_bad = 0; /* Count successful/failed simulations */
  int    i, j, l;                   /* Counters for grid cells, MC trials */
  int    success;                   /* Exit status of voellmy() */
  double mu_g, k_g;                 /* Constant friction parameters */
  double fac_h0, fac_mu, fac_k, fac_tauc;   /* Random factors */
  double **h_max;                   /* Max. flow/deposit depth in simulation */
  double **h0;                      /* Stochastic fracture depth */
  double **mu0, **k0;               /* Stochastic friction parameter fields */
  #ifdef WINDOWS
    unsigned int    number;         /* Used for pseudo-random number */
    errno_t         err;            /* generator in Windows */
  #endif



  printf("\n");
  printf("*****************************************************************\n");
  printf("*                                                               *\n");
  printf("*  Voellmy_pro v. %10s                Dieter Issler, NGI  *\n",
         VERSION);
  printf("*                                                               *\n");
  printf("*  Probabilistic run-out calculation for snow avalanches over   *\n");
  printf("*  complex terrain with MoT-Voellmy.                            *\n");
  printf("*                                                               *\n");
  printf("*****************************************************************\n");
  printf("\n\n");

  if (argc != 2) {
    printf("   Usage:  Voellmy_pro <input filename>\n\n");
    exit(1);
  }

  /* Set up the calculation. */

  read_command_file(argv[1]);
  read_grid_file(grid_fn);      /* Load z0 and reference raster header. */
  read_init_file(m, n, xllcorner, yllcorner, cellsize);
                                /* Initializes all field variables, too. */

  /* Begin parallel processing.
     Generate nMC sample parameter sets and call voellmy(...). Keep track of
     simulations that failed.
     Divide the MC trials into approximately equal chunks for each thread. */
     
  /* chunksize = (int) ceil((double) nMC / n_proc); */
  chunksize = 1;

  /*---------------------------
  | Start of parallel threads |
  ---------------------------*/

  #pragma omp parallel num_threads(n_proc) default(shared) \
    private(l, i, j, success, fac_h0, fac_mu, fac_k, fac_tauc, \
            h_max, h0, mu0, k0, tau_c, seed16v)
  {
    #ifdef LINUX
      for (l = 0; l < 3; l++)           /* Seed the drand48() PRNG by using */
        getrandom(&seed16v[l], sizeof(short), '\0');/* a Linux system call. */
      seed48(seed16v);
    #endif
    /* Allocate all the variables needed for each simulation once per thread.
       When the thread has finished its work share, it deallocates them. */

    h0 = allocate2(m, n);
    mu0 = allocate2(m, n);
    k0 = allocate2(m, n);
    h_max = allocate2(m, n);
    if (eromod > 1)                     /* Erosion model IsJo */
      tau_c = allocate2(m, n);

    /*---------------------------
    | Start of Monte Carlo loop |
    ---------------------------*/

    #pragma omp for schedule(dynamic,chunksize) nowait
    for (l = 0; l < nMC; l++) {
      /* printf("   Thread %d doing loop iteration %5d.\n",
                omp_get_thread_num(), l); */
	  
      /* For testing the rest, use uniformly distributed random numbers */
      #ifdef LINUX
	    fac_h0 = drand48() + 0.5;
	    fac_mu = drand48() + 0.5;
	    fac_k  = drand48() + 0.5;
	  #endif
      #ifdef WINDOWS
        err = 0
        err += rand_s(&number);  
        fac_h0 = (double) number / ((double) UINT_MAX + 1.0)) + 0.5;  
        err += rand_s(&number);  
        fac_mu = (double) number / ((double) UINT_MAX + 1.0)) + 0.5;       
        err += rand_s(&number);  
        fac_k  = (double) number / ((double) UINT_MAX + 1.0)) + 0.5;  
      #endif
    
      /* mu_gm and k_gm were set to 0 if friction coefficients are variable. */
      mu_g = mu_gm * fac_mu;
      k_g  = k_gm  * fac_k;
      
      for (i = 0; i < m; i++)
        for (j = 0; j < n; j++) {
          h_max[i][j] = 0.0;
          h0[i][j]  = h0_m[i][j] * fac_h0;
          mu0[i][j] = mu_m[i][j] * fac_mu;
          k0[i][j]  = k_m[i][j]  * fac_k;
        }
      if (eromod > 0) {
        #ifdef LINUX
          fac_tauc = drand48() + 0.5;
	    #endif
        #ifdef WINDOWS
          err += rand_s(&number);  
          fac_tauc = (double) number / ((double) UINT_MAX + 1.0)) + 0.5;  
        #endif
        /* fac_tauc = random_draw(dist_tauc, 1, fac_tauc_min, fac_tauc_max); */
        for (i = 0; i < m; i++)
          for (j = 0; j < n; j++)
            tau_c[i][j] = tauc_m[i][j] * fac_tauc;
      }
    
	  /* Run MoT-Voellmy with the random parameters: */

      success = voellmy(h0, mu0, k0, b0, tau_c, h_max, mu_g, k_g);
      
      /* Then update the spatial distribution of the number of hits if the
         simulation succeeded: */
         
	  if (success == 0) {
        #pragma omp atomic
        nMC_good++;

        /* Update **hits where the max. flow/deposit depth exceeds h_min.
           The evaluation can work in parallel, but updating of hits[i][j]
           must be atomic. */
        for (i = 0; i < m; i++)
	      for (j = 0; j < n; j++)
            if (h_max[i][j] > h_min)
              #pragma omp atomic
              hits[i][j] += 1.0;
	    printf("   Thread %d, Trial %7d:  h0 %4.2f  mu %5.3f  k %5.3f  OK.\n",
	           omp_get_thread_num(), l, fac_h0, fac_mu, fac_k);
      }
	  else {
        #pragma omp atomic
        nMC_bad++;
	    printf("   Trial %7d:  h0 *= %4.2f  mu *= %5.3f  k *= %5.3f failed.\n",
	           l, fac_h0, fac_mu, fac_k);
	  }
    }

    /*-------------------------
    | End of Monte Carlo loop |
    -------------------------*/

    /* Deallocate the private array variables of the thread. */
    
    if (eromod > 1) {                   /* Erosion model IsJo */
      deallocate2(tau_c, m);
    }
    deallocate2(h_max, m);
    deallocate2(k0, m);
    deallocate2(mu0, m);
    deallocate2(h0, m);
  }

  /*-------------------------
  | End of parallel threads |
  -------------------------*/
  
  /* Finish by dividing the raster by the number of successful simulations
     to get the relative hit probabilities for each cell: */
  
  if (nMC_good > 0) {
	for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        hits[i][j] /= nMC_good;
    writeout(hits, "_prob", fmt, 0, m, 0, n, header, "");
	printf("\n   %d / %d successful simulations.\n\n", nMC_good, nMC);
  }
  else {
    printf("\n   All simulations failed, no result file written.\n\n");
	exit(1);
  }

  /* Deallocate all arrays that remain. */
  deallocate();
  
  exit(0);
}

/*******************/
/*  End of main()  */
/*******************/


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
  char   d_str[512];                /* Dummy string to receive unused data */
  int    lest = 0;                  /* Counts # variables read */

  if ((ifp = fopen(ifn, "r")) == NULL) {
    printf("   Failed to open %s. STOP!\n\n", ifn);
    exit(1);
  }

  /* Read parameter values.
     This is a less safe scanning routine than in SL-1D, but it should do
     for this purpose. */

  /* General information, file names: */
  
  fscanf(ifp, "Voellmy_pro input file version %s\n#\n", file_version);
  if (strcmp(file_version, INPUT_VERSION)) {
    printf("   Input file format version %s not supported. STOP!\n\n",
           file_version);
    exit(11);
  }
  lest += fscanf(ifp, "Area of Interest %s\n", topo_name);
  lest += fscanf(ifp, "UTM zone %s\n", utm_str);
  lest += fscanf(ifp, "EPSG geodetic datum code %d\n", &epsg);
  lest += fscanf(ifp, "Run name %s\n#\n", run_name);
  lest += fscanf(ifp, "Grid filename %s\n", grid_fn);
  lest += fscanf(ifp, "Release depth filename %s\n", h_fn);
  lest += fscanf(ifp, "Bed depth filename %s\n", b_fn);
  lest += fscanf(ifp, "Bed shear strength filename %s\n", tauc_fn);
  lest += fscanf(ifp, "Forest data filename %s\n", nD_fn);
  lest += fscanf(ifp, "Start velocity u filename %s\n", d_str);
  lest += fscanf(ifp, "Start velocity v filename %s\n", d_str);
  
  lest += fscanf(ifp, "Output filename root %s\n", out_fn);
  lest += fscanf(ifp, "Output format %s\n#\n", output_format);
  if (!strncmp(output_format, "ESRI_ASCII_Grid", 16))
    fmt = "w";
  else if (!strncmp(output_format, "Binary_Terrain", 15))
    fmt = "wb";
  else {
    printf("   read_command_file:  Output format %s not supported. STOP!\n\n",
           output_format);
    exit(11);
  }

  /* Physical parameters: */

  /* Read the value of the gravitational constant as a string, check for the
     decimal sign (period or comma) and set the locale to "C" for the former
     and to "nb-NO" for the latter. */
  lest += fscanf(ifp, "Gravitational acceleration (m/s^2) %s\n", tstr);
  if (strchr(tstr, '.') != NULL) {
    setlocale(LC_NUMERIC, "C");         /* Locale is guaranteed to exist. */
  }
  #ifdef WINDOWS
  else if (strchr(tstr, ',') != NULL) {
    if (setlocale(LC_NUMERIC, "no_NO.UTF-8") != NULL)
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

  /* Continue to read normally. */
  lest += fscanf(ifp, "Density (kg/m^3) %lf\n", &rho);
  lest += fscanf(ifp, "Rheology %s\n", rheology);
  lest += fscanf(ifp, "Parameters %s\n", params);
  if (!strncmp(params, "constant", 9)) {
    para = 0;
    lest += fscanf(ifp, "Dry-friction coefficient (-) %lf\n", &mu_gm);
    lest += fscanf(ifp, "Turbulent drag coefficient (-) %lf\n", &k_gm);
  }
  else {
    para = 1;
    lest += fscanf(ifp, "Dry-friction coefficient (-) %s\n", mu_fn);
    lest += fscanf(ifp, "Turbulent drag coefficient (-) %s\n#\n", k_fn);
  }

  lest += fscanf(ifp, "Centrifugal effects %s\n", curveff);
  if (!strncmp(curveff, "yes", 4) || !strncmp(curveff, "Yes", 4))
    curve = 1;

  lest += fscanf(ifp, "Forest effects %s\n", foresteff);
  if (!strncmp(foresteff, "yes", 4) || !strncmp(foresteff, "Yes", 4))
    forest = 1;
  lest += fscanf(ifp, "Passive earth-pressure coeff. (-) %lf\n", &kp);
  lest += fscanf(ifp, "Tree drag coefficient (-) %lf\n", &cD);

  lest += fscanf(ifp, "Entrainment %s\n", erosion);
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
  lest += fscanf(ifp, "Erosion coefficient (-) %lf\n", &k_erod);
  if (eromod == 0 || eromod == 2)
    k_erod = 0.0;                       /* No need for erosion coefficient */
  else if (eromod == 1 && k_erod <= 0.0) {
    printf("   Warning:  You need k_erod > 0 to obtain erosion!\n");
    k_erod = 0.0;
  }
  lest += fscanf(ifp, "Bed density (kg/m^3) %lf\n#\n", &rho_b);

  /* Parameters concerning the numerics: */

  lest += fscanf(ifp, "Simulation time (s) %lf\n", &t_max);
  lest += fscanf(ifp, "Minimum time step (s) %lf\n", &dt_min);
  lest += fscanf(ifp, "Maximum time step (s) %lf\n", &dt_max);
  lest += fscanf(ifp, "Minimum flow depth (m) %lf\n", &h_min);
  lest += fscanf(ifp, "Minimum speed (m/s) %lf\n", &u_min);
  lest += fscanf(ifp, "Momentum threshold (kg m/s) %lf\n", &mom_thr);
  lest += fscanf(ifp, "Initial CFL number (-) %lf\n", &cfl);
  lest += fscanf(ifp, "Number of parallel threads (-) %d\n", &n_proc);
  lest += fscanf(ifp, "Chunksize (-) %d\n#\n", &chunksize);

  /* Probabilistic parameters: */

  lest += fscanf(ifp, "Number of Monte Carlo trials %d\n", &nMC);
  lest += fscanf(ifp, "CPDF table for fracture depth h0 %s\n", tab_h0_fn);
  lest += fscanf(ifp, "CPDF table for dry-friction coeff. mu %s\n", tab_mu_fn);
  lest += fscanf(ifp, "CPDF for turbulent friction coeff. k %s\n", tab_k_fn);
  lest += fscanf(ifp, "CPDF table for bed strength tau_c %s\n", tab_tauc_fn);
  lest += fscanf(ifp, "Deposit threshold (m) %lf\n", &h_thr);

  fclose(ifp);
  if (lest != 41) {
     printf("   %d items read instead of 41. STOP!\n\n", lest);
     exit(21);
  }
  
  /* Check values for consistency and compute some derived quantities. */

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
  if (!strcmp(params, "constant") && (mu_gm < 0.0 || k_gm < 0.0)) {
    printf("   mu >= 0 and k >= 0 required. STOP!\n\n");
    exit(15);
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

  if (h_min <= 0.0 || u_min <= 0.0 || mom_thr <= 0.0) {
    printf("   h_min, u_min, mom_thr > 0 required. STOP!\n\n");
    exit(18);
  }
  mom_thr /= rho;

  return;
}

/******************************/
/* End of read_command_file() */
/******************************/


/*************************/
/*                       */
/*  read_grid_file(...)  */
/*                       */
/*************************/

/* Reads the grid file and computes the needed geometrical information. */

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

  if (!strncmp(fmt, "wb", 2)) {         /* Output in BinaryTerrain format */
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
    memcpy(header+28, &xllcorner, 8);       /* bth.W_ext */
    doubl = (double) (xllcorner + m*cellsize);
    memcpy(header+36, &doubl, 8);           /* bth.E_ext */
    memcpy(header+44, &yllcorner, 8);       /* bth.S_ext */
    doubl = (double) (yllcorner + n*cellsize);
    memcpy(header+52, &doubl, 8);           /* bth.N_ext */
    shorty = (short) 0;
    memcpy(header+60, &shorty, 2);          /* bth.prj_flag */
    floaty = (float) 1.0;
    memcpy(header+62, &floaty, 4);          /* bth.scale */
    strncpy(header+66, "MoT-Voellmy "VERSION, 24);
    strncpy(header+150, " s", 2);           /* Time units */
  }
  else {                                /* Output in ESRI ASCII Grid format */
    sprintf(header, "ncols        %d\nnrows        %d\nxllcorner    %f\n",
            m, n, xllcorner);
    sprintf(nodeline, "yllcorner    %f\ncellsize     %f\nNODATA_value -9999\n",
            yllcorner, cellsize);
    strcat(header, nodeline);
  }

  fclose(gfp);
  
  /* Allocate all dynamic arrays and read the z-coordinates: */
  allocate();

  read_raster(grid_fn, z0, m, n, xllcorner, yllcorner, cellsize, -9998.9, 0);
  
  update_surface(z0); 
  
}

/***************************/
/* End of read_grid_file() */
/***************************/


/****************/
/*              */
/*  allocate()  */
/*              */
/****************/

/* Allocates all the two- and three-dimensional arrays that are not private
   to a parallel thread. */

void allocate(void)

{
  z0    = allocate2(m, n);
  dx    = allocate2(m, n);
  dy    = allocate2(m, n);
  dA    = allocate2(m, n);
  gx    = allocate2(m, n);
  gy    = allocate2(m, n);
  gz0   = allocate2(m, n);
  G_xy  = allocate2(m, n);
  kxx   = allocate2(m, n);
  kyy   = allocate2(m, n);
  kxy   = allocate2(m, n);
  h0_m  = allocate2(m, n);
  mu_m  = allocate2(m, n);
  k_m   = allocate2(m, n);
  nD    = allocate2(m, n);
  hits  = allocate2(m, n);

  if (!strncmp(fmt, "wb", 2))           /* Only needed for BinaryTerrain */
    data  = (float*) malloc(m*n * sizeof(float));

  if (eromod > 0) {                     /* RAMMS, IsJo */
    b0 = allocate2(m, n);
    if (eromod > 1)                     /* IsJo */
      tauc_m = allocate2(m, n);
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

/* Frees all the dynamically allocated arrays that were allocated outside
   parallel sections. */

void deallocate(void)

{
  if (eromod > 0) {
    if (eromod > 1)                     /* IsJo */
      deallocate2(tauc_m, m);
    deallocate2(b0, m);
  }

  if (!strncmp(fmt, "wb", 2))           /* Only needed for BinaryTerrain */
    free(data);

  deallocate2(hits, m);
  deallocate2(nD, m);
  deallocate2(k_m, m);
  deallocate2(mu_m, m);
  deallocate2(h0_m, m);
  deallocate2(kxy, m);
  deallocate2(kyy, m);
  deallocate2(kxx, m);
  deallocate2(G_xy, m);
  deallocate2(gz0, m);
  deallocate2(gy, m);
  deallocate2(gx, m);
  deallocate2(dA, m);
  deallocate2(dy, m);
  deallocate2(dx, m);
  deallocate2(z0, m);
}

/*************************/
/*  End of deallocate()  */
/*************************/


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
    p[i] = (double*) calloc(n, sizeof(double));

  return p;
}

/***************************/
/*  End of allocate2(...)  */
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
      p[i][j] = (double*) calloc(k, sizeof(double));
  }

  return p;
}

/***************************/
/*  End of allocate3(...)  */
/***************************/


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


/********************/
/*                  */
/* read_raster(...) */
/*                  */
/********************/

int read_raster(char *raster_fn, double** X, int m, int n, double xll,
                double yll, double cs, double min_val, int pass) 
{
  FILE   *ifp;
  char   a[10], b[10];                  /* Check xllcorner or xllcenter? */
  int    mr, nr, i, j, lest;
  double xll_read, yll_read, cs_read, nan, fval;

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

  /* Read data one by one. */
  for (j = n-1; j >= 0; j--) {
    for (i = 0; i < m; i++) {
      lest = fscanf(ifp, "%lf", &fval);
      if (lest == 0) {
        printf("   Error reading data from file %s at (%d,%d). STOP!\n\n",
               raster_fn, i, j);
        exit(24);
      }
      if (fval >= min_val)
        X[i][j] = fval;
      else {
        printf("   read_raster:  Reading %s.\n", raster_fn);
        printf("                 Value at (%d,%d) is %.5f < %.5f. STOP!\n",
               i, j, fval, min_val);
        exit(-1);
      }
    }
  }
  fclose(ifp);
  return 0;
}

/***************************/
/* End of read_raster(...) */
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

/* Reads the initialization file(s) containing all the start values.

   m, n:        Number of cells in W-E and S-N direction
   xllc, yllc:  Coordinates of SW corner of grid
   cs:          Cell size of the raster in m                        */

void read_init_file(int m, int n, double xllc, double yllc, double cs)

{
  int    i, j, ec;
  double cs2 = SQ(cs), g_inv = 1.0 / g;


  /* Release area and release depth (compulsory file) */
  ec = read_raster(h_fn, h0_m, m, n, xllc, yllc, cs, 0.0, 1);
  if (ec == 1) {
    printf("   read_init_file:  No file for release depth. STOP!\n");
    exit(22);
  }

  /* Initial velocities in x and y-direction (assume 0 if file not present). */
  /* ec =  read_raster(u_fn, u, m, n, xllc, yllc, cs, -9999, 1);
  if (ec > 0)
    printf("   read_init_file:  Could not read initial u velocity.\n");
  else if (ec < 0) {
    printf("   read_init_file:  Value out of bound in %s. STOP!\n", u_fn);
    exit(-1);
  }
  ec += read_raster(v_fn, v, m, n, xllc, yllc, cs, -9999, 1);
  if (ec > 0)
    printf("   read_init_file:  Could not read initial v velocity.\n");
  else if (ec < 0) {
    printf("   read_init_file:  Value out of bound in %s. STOP!\n", v_fn);
    exit(-1);
  } */

  /* Erodible snow depth and erodibility */
  if (eromod > 0) {
    ec = read_raster(b_fn, b0, m, n, xllc, yllc, cs, 0.0, 1);
    if (ec == 1) {
      printf("   read_init_file:  No file for erodible snow depth. STOP!\n");
      exit(23);
    }
    else if (ec < 0) {
      printf("   read_init_file:  Value out of bound in %s. STOP!\n", b_fn);
      exit(-1);
    }
    for (i = 0; i < m; i++)             /* No erodible snow in release area */
      for (j = 0; j < n; j++)
        if (h0_m[i][j] > 0.0)
          b0[i][j] = 0.0;
  }

  if (eromod == 2) {                    /* IsJo erosion model */
    ec = read_raster(tauc_fn, tauc_m, m, n, xllc, yllc, cs, 0.0, 1);
    if (ec == 1) {
      printf("   read_init_file:  No file for bed shear strength. STOP!\n");
      exit(24);
    }
    else if (ec < 0) {
      printf("   read_init_file:  Value out of bound in %s. STOP!\n", tauc_fn);
      exit(-1);
    }
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        tauc_m[i][j] /= rho;             /* Scale tau_c by flow density */

  }

  /* Embed the release area in the snowcover if avalanche starts from rest: */
  if (eromod == 0) {                  /* Subtract h0 from z0 */
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        z0[i][j] -= (h0_m[i][j] * gz0[i][j] * g_inv);
  }
  else {                              /* Add b0 to z0, subtract h0 */
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        z0[i][j] += ((b0[i][j] - h0_m[i][j]) * gz0[i][j] * g_inv);
  }
  update_surface(z0);                 /* Compute new slope/curvature */

  /* Friction parameters */
  if (!strcmp(params, "variable")) {
    ec = read_raster(mu_fn, mu_m, m, n, xllc, yllc, cs, 0.0, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file for mu. STOP!\n");
      exit(25);
    }
    else if (ec < 0) {
      printf("   read_init_file:  Out-of-bound value in %s. STOP!\n", mu_fn);
      exit(-1);
    }
    ec += read_raster(k_fn, k_m, m, n, xllc, yllc, cs, 0.0, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file for k. STOP!\n");
      exit(25);
    }
    else if (ec < 0) {
      printf("   read_init_file:  Out-of-bound value in %s. STOP!\n", k_fn);
      exit(-1);
    }
  }
  else {
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++) {
        mu_m[i][j] = mu_gm;
        k_m[i][j] = k_gm;
      }
  }
  
  /* Forest parameter tree density times diameter
     Note that the input file refers to horizontally projected area. */
  if (forest == 1) {
    ec = read_raster(nD_fn, nD, m, n, xllc, yllc, cs, 0.0, 1);
    if (ec > 0) {
      printf("   read_init_file:  Missing file for nD. STOP!\n");
      exit(26);
    }
    else if (ec < 0) {
      printf("   read_init_file:  Out-of-bound value in %s. STOP!\n", nD_fn);
      exit(-1);
    }
    for (i = 0; i < m; i++)
      for (j = 0; j < n; j++)
        nD[i][j] *= (cs2 / dA[i][j]);
  }
      
  /* Impenetrable areas */
  /* Not implemented yet! */

  printf("   read_init_file:  Finished.\n");
}

/***************************/
/* End of read_init_file() */
/***************************/


/******************/
/*                */
/*  voellmy(...)  */
/*                */
/******************/

/* Computational core of MoT-Voellmy, modified such that all information is
   passed from main() to voellmy() and from voellmy() to main() as variables.
   voellmy() thus does not need to read input files, compute geometrical
   quantities like slope and curvature or write output files. */


int voellmy(double **h0, double **mu0, double **k0, double **b0,
            double **tau_c, double **h_max, double mu_g, double k_g)

{
  /* Declare variables that must be private to each instance of voellmy(): */

  int    i, j, p, q, di, dj;
  int    i_min, i_max, j_min, j_max;    /* Boundaries of active grid domain */
  int    n_step = 0;
  int    repeat_flag;
  double **gz;                          /* Effective gravity normal to bed */
  double press, aux, auy;               /* Auxiliary quantities */
  double dAx, dAy, dAd;                 /* Area fluxes to neighboring cells */
  double qhx, qhy, qhd;                 /* Mass flows between cells */
  double qxx, qxy, qxd, qyx, qyy, qyd;  /* Momentum fluxes to neighbor cells */
  double **h, **b;                      /* Flow height, erodible snow cover */
  double **u, **v, **s;                 /* Velocity components, speed */
  double ***f_old, ***f_new;            /* Old and new conserved fields */
  double ***src;                        /* Area-integrated source terms */
  double t;                             /* Simulated time (s) */
  double dt;                            /* Time step (s) */
  double cfl = 0.7;                     /* Courant-Friedrichs-Levy number */
  double mom_tot;                       /* Approx. total avalanche momentum */
  double mov_vol;                       /* Total volume in motion */

  printf("   Thread %d started voellmy().\n", omp_get_thread_num());

  /* Allocate arrays that must be private to each instance of voellmy(): */
  
  gz    = allocate2(m, n);
  h     = allocate2(m, n);
  s     = allocate2(m, n);
  u     = allocate2(m, n);
  v     = allocate2(m, n);
  f_old = allocate3(m, n, 3);
  f_new = allocate3(m, n, 3);
  src   = allocate3(m, n, 3);
  if (eromod > 0) {
    b = allocate2(m, n);
  }

  /* Initialize the simulation */
  
  t = 0.0;
  i_min = j_min = 0;
  i_max = m;                    /* m x n nodes, (m-1) x (n-1) cells! */
  j_max = n;

  /* Initialize the field variables: */
  mov_vol = 0.0;
  for (i = 0; i < m; i++) {

    /* h is equal to h0, so use memcpy for speed. gz will be modified for
       centripetal acceleration later on. */
    memcpy(h[i], h0[i], n*sizeof(double));
    memcpy(gz[i], gz0[i], n*sizeof(double));

    for (j = 0; j < n; j++) {
      f_new[i][j][0] = h[i][j] * dA[i][j];
      f_new[i][j][1] = f_new[i][j][0] * u[i][j];
      f_new[i][j][2] = f_new[i][j][0] * v[i][j];
      mov_vol += f_new[i][j][0];
      /* Initialize erosion rate to 0 here so that it need not be computed
         again in each timestep when running without erosion. */
      src[i][j][0] = 0.0;
      /* For generality, also compute the speed from u, v: */
      s[i][j] = sqrt(SQ(u[i][j]) + SQ(v[i][j]) + G_xy[i][j]*u[i][j]*v[i][j]);
    }
    if (eromod > 0) {
      memcpy(b[i], b0[i], n*sizeof(double));
    }
  }


  /* Time loop: */

  while (t < t_max) {

    /* printf("   main:  Step %5d,  t = %8.4f s,  %.0f m^3,  [%d,%d]x[%d,%d]\n",
           n_step, t, mov_vol, i_min, i_max, j_min, j_max); */

    if (curve == 0)                     /* Without curvature effects */
      for (i = i_min; i < i_max; i++)
        for (j = j_min; j < j_max; j++)
          memcpy(f_old[i][j], f_new[i][j], 3*sizeof(double));
          /* NB. f_old is needed in case the timestep needs to be repeated. */

    else if (curve == 1)                /* with curvature effcts */
      for (i = i_min; i < i_max; i++)
        for (j = j_min; j < j_max; j++) {
          /* NB. f_old is needed in case the timestep needs to be repeated. */
          memcpy(f_old[i][j], f_new[i][j], 3*sizeof(double));

          /* Normal force corrected for curvature effects */
          gz[i][j] = gz0[i][j] + 2.0*u[i][j]*v[i][j]*kxy[i][j]
                     + SQ(u[i][j])*kxx[i][j] + SQ(v[i][j])*kyy[i][j];
        }
    /*printf("v1\n");*/

    if ((dt = find_dt(h, u, v, gz, cfl, i_min, i_max, j_min, j_max)) < dt_min)
      return(-1);                            /* Leave time loop to shut down. */
    /*printf("v2\n");*/

    src = source_terms(src, f_old, h, u, v, s, gz, tau_c, mu0, k0,
                       mu_g, k_g, i_min, i_max, j_min, j_max);
    /*printf("v3\n");*/

    for (i = i_min; i < i_max; i++) {

      if (repeat_flag == 1) {
        /* printf("."); */  
        for (p = i_min; p < i_max; p++) /* Restore old field values */
          for (q = j_min; q < j_max; q++)
            memcpy(f_new[p][q], f_old[p][q], 3*sizeof(double));
        repeat_flag = 0;                /* Start i-loop again with reduced   */
        i = i_min - 1;                  /* timestep and f_new reset to f_old */
        dt *= 0.8;                      /* by resetting i and `continue'.    */
        if (dt < dt_min) {
          repeat_flag = -1;             /* Signals failure by setting flag. */
          break;                        /* Break out of i-loop; flag triggers */
                                        /* break statement below i-loop. */
        }
        continue;                       /* Start the i-loop over again; i is */
                                        /* incremented from i_min-1 to i_min */
      }
      /*printf("v4  %d\n", i);*/

      for (j = j_min; j < j_max; j++) {

        /* Quantities used in all field components: */
        di = (u[i][j] >= 0.0 ? 1 : -1);
        dj = (v[i][j] >= 0.0 ? 1 : -1);
        aux = abs(u[i][j]) * dt;
        auy = abs(v[i][j]) * dt;
        dAx = aux * (dy[i][j] - auy);
        dAy = auy * (dx[i][j] - aux);
        dAd = aux * auy;

        /* Bed depth limits erosion, flow depth limits deposition: */
        if (eromod > 0 && src[i][j][0] > 0.0) {     /* Erosion */
          /* Check erosion rate limit: */
          src[i][j][0] = MIN( src[i][j][0], b[i][j]*dA[i][j]/(rrb*dt) );
          /* Update erosion reservoir: */
          b[i][j] -= src[i][j][0] * rrb * dt / dA[i][j];
        }
        else src[i][j][0] = 0.0;

        /* Mass fluxes: */
        qhx = h[i][j] * dAx;
        qhy = h[i][j] * dAy;
        qhd = h[i][j] * dAd;

        /* Momentum fluxes: */
        qxx = qhx * u[i][j];
        qxy = qhy * u[i][j];
        qxd = qhd * u[i][j];
        qyx = qhx * v[i][j];
        qyy = qhy * v[i][j];
        qyd = qhd * v[i][j];

        /* Pressure force exerted by cell (i,j): */
        press = 0.25 * kp * gz[i][j] * SQ(h[i][j]) * dt;
        /* This is corrected from earlier versions. The factor 0.25 arises
           from pressure averaging over the height (0.5) and from extrapolating
           the pressure to the cell interface (0.5). */

        f_new[i][j][0] -= (qhx + qhy + qhd - src[i][j][0]*dt); 
        f_new[i][j][1] -= (qxx + qxy + qxd - src[i][j][1]*dt);
        f_new[i][j][2] -= (qyx + qyy + qyd - src[i][j][2]*dt);

        if (i+di >= 0 && i+di < m) {
          f_new[i+di][j][0] += qhx;
          f_new[i+di][j][1] += qxx;
          f_new[i+di][j][2] += qyx;
        }
        if (j+dj >= 0 && j+dj < n) {
          f_new[i][j+dj][0] += qhy;
          f_new[i][j+dj][1] += qxy;
          f_new[i][j+dj][2] += qyy;
        }
        if (i+di >= 0 && i+di < m && j+dj >= 0 && j+dj < n) {
          f_new[i+di][j+dj][0] += qhd;
          f_new[i+di][j+dj][1] += qxd;
          f_new[i+di][j+dj][2] += qyd;
        }

        /* Test for negative flow heights: */
        if (f_new[i][j][0] < 0.0) {
          repeat_flag = 1;
          break;                        /* Break out of j-loop, start next */
        }                               /* iteration of i-loop. */

        /* Now apply the pressure gradient: */
        if (i < m-1 && h[i+1][j] > 0.0) {   /* Pressure to E */
          aux = dy[i+1][j] * press;
          f_new[i+1][j][1] += aux; 
          f_new[i][j][1] -= aux;
        }
        if (i > 0 && h[i-1][j] > 0.0) {     /* Pressure to W */
          aux = dy[i][j] * press;
          f_new[i-1][j][1] -= aux;
          f_new[i][j][1] += aux;
        }
        if (j < n-1 && h[i][j+1] > 0.0) {   /* Pressure to N */
          auy = dx[i][j+1] * press;
          f_new[i][j+1][2] += auy;
          f_new[i][j][2] -= auy;
        }
        if (j > 0 && h[i][j-1] > 0.0 ) {    /* Pressure to S */
          auy = dx[i][j] * press;
          f_new[i][j-1][2] -= auy;
          f_new[i][j][2] += auy;
        }
      /*printf("v5  %d\n", i);*/
      }
    /*printf("v6\n");*/
    }

    if (repeat_flag == -1) break;       /* Break out of time loop. */

    /* If the momentum vector in a cell reverses direction, arrest
       the cell unless the new direction is downhill: */
    for (i = i_min; i < i_max; i++)
      for (j = j_min; j < j_max; j++)
        if (f_old[i][j][1]*f_new[i][j][1]
                  + f_old[i][j][2]*f_new[i][j][2] < 0.0
            && f_new[i][j][1]*gx[i][j] + f_new[i][j][2]*gy[i][j] < 0.0) {
          f_new[i][j][1] = 0.0;
          f_new[i][j][2] = 0.0;
        }
    /*printf("v7\n");*/
    
    /* Update boundaries and test if avalanche still moves: */
    primivar(f_new, h, u, v, s, i_min, i_max, j_min, j_max);
    mom_tot = update_boundaries(f_new, h, h_max, s, mov_vol,
                                i_min, i_max, j_min, j_max);
    if (mom_tot < mom_thr && n_step > 10)
      break;                            /* Break out of time loop. */
    /*printf("v8\n");*/

    /* Update time: */
    t += dt;
    n_step++;
  }
  /*printf("v9\n");*/

  /* End of time loop */


  /* Deallocate arrays that must be private to each instance of voellmy(): */
  
  if (eromod > 0) deallocate2(b, m);
  deallocate3(src, m, n);
  deallocate3(f_new, m, n);
  deallocate3(f_old, m, n);
  deallocate2(v, m);
  deallocate2(u, m);
  deallocate2(s, m);
  deallocate2(h, m);
  deallocate2(gz, m);
  
  return 0;
}

/***********************/
/* End of voellmy(...) */
/***********************/


/******************/
/*                */
/*  find_dt(...)  */
/*                */
/******************/

/* The time step is computed on the basis of the maximum velocity of the
   forward "acoustic" wave. Note that source terms have the potential to
   "empty" a cell more quickly; the main routine checks for this and repeats
   a time step with reduced dt if necessary. */

double find_dt(double **h, double **u, double **v, double **gz, double cfl,
               int i_min, int i_max, int j_min, int j_max)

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

/***********************/
/* End of find_dt(...) */
/***********************/


/***********************/
/*                     */
/*  source_terms(...)  */
/*                     */
/***********************/

/* Computes source terms in the equations for the conservative fields. */

double ***source_terms(double ***src, double ***f, double **h, double **u,
                       double **v, double **s, double **gz, double **tau_c,
                       double **mu, double **k, double mu_g, double k_g,
                       int i_min, int i_max, int j_min, int j_max)

{
  int    i, j, variant;
  double speed, dir_cos, dir_sin, drag, cos_th;
  double mu_loc;                        /* Including forest effects */

  variant = 2*para + forest;            /* 0: constant, no forest
                                           1: constant, with forest
                                           2: variable, no forest
                                           3: variable, with forest */

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      speed = s[i][j];
      cos_th = SQ(cellsize) / dA[i][j];
      switch(variant) {
        case 1 :
          mu_loc = mu_g + 1.25 * cos_th * nD[i][j]*h[i][j];
          drag = (k_g + 0.5*cD*cos_th*nD[i][j]*h[i][j]) * SQ(speed) * dA[i][j];
          break;
        case 3 :
          mu_loc = mu[i][j] + 1.25 * cos_th * nD[i][j]*h[i][j];
          drag = (k[i][j] + 0.5*cD*cos_th*nD[i][j]*h[i][j])*SQ(speed)*dA[i][j];
          break;
        case 2 :
          mu_loc = mu[i][j];
          drag = k[i][j] * SQ(speed) * dA[i][j];
          break;
        case 0 :
          mu_loc = mu_g;
          drag = k_g * SQ(speed) * dA[i][j];
          break;
      }

      /* Erosion term: */
      if (eromod == 1)                          /* RAMMS erosion model */
        src[i][j][0] = k_erod * speed * dA[i][j];

      else if (eromod == 2) {                   /* IsJo erosion model */
        if (speed > 0.0) {
          src[i][j][0]
          = (k[i][j]*speed - (tau_c[i][j] - mu[i][j]*gz[i][j]*h[i][j]) / speed)
            * dA[i][j];
        }
        else {
          src[i][j][0] = 0.0;
        }
      }

      /* Momentum sources (gravity and friction): */
      if (speed > 0.01) {
        dir_cos = u[i][j] / speed;
        dir_sin = v[i][j] / speed;
        src[i][j][1] = (gx[i][j] - dir_cos*mu_loc*gz[i][j]) * f[i][j][0]
                       - dir_cos * drag;
        src[i][j][2] = (gy[i][j] - dir_sin*mu_loc*gz[i][j]) * f[i][j][0]
                       - dir_sin * drag;
      }
      else {
        dir_cos = gx[i][j] / sqrt(SQ(gx[i][j]) + SQ(gy[i][j]));
        dir_sin = gy[i][j] / sqrt(SQ(gx[i][j]) + SQ(gy[i][j]));
        src[i][j][1] = (gx[i][j] > 0.0 \
            ? MAX((gx[i][j] - dir_cos*mu_loc*gz[i][j]) * f[i][j][0], 0.0) \
            : MIN((gx[i][j] - dir_cos*mu_loc*gz[i][j]) * f[i][j][0], 0.0));
        src[i][j][2] = (gy[i][j] > 0.0 \
            ? MAX((gy[i][j] - dir_sin*mu_loc*gz[i][j]) * f[i][j][0], 0.0) \
            : MIN((gy[i][j] - dir_sin*mu_loc*gz[i][j]) * f[i][j][0], 0.0));
      }
    }
  }

  return(src);
}

/****************************/
/* End of source_terms(...) */
/****************************/


/*******************/
/*                 */
/*  primivar(...)  */
/*                 */
/*******************/

/* Computes the primitive variables h, u, v from the conservative quantities
   h dA, h u dA, h v dA. Also, the speed s is computed for a non-orthogonal
   coordinate system. */

void primivar(double ***f, double **h, double **u, double **v, double **s,
              int i_min, int i_max, int j_min, int j_max)

{
  int    i, j;
  double aux1, aux2;

  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      aux1 = 1.0 / dA[i][j];
      aux2 = (f[i][j][0] > 0.0 ? 1.0 / MAX(f[i][j][0], h_min*dA[i][j]) : 0.0);
      h[i][j] = f[i][j][0] * aux1;
      u[i][j] = f[i][j][1] * aux2;
      v[i][j] = f[i][j][2] * aux2;
      s[i][j] = sqrt(SQ(u[i][j]) + SQ(v[i][j])
                     + 2.0 * G_xy[i][j] * u[i][j] * v[i][j]);
    }
  }
}

/************************/
/* End of primivar(...) */
/************************/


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

double update_boundaries(double ***f, double **h, double **h_max,
                         double **s, double mov_vol, int i_min,
                         int i_max, int j_min, int j_max)

{
  int    i, j, west = m, east = 0, south = n, north = 0;
  double mom = 0.0, speed, vol_min;

  mov_vol = 0.0;
  for (i = i_min; i < i_max; i++) {
    for (j = j_min; j < j_max; j++) {
      vol_min = h_min * dA[i][j];
      speed = s[i][j];

      /* Boundaries of active domain */
      if (f[i][j][0] > vol_min && speed > u_min) {
        west  = MIN(west, i-1);
        east  = MAX(east, i+1);
        south = MIN(south, j-1);
        north = MAX(north, j+1);
        mov_vol += f[i][j][0];
      }

      /* Update field of maximum flow depth and total momentum */
      h_max[i][j]   = MAX(h_max[i][j], h[i][j]);
      mom += speed * dA[i][j];
   }
  }

  i_min = MAX(0, west);
  i_max = MIN(m, east+1);             /* m x n nodes, (m-1) x (n-1) cells */
  j_min = MAX(0, south);
  j_max = MIN(n, north+1);

  return(mom);
}

/*********************************/
/* End of update_boundaries(...) */
/*********************************/


/*******************/
/*                 */
/*  writeout(...)  */
/*                 */
/*******************/

/* Function for writing a 2D array to a file, either in BinaryTerrain 1.3
   or ESRI ASCII Grid format. */

void writeout(double **F, char* suffix, char* fmt, int imin, int imax,
              int jmin, int jmax, char* header, char* descr)

{
  char   fn[267], wb[3], ext[5], *addr;
  char   line[256];
  int    i, j, l;
  double eastend, northend;
  time_t now;                           /* Date and time of run */

  strncpy(wb, "wb", 3);
  strcpy(fn, out_fn);
  strcat(fn, suffix);
  if (!strncmp(fmt, wb, 2)) {           /* BinaryTerrain format */
    strncpy(ext, ".bt", 4);
    strncat(fn, ext, 4);
  }
  else {                                /* ESRI ASCII Grid format */
    strncpy(ext, ".asc", 5);
    strncat(fn, ext, 5);
  }
  if ((ofp = fopen(fn, fmt)) == NULL) {
    printf("   Failed to open output file %s. STOP!\n\n", fn);
    exit(64);
  }

  /* westend  = xllcorner + imin * cellsize; */
  eastend  = xllcorner + m * cellsize;
  /* southend = yllcorner + jmin * cellsize; */
  northend = yllcorner + n * cellsize;
  
  /* Prepare the header and write the data */
  
  if (!strncmp(fmt, "wb", 2)) {         /* BinaryTerrain format */
    /* memcpy(header+146, &tempus, sizeof(float)); */
    memcpy(header+10, &m, 4);               /* bth.xdim */
    memcpy(header+14, &n, 4);               /* bth.ydim */
    memcpy(header+28, &xllcorner, 8);       /* bth.W_ext */
    memcpy(header+36, &eastend, 8);         /* bth.E_ext */
    memcpy(header+44, &yllcorner, 8);       /* bth.S_ext */
    memcpy(header+52, &northend, 8);        /* bth.N_ext */
    now = time(NULL);
    strftime(header+90, 24, "%Y-%m-%d %H:%M:%S", localtime(&now));
    strncpy(header+114, descr, 32);
    /* Catch file names w/out '/'! */
    addr = strrchr(fn, '/');
    strncpy(header+152, (addr == NULL ? fn : addr+1), 104);
	
    fwrite(header, 1, 256, ofp); 
    for (i = imin, l = 0; i < imax; i++)
      for (j = jmin; j < jmax; j++, l++)
        *(data+l) = (float) F[i][j];
    fwrite(data, sizeof(float), (imax-imin)*(jmax-jmin), ofp);
  }
  else {                              /* ESRI ASCII Grid format */
    sprintf(header, "ncols        %d\nnrows        %d\nxllcorner    %.1f\n",
            m, n, xllcorner);
    sprintf(line, "yllcorner    %.1f\ncellsize     %.2f\n",
            yllcorner, cellsize);
    strncat(header, line, 256);
    sprintf(line, "NODATA_value -9999\n");
    strncat(header, line, 20);
	
    fprintf(ofp, "%s", header);
    for (j = jmax-1; j >= jmin; j--) {
      for (i = imin; i < imax-1; i++) 
        fprintf(ofp, "%.3f ", F[i][j]);
      fprintf(ofp, "%.3f\n", F[imax-1][j]);
    }
  }

  fclose(ofp);
}

/*********************/
/* End of writeout() */
/*********************/

