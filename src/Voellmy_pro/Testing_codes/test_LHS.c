#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <math.h>
#include <float.h>
#include <time.h>
#include <unistd.h>
#include <locale.h>
#define WINDOWS
/* #define LINUX */

#ifdef WINDOWS
  #define _CRT_RAND_S       /* Must be defined before including stdlib.h! */
  #include <limits.h>
#endif
#ifdef LINUX
  #include <sys/random.h>   /* Kernel-based seeding of drand48() in Linux */
#endif
#include <stdlib.h>


struct CPDFinfo {
  char   fn[256];               /* Name of the file containing table */
  char   type[80];              /* Type of PDF implemented in table */
  double mean;                  /* Mean              */
  double low;                   /* Low  value of PDF */
  double high;                  /* High              */
  double stddev;                /* Standard deviation of PDF */
  char   interval[12];          /* "uniform" or "non-uniform" table intervals */
  int    elem;                  /* Number of entries in table */
};

unsigned short seed16v[3];
int    *FisherYatesShuffle(int *, int);
double **open_table(char *table_fn, struct CPDFinfo *);
double search_table(double, double **, int, int);
double **allocate2(int, int);


/***************/
/*             */
/*  main(...)  */
/*             */
/***************/

int main(int argc, char *argv[])

{
  FILE   *ofp;
  char out_fn[256];
  int    i, j, k, nMC = 10000;
  int    mode[4], len[4], *perm;

  /* All permutations of 4 objects {0, 1, 2, 3}: */
  int all_perms[24][4]
        = { {0, 1, 2, 3}, {0, 1, 3, 2}, {0, 2, 1, 3}, {0, 2, 3, 1},
            {0, 3, 1, 2}, {0, 3, 2, 1}, {1, 0, 2, 3}, {1, 0, 3, 2},
            {1, 2, 0, 3}, {1, 2, 3, 0}, {1, 3, 0, 2}, {1, 3, 2, 0},
            {2, 0, 1, 3}, {2, 0, 3, 1}, {2, 1, 0, 3}, {2, 1, 3, 0},
            {2, 3, 0, 1}, {2, 3, 1, 0}, {3, 0, 1, 2}, {3, 0, 2, 1},
            {3, 1, 0, 2}, {3, 1, 2, 0}, {3, 2, 0, 1}, {3, 2, 1, 0} };
  double **table[4], **samples, P, r;

  struct CPDFinfo cpdf_header[4]; /* Need CPDFs for 4 stochastic variables */

  #ifdef WINDOWS
    unsigned int    number;         /* Used for pseudo-random number */
    errno_t         err;            /* generator in Windows */
  #endif

  /* Get the command line parameters: */
  sscanf(argv[1], "%d", &nMC);
  sscanf(argv[2], "%s", out_fn);
  
  /* Initialize the PRNG drand48() with a seed using a system call: */
  #ifdef LINUX
    for (int l = 0; l < 3; l++)       /* Seed the drand48() PRNG by using */
      getrandom(&seed16v[l], sizeof(short), '\0');/* a Linux system call. */
    seed48(seed16v);
  #endif

  /* Table spacing: 0 – uniform, 1 – non-uniform */
  mode[0] = mode[1] = mode[2] = mode[3] = 0;
  
  /* Read the tables with CPDFs. */
  table[0]
    = open_table("/home/di/Dropbox/Modeller/Voellmy_pro/CPDF_uniform.txt",
                 &cpdf_header[0]);
  /* printf("   Table 0 read.\n"); */
  table[1]
    = open_table("/home/di/Dropbox/Modeller/Voellmy_pro/CPDF_triangular.txt",
                 &cpdf_header[1]);
  /* printf("   Table 1 read.\n"); */
  table[2]
    = open_table("/home/di/Dropbox/Modeller/Voellmy_pro/CPDF_triangular.txt",
                 &cpdf_header[2]);
  /* printf("   Table 2 read.\n"); */
  table[3]
    = open_table("/home/di/Dropbox/Modeller/Voellmy_pro/CPDF_uniform.txt",
                 &cpdf_header[3]);
  /* printf("   Table 3 read.\n"); */
 
  /* Get the properties of the tables. */
  for (k = 0; k < 4; k++) {
    if (!strncmp(cpdf_header[k].interval, "non-uni", 7))
      mode[k] = 1;
    len[k] = cpdf_header[k].elem;
  }
  
  /* Adjust the number of Monte Carlo trials: */
  nMC = 24 * (int) ceil(nMC / 24.0);
  printf("   Number of MC trials adjusted to %d.\n", nMC);
  
  /* Create a 2D array with random quadruples in LHS sampling: */
  ofp = fopen(out_fn, "w");
  samples = allocate2(nMC, 4);
  
  for (i = 0; i < 24; i++) {
    /* Specify the permutation */
    perm = &(all_perms[i][0]);
    
    for (j = 0; j < nMC/24; j++) {
      for (k = 0; k < 4; k++) {
        /* Draw 4 random numbers in [0,1] and transform them to LHS cells */
        #ifdef LINUX
          r = drand48();
        #endif
        #ifdef WINDOWS
          rand_s(&number);
          r = (double) number / ((double) UINT_MAX + 1.0);
        #endif
        P = 0.25 * (perm[k] + r);
        /* Find the parameter value from P using the correct table */
        samples[i*nMC/24+j][k] = search_table(P, table[k], len[k], mode[k]);
      }
      fprintf(ofp, "%5.3f  %5.3f  %5.3f  %5.3f\n",
              samples[i*nMC/24+j][0], samples[i*nMC/24+j][1],
              samples[i*nMC/24+j][2], samples[i*nMC/24+j][3]);
    }
  }
  fclose(ofp);
  
  return 0;
}

/*****************/
/* End of main() */
/*****************/


/**************************/
/*                        */
/*  FisherYatesShuffle()  */
/*                        */
/**************************/

/* https://www.programmingalgorithms.com/algorithm/fisher%E2%80%93yates-shuffle?lang=C */

/* Example
								
   int data[] = { 486, 87, 522, 111, 894, 371, 1, 39 };
   int* retVal = FisherYatesShuffle(data, 8);
   --->						
   retVal: { 87, 111, 1, 894, 522, 486, 39, 371 } */

int* FisherYatesShuffle(int* data, int count)

{
  int* retVal = (int*)malloc(sizeof(int) * count);
  int* ind = (int*)malloc(sizeof(int) * count);
  int index, i;

  for (i = 0; i < count; ++i)
    ind[i] = 0;

  for (i = 0; i < count; ++i) {     /* Assume count < MAX_RD_NUMBER ! */
    do {
      index = rand() % count;       /* Get integer in range [0, count[ */
    } while (ind[index] != 0);      /* Has this index already been hit? */

    ind[index] = 1;                 /* Found unoccupied slot, mark it. */
    retVal[i] = *(data + index);    /* Fill the permuted array. */
  }

  return retVal; 
}

/*******************************/
/* End of FisherYatesShuffle() */
/*******************************/


/******************/
/*                */
/*  open_table()  */
/*                */
/******************/

double **open_table(char *table_fn, struct CPDFinfo *props)

{
  FILE   *tp;
  int    i = 0, lest = 0;
  double **table;
  
  tp = fopen(table_fn, "r");
  if (tp == NULL) {
    printf("\n   open_table:  Could not open table\n   %s\n   STOP!\n\n",
           table_fn);
    exit(16);
  }
  
  lest += fscanf(tp, "# File: %s\n", props->fn);
  lest += fscanf(tp, "# PDF type: %s\n", props->type);
  lest += fscanf(tp, "# Mean: %lf\n", &props->mean);
  lest += fscanf(tp, "# Lower limit: %lf\n", &props->low);
  lest += fscanf(tp, "# Upper limit: %lf\n", &props->high);
  lest += fscanf(tp, "# Standard deviation: %lf\n", &props->stddev);
  lest += fscanf(tp, "# CDF interval: %s\n", props->interval);
  lest += fscanf(tp, "# Number of entries: %d\n", &props->elem);
  
  if (lest < 8) {
    printf("\n   open_table:  Header of the CPDF table file\n");
    printf("       %s\n", table_fn);
    printf("     is incorrectly formatted. Read %d items.\n\n", lest);
    exit(17);
  }
  
  /* Allocate the table: */
  table = allocate2(props->elem, 2);
  
  /* Fill the table and check for over-/underflow: */
  i = 0;
  while (fscanf(tp, "%lf %lf\n", &(table[i][0]), &(table[i][1])) == 2
         && i < props->elem)
    i++;
  if (feof(tp) && i < props->elem) {
    printf("\n   open_table:  Data section of CPDF table\n");
    printf("       %s\n", table_fn);
    printf("       contains too few lines or is incorrectly formatted.\n\n");
    exit(18);
  }
  if (!feof(tp) && i >= props->elem) {
    printf("\n   open_table:  Table\n");
    printf("       %s\n", table_fn);
    printf("     contains too much data!\n\n");
    exit(19);
  }
  fclose(tp);
  
  /* Return a pointer to the table. The caller must infer its dimensions
     from the struct props. */

  return table;
}

/***********************/
/* End of open_table() */
/***********************/


/*********************/
/*                   */
/*  saearch_table()  */
/*                   */
/*********************/

double search_table(double P, double **tab, int nmax, int mod)

{
  int    il, ir;
  double intv, pos, w;
  
  if (mod == 1) {
    printf("   search_table:  Not ready to handle this case yet...\n");
    exit(1);
  }
  else {
    intv = 1.0 / (nmax-1);
    pos = P / intv;
    il = (int) floor(pos);
    ir = (int) ceil(pos);
    w = ceil(pos) - pos;
  }
  
  return w * tab[il][1] + (1.0-w) * tab[ir][1];
}

/*************************/
/* End of search_table() */
/*************************/


/*****************/
/*               */
/*  allocate2()  */
/*               */
/*****************/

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

/************************/
/*  End of allocate2()  */
/************************/

