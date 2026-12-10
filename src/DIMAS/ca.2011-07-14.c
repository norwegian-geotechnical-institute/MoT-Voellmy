// #define GLUT_DISABLE_ATEXIT_HACK
// #include <windows.h>
// #include <windows.h>
#include <time.h>
// #include <GL/glut.h>

#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#define PI          3.141592654
#define SQ(a)       ((a) * (a))
#define MAX(a,b)    ((a) > (b) ? (a) : (b))
#define MIN(a,b)    ((a) < (b) ? (a) : (b))

// int screen_width  = 720;
// int screen_height = 480;
// int pozycjaMyszyX, pozycjaMyszyY;
// int up;
// int tlo = 0;
// int size = 5;
// int siatka = 2;
// double kameraX, kameraZ, kameraPredkosc, kameraKat, kameraPredkoscObrotu;

int start = 0;
double teren[1001][1001][30];
int szer, dl;
double speed = 0.0;
double zmin =  9999;
double zmax = -9999;
//int poz = -7;           // inclined planes&parabolic surface
int poz = -320;           // Ryggfonn

int startx = 0;
int starty = 0;           // Starting points 
int rr = 0;               // iteration counter

/////////////////////////////////////calculation variables//////////////////////

double mi = 0.5;           // Coulomb friction coeff.
double ksi = 800.0;        // Voellmy's friction coeff.
double vxmax = 0.0;        // max(vx), max(vy) and max(v) for adaptive timesteps
double vymax = 0.0;
double vmax = 0.0;
double vmin = 0.0;
double dt, dtx, dty;       // timesteps [sec]
double t = 0.0;
double tmax =  30.0;       // maximum simulation time
double dx = 5.0;           // cell length [m]
double dy = 5.0;           // cell width [m]
double dxmin = 0.0;        // min(dx), min(dy), min(dxy) for adaptive timesteps
double dymin = 0.0;
double dxy;
double g  = 10.0;          // gravitational acceleration
double ro = 150.0;         // snow density [kg/m3]
char   out_fn[256];        // path name of output file


void Zmaxmin(void);        // Determine extrema of topography
void slopes(void);         // Compute slope angles, cell sizes, gravity comps.
void initialmass(void);
void prediction(void);
void timer(void);

//******************************************************************************


void Zmaxmin()
{
  int i, j;

  for (i = 0; i < szer; i++)
    for (j = 0; j < dl; j++) {
      // layer [0] for terrain display calculations
      if (teren[i][j][0] < zmin) zmin = teren[i][j][0];
      if (teren[i][j][0] > zmax) zmax = teren[i][j][0];
    }
}


//******************************************************************************

 
void slopes() 
{
  int i, j;
  double aux;

  dx = dy = 5.0;
  g = 10.0;

  for (i = 1; i < szer-1; i++) {             // szer is grid width
    for (j = 1; j < dl-1; j++) {             // dl is grid length
      // dH/dx
      teren[i][j][15] = (teren[i][j-1][3] - teren[i][j+1][3]) / (2.0*dx);
      // alpha(x) angle in x direction in radians
      teren[i][j][10] = atan(teren[i][j][15]);
      // ds(x)
      teren[i][j][14] = dx / cos(teren[i][j][10]);

      // dH/dy
      teren[i][j][29] = (teren[i-1][j][3] - teren[i+1][j][3]) / (2.0*dy);
      // alpha(y) angle in y direction in radians
      teren[i][j][20] = atan(teren[i][j][29]);
      // ds(y)
      teren[i][j][22] = dy / cos(teren[i][j][20]);

      // g component in z direction  
      aux = sqrt(1.0 + SQ(teren[i][j][15]) + SQ(teren[i][j][29]));
      teren[i][j][2] = g / aux;
      teren[i][j][18] = aux * dx * dy;                    // area of cell

      // g components in x,y direction
      teren[i][j][26] = g * sin(teren[i][j][10]);
      teren[i][j][27] = g * sin(teren[i][j][20]);
    }             // end j
  }               // end i

  for (j = 1; j < dl-1; j++) {
    teren[0][j][15] = (teren[0][j-1][3] - teren[0][j+1][3]) / (2.0*dx);
    teren[szer-1][j][15] = (teren[szer-1][j-1][3] - teren[szer-1][j+1][3])
                           / (2.0*dx);
    teren[0][j][10] = atan(teren[0][j][15]);
    teren[szer-1][j][10] = atan(teren[szer-1][j][15]);
    teren[0][j][14] = dx / cos(teren[0][j][10]);
    teren[szer-1][j][14] = dx / cos(teren[szer-1][j][10]);
    teren[0][j][29] = teren[1][j][29];
    teren[szer-1][j][29] = teren[szer-2][j][20];
    teren[0][j][20] = teren[1][j][29];
    teren[szer-1][j][20] = teren[szer-2][j][20];
    teren[0][j][22] = teren[1][j][22];
    teren[szer-1][j][22] = teren[szer-2][j][22];

    aux = sqrt(1.0 + SQ(teren[0][j][15]) + SQ(teren[0][j][29]));
    teren[0][j][2] = g / aux;                           // g_z
    teren[0][j][18] = aux * dx * dy;                    // area of cell
    aux = sqrt(1.0 + SQ(teren[szer-1][j][15]) + SQ(teren[szer-1][j][29]));
    teren[szer-1][j][2] = g / aux;                      // g_z
    teren[szer-1][j][18] = aux * dx * dy;               // area of cell
    teren[0][j][26] = g * sin(teren[0][j][10]);         // g_x
    teren[0][j][27] = g * sin(teren[0][j][20]);         // g_y
    teren[szer-1][j][26] = g * sin(teren[szer-1][j][10]);
    teren[szer-1][j][27] = g * sin(teren[szer-1][j][20]);
  }

  for (i = 1; i < szer-1; i++) {
    teren[i][0][15] = teren[i][1][15];
    teren[i][dl-1][15] = teren[i][dl-1][15];
    teren[i][0][10] = atan(teren[i][0][15]);
    teren[i][dl-1][10] = atan(teren[i][dl-1][15]);
    teren[i][0][14] = dx / cos(teren[i][0][10]);
    teren[i][dl-1][14] = dx / cos(teren[i][dl-1][10]);
    teren[i][0][29] = (teren[i-1][0][3] - teren[i+1][0][3]) / (2.0*dy);
    teren[i][dl-1][29] = (teren[i-1][dl-1][3] - teren[i+1][dl-2][3]) / (2.0*dy);
    teren[i][0][20] = atan(teren[i][0][29]);
    teren[i][dl-1][20] = atan(teren[i][dl-1][29]);
    teren[i][0][22] = dy / cos(teren[i][0][22]);
    teren[i][dl-1][22] = dy / cos(teren[i][dl-1][22]);

    aux = sqrt(1.0 + SQ(teren[i][0][15]) + SQ(teren[i][0][29]));
    teren[i][0][2] = g / aux;                           // g_z
    teren[i][0][18] = aux * dx * dy;                    // area of cell
    aux = sqrt(1.0 + SQ(teren[i][dl-1][15]) + SQ(teren[i][dl-1][29]));
    teren[i][dl-1][2] = g / aux;                        // g_z
    teren[i][dl-1][18] = aux * dx * dy;                 // area of cell
    teren[i][0][26] = g * sin(teren[i][0][10]);         // g_x
    teren[i][dl-1][27] = g * sin(teren[i][dl-1][20]);   // g_y
    teren[i][0][26] = g * sin(teren[i][0][10]);
    teren[i][dl-1][27] = g * sin(teren[i][dl-1][20]);
  }
  
  teren[0][0][15] = teren[0][1][15];
  teren[0][dl-1][15] = teren[0][dl-2][15];
  teren[szer-1][0][15] = teren[szer-1][1][15];
  teren[szer-1][dl-1][15] = teren[szer-1][dl-2][15];

  teren[0][0][10] = teren[0][1][10];
  teren[0][dl-1][10] = teren[0][dl-2][10];
  teren[szer-1][0][10] = teren[szer-1][1][10];
  teren[szer-1][dl-1][10] = teren[szer-1][dl-2][10];

  teren[0][0][14] = teren[0][1][14];
  teren[0][dl-1][14] = teren[0][dl-2][10];
  teren[szer-1][0][14] = teren[szer-1][1][10];
  teren[szer-1][dl-1][14] = teren[szer-1][dl-2][10];

  teren[0][0][29] = teren[1][0][29];
  teren[0][dl-1][29] = teren[1][dl-1][29];
  teren[szer-1][0][29] = teren[szer-2][0][29];
  teren[szer-1][dl-1][29] = teren[szer-2][dl-1][29];

  teren[0][0][20] = teren[1][0][20];
  teren[0][dl-1][20] = teren[1][dl-1][20];
  teren[szer-1][0][20] = teren[szer-2][0][20];
  teren[szer-1][dl-1][20] = teren[szer-2][dl-1][20];

  teren[0][0][22] = teren[1][0][22];
  teren[0][dl-1][22] = teren[1][dl-1][22];
  teren[szer-1][0][22] = teren[szer-2][0][22];
  teren[szer-1][dl-1][22] = teren[szer-2][dl-1][22];

  aux = sqrt(1.0 + SQ(teren[0][0][15]) + SQ(teren[0][0][29]));
  teren[0][0][2] = g / aux;                           // g_z
  teren[0][0][18] = aux * dx * dy;                    // area of cell
  aux = sqrt(1.0 + SQ(teren[0][dl-1][15]) + SQ(teren[0][dl-1][29]));
  teren[0][dl-1][2] = g / aux;                        // g_z
  teren[0][dl-1][18] = aux * dx * dy;                 // area of cell
  aux = sqrt(1.0 + SQ(teren[szer-1][0][15]) + SQ(teren[szer-1][0][29]));
  teren[szer-1][0][2] = g / aux;                      // g_z
  teren[szer-1][0][18] = aux * dx * dy;               // area of cell
  aux = sqrt(1.0 + SQ(teren[szer-1][dl-1][15]) + SQ(teren[szer-1][dl-1][29]));
  teren[szer-1][dl-1][2] = g / aux;                   // g_z
  teren[szer-1][dl-1][18] = aux * dx * dy;            // area of cell

  teren[0][0][26] = g * sin(teren[0][0][10]);         // g_x
  teren[0][dl-1][26] = g * sin(teren[0][dl-1][10]);
  teren[szer-1][0][26] = g * sin(teren[szer-1][0][10]);
  teren[szer-1][dl-1][26] = g * sin(teren[szer-1][dl-1][10]);

  teren[0][0][27] = g * sin(teren[0][0][20]);         // g_y
  teren[0][dl-1][27] = g * sin(teren[0][dl-1][20]);
  teren[szer-1][0][27] = g * sin(teren[szer-1][0][20]);
  teren[szer-1][dl-1][27] = g * sin(teren[szer-1][dl-1][20]);

} // end slopes


//******************************************************************************


void initialmass() 
{
  int i, j;
  double aux;
      
  for (i = 1; i < szer; i++) {              // szer is grid width            
    for (j = 1; j < dl; j++) {              // dl is grid length

      aux = teren[i][j][18] * teren[i][j][5];
      teren[i][j][23] = aux * teren[i][j][4];
      teren[i][j][24] = aux * teren[i][j][16];
      teren[i][j][25] = aux;

      // maximum x, y velocities
      vxmax = MAX(fabs(teren[i][j][4]),  vxmax);
      vymax = MAX(fabs(teren[i][j][16]), vymax);

    } //end j
  }   // end i
}     // end initialmass


//******************************************************************************


void prediction()
{ 
  int i, j, di, dj;
  double ver, hor, corner;
  double vx, vy, ov, vxs, vys;
  double aux;                           /* Holds intermediary quantities */
  // double velmax;

/*
  teren[i][j][0]       SCALED terrain height 
  teren[i][j][1]       logical value for colouring
  teren[i][j][2]       g component in z direction
  teren[i][j][3]       real terrain height
  teren[i][j][4]       temporary vx values from previous timestep
  teren[i][j][5]       temporary hf values from previous timestep
  teren[i][j][6]       hf flowheight in (i,j) cell
  teren[i][j][7]       vx (for calculating momentum h*v) in (i,j) cell
  teren[i][j][16]      temporary vy values from previous timestep
  teren[i][j][17]      vy (for calculating momentum h*v) in (i,j) cell
  teren[i][j][18]      area of cell [i][j]
  teren[i][j][19]      velocity v(xy) for cell i,j

  teren[i][j][8]       potential energy in i,j cell (terrain heights plus
                       hf:flowheights)
  teren[i][j][9]       kinetic energy for i,j cells
  teren[i][j][10]      alpha (x) slope angle in x direction 

  teren[i][j][14]      ds(x) surface/cell length in x direction
  teren[i][j][15]      dH(x) terrain heights difference in x direction
                       (i+1, i-1, 2*dx)

  teren[i][j][29]      dH(y) terrain heights difference in y direction
                       (j-1, j+i, 2*dy)
  teren[i][j][20]      alpha (y) slope angle in y direction: radians
  teren[i][j][21]      alpha (y) slope angle in y direction: degrees
  teren[i][j][22]      ds(y) surface/cell length in y direction


  teren[i][j][23]      x-momentum of cell (i,j): fh*A*vx
  teren[i][j][24]      y-momentum of cell (i,j): fh*A*vy
  teren[i][j][25]      volume of cell (i,j):     fh*A

*/

  rr++;
  //printf ("rr=%d\t t=%f\n", rr, t);

/*
  if (rr == 3)
    start = 0;
*/

 
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++) { 
        
////////////////////// constant timesteps

      dt = 0.05;  
  
////////////////////// adaptive timesteps  

      dtx = dx / (2.0*(vxmax)); 
      dty = dy / (2.0*(vymax));  
/*                                                              

      if ((vxmax == 0.0) || (vymax == 0.0))
        dt = 0.05;
      else {
        if (dtx < dty)
          dt = dtx;
        else
          dt = dty;
      }
*/

////////////////////// velocities        

      di = (teren[i][j][16] >= 0.0 ? 1 : -1);
      dj = (teren[i][j][4] >= 0.0 ? 1 : -1);
  
      vx = teren[i][j][4];
      vy = teren[i][j][16];  
 
      hor = (teren[i][j][22] - fabs(vy)*dt)*dt*fabs(vx) * teren[i][j][5];
      ver = (teren[i][j][14] - fabs(vx)*dt)*dt*fabs(vy) * teren[i][j][5];
      corner = dt * dt * fabs(vx*vy) * teren[i][j][5];
      // hor = ver = corner = 0.0;

      // old volume from previous timestep:
      ov = teren[i][j][5]  * teren[i][j][18];
      if (teren[i][j][19] < 0.01) {
        aux = 1.0 / MAX(sqrt(SQ(teren[i][j][26]) + SQ(teren[i][j][27])), 0.01);
        vxs = teren[i][j][26] * aux;
        vys = teren[i][j][27] * aux;
      }
      else {
        vxs = vx / teren[i][j][19]; 
        vys = vy / teren[i][j][19];  
      }

      /////////////////// [23], [24] and [25] are integrated values
 
      ////////////////////// flowheights

      /* if (teren[i][j][25] > 0.0)
        printf("%4d %4d  %2d %2d  %5.2f  %5.2f  %5.2f  %5.2f\n",
               i, j, di, dj, teren[i][j][25], teren[i][j+dj][25],
               teren[i+di][j][25], teren[i+di][j+dj][25]); */
      teren[i][j][25] -= (hor+corner+ver);
      teren[i][j+dj][25] += hor;
      teren[i+di][j+dj][25] += corner;
      teren[i+di][j][25] += ver;
      /* if (teren[i][j][25] > 0.0)
        printf("                  %5.2f  %5.2f  %5.2f  %5.2f\n",
               teren[i][j][25], teren[i][j+dj][25],
               teren[i+di][j][25], teren[i+di][j+dj][25]); */

      ////////////////////////// vx and vy

      // gravity
      /* teren[i][j][23] += (-(hor+corner+ver)*vx + ov*dt*teren[i][j][26]);
         teren[i][j][24] += (-(hor+corner+ver)*vy + ov*dt*teren[i][j][27]); */

      // gravity+Coulomb  
      teren[i][j][23]
        += (-(hor+corner+ver) * vx
            + dt * ov * (teren[i][j][26] - vxs * mi * teren[i][j][2]));
      teren[i][j][24]
        += (-(hor+corner+ver) * vy
            + dt * ov * (teren[i][j][27] - vys * mi * teren[i][j][2]));

      // gravity+Coulomb+Voellmy  
      /* teren[i][j][23]
        += (-(hor+corner+ver) * vx
            + dt * ov * (teren[i][j][26] - vxs * mi * teren[i][j][2])
            - dt * ov * vxs * g / (ksi*MAX(teren[i][j][5], 0.5))
              * SQ(teren[i][j][19]));
      teren[i][j][24]
        += (-(hor+corner+ver) * vy
            + dt * ov * (teren[i][j][27] - vys * mi * teren[i][j][2])
            - dt * ov * vys * g / (ksi*MAX(teren[i][j][5], 0.5))
              * SQ(teren[i][j][19])); */

      teren[i][j+dj][23] += hor*vx;                   
      teren[i+di][j+dj][23] += corner*vx;                   
      teren[i+di][j][23] += ver*vx;                   
      teren[i][j+dj][24] += hor*vy;                   
      teren[i+di][j+dj][24] += corner*vy;                   
      teren[i+di][j][24] += ver*vy;   

      /* if (fabs(vy > 0.0) || fabs(vx) > 0.0)   
        printf("%d\t %d\t vol=%f\t fh=%f\t px=%f\t py=%f\t vx=%f\t vy=%f\n",
               i, j, teren[i][j][25], teren[i][j][5], teren[i][j][23],
               teren[i][j][24], teren[i][j][4], teren[i][j][16]);  */
 
    } // End for j.
  }     // End for i.
  
  /////////////////////////// update loop

  vxmax = vymax = 0.0;
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++) { 
        
      teren[i][j][5] = teren[i][j][25] / teren[i][j][18];   

/*      if (teren[i][j][25] < 0.001) {
        teren[i][j][5]  = 0.0;
        teren[i][j][25] = 0.0;
        teren[i][j][4]  = 0.0;
        teren[i][j][16] = 0.0;
      }           //no mass, no velocity
      else { */
        aux = 1.0 / MAX(teren[i][j][25], 0.001*teren[i][j][18]);
        teren[i][j][4]  = teren[i][j][23] * aux;              // vx
        teren[i][j][16] = teren[i][j][24] * aux;              // vy
        teren[i][j][19] = sqrt(SQ(teren[i][j][4]) + SQ(teren[i][j][16])); // v
        teren[i][j][1] = 1;                                           //colours

        // maximum (x) velocity in each of timesteps
        vxmax = MAX(fabs(teren[i][j][4]),  vxmax);
        // maximum (y) velocity in each of timesteps
        vymax = MAX(fabs(teren[i][j][16]), vymax);

      // } //else end

      /* printf("%2d  %2d  %7.4f  %8.4f  %8.4f  %6.4f  %6.2f  %6.2f\n", i, j,
             teren[i][j][25], teren[i][j][23], teren[i][j][24],
             teren[i][j][5], teren[i][j][4], teren[i][j][16]); */

    }   // End for j.
  }     // End for i.  
		
  /////////////////////////// end of update loop

  printf("rr = %d  t = %f  vxmax = %f  vymax = %f\n", rr, t+dt, vxmax, vymax);

} // End prediction 
   

////////////////////////////timer//////////////////////////////////////////
 
void timer()
{
  int i, j;
  FILE  *ofp;

  dx = dy = 5.0;
  ofp = fopen(out_fn, "w");
  fprintf(ofp, "# t = 0.0\n");
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++)
      /* fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
              teren[i][j][25], teren[i][j][23], teren[i][j][24]); */
      fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16]);
    fprintf(ofp, "\n");
  }

  for (t = 0.0; t < tmax; t += dt) {
    prediction();
    fprintf(ofp, "\n# t = %8.4f\n", t);
    for (i = 1; i < szer; i++) {
      for (j = 1; j < dl; j++)
        /* fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
                i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
                teren[i][j][25], teren[i][j][23], teren[i][j][24]); */
        fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f\n",
                i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16]);
      fprintf(ofp, "\n");
    }

    if (t >= 0.05)
      start = 0;
  }
  
  fprintf(ofp, "\n# t = %8.4f\n", t);
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++)
      /* fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
              teren[i][j][25], teren[i][j][23], teren[i][j][24]); */
      fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16]);
    fprintf(ofp, "\n");
  }
  fclose(ofp);

} // End timer


//////////////////////////////main/////////////////////////////////


int main(int argc, char **argv)

{
  int a, b;
  char h0_fn[256], v0_fn[256];
  ///////////////////wczytanie dem    
  double pom;
  FILE *plik, *wys, *prex;

  plik = fopen(argv[1], "r");
  fscanf(plik, "# %s\n", h0_fn);
  fscanf(plik, "# %s\n", v0_fn);
  fscanf(plik, "# %s\n", out_fn);
  fscanf(plik, "# %d %d # %lf", &szer, &dl, &pom);
  printf("%d %d %s %s %s\n", szer, dl, h0_fn, v0_fn, out_fn);

  for (a = 0; a < szer; a++)
    for (b = 0; b < dl; b++) {
      //  fscanf(plik,"%f",&teren[a][b][0]);
      //jezeli w pliku dat jest szerokosc geogr
      // fscanf(plik,"%f",&teren[a][b][0]);
      //jezeli w pliku dat jest dl geogr
      fscanf(plik, "%lf", &teren[a][b][0]);
      //wczytanie wysokosci punktow z pliku
      teren[a][b][3] = teren[a][b][0];
      //dane do obliczen, bez przeskalowania
      teren[a][b][0] /= pom;
      //przeskalowanie dla wysokosci w osi z, dane do wyswietlenia
    }

  fclose(plik);
   
  ////////////////// reading initial flowheights from file 

  wys = fopen(h0_fn, "r");
  for (a = 0;  a < szer; a++)
    for (b = 0; b < dl; b++)
      fscanf(wys, "%lf", &teren[a][b][5]);
  fclose(wys);
    
  ////////////////// reading initial velocities from file

  prex = fopen(v0_fn, "r");
  for (a = 0; a < szer; a++)
    for (b = 0; b < dl; b++) {
      fscanf(prex, "%lf", &teren[a][b][4]); 
      fscanf(prex, "%lf", &teren[a][b][16]); 
      fscanf(prex, "%lf", &teren[a][b][19]);
    }
  fclose(prex);

  ///////////////////////////////////////////////     
 
 
  start = 1;
  Zmaxmin();
  slopes();
  initialmass();
  timer();
  // getchar();

  exit(0);

}
