#define GLUT_DISABLE_ATEXIT_HACK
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

int screen_width  = 720;
int screen_height = 480;
int pozycjaMyszyX, pozycjaMyszyY;
int up;
int tlo = 0;
int size = 5;
int siatka = 2;
double kameraX, kameraZ, kameraPredkosc, kameraKat, kameraPredkoscObrotu;

int start = 0;
float teren[1001][1001][30];
int szer, dl;
float speed = 0.0;
float zmin =  9999;
float zmax = -9999;
//int poz = -7;           // inclined planes&parabolic surface
int poz = -320;           // Ryggfonn

int startx = 0;
int starty = 0;           // Starting points 
int rr = 0;               // iteration counter

/////////////////////////////////////calculation variables//////////////////////

float mi = 0.5;           // Coulomb friction coeff.
float ksi = 800.0;        // Voellmy's friction coeff.
float vxmax = 0.0;        // max(vx), max(vy) and max(v) for adaptive timesteps
float vymax = 0.0;
float vmax = 0.0;
float vmin = 0.0;
float dt, dtx, dty;       // timesteps [sec]
float t = 0.0;
float dx = 5.0;           // cell length [m]
float dy = 5.0;           // cell width [m]
float dxmin = 0.0;        // min(dx), min(dy), min(dxy) for adaptive timesteps
float dymin = 0.0;
float dxy;
float g  = 10.0;          // gravitational acceleration
float ro = 150.0;         // snow density [kg/m3]


void Zmaxmin(void), slopes(void), initialmass(void), prediction(void), timer(void);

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
      teren[i][j][2] = g / sqrt(1.0+SQ(teren[i][j][15])+SQ(teren[i][j][29]));
      teren[i][j][18] = sqrt(1.0 + SQ(teren[i][j][15]) + SQ(teren[i][j][29]))
                        * dx * dy;                            // area of cell

      // g components in x,y direction
      teren[i][j][26] = g * sin(teren[i][j][10]);
      teren[i][j][27] = g * sin(teren[i][j][20]);


    }             // end j
  }               // end i
   
   
} // end slopes


//******************************************************************************


void initialmass() 
{
  int i, j;
  float aux;
      
  for (i = 1; i < szer; i++) {              // szer is grid width            
    for (j = 1; j < dl; j++) {              // dl is grid length

      aux = teren[i][j][18] * teren[i][j][5];
      teren[i][j][23] = aux * teren[i][j][4];
      teren[i][j][24] = aux * teren[i][j][16];
      teren[i][j][25] = aux;

      // printf("%d\t %d\t vol=%f\t momy=%f\t monx=%f\n",
      //        i, j, teren[i][j][25], teren[i][j][24], teren[i][j][23]);

    } //end j
  }   // end i

}     // end initialmass


//******************************************************************************


void prediction()
{ 
  int i, j, di, dj;
  float ver, hor, corner;
  float vx, vy, ov, vxs, vys;
  // float velmax;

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

      // maximum (x) velocity in each of timesteps
      vxmax = MAX(fabs(teren[i][j][4]),  vxmax);
      // maximum (y) velocity in each of timesteps
      vymax = MAX(fabs(teren[i][j][16]), vymax);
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
      if (hor < 0.0 || ver < 0.0) {
        printf("\n!!! i=%d, j=%d:  hor=%.2f  ver=%.2f. STOP!!!\n\n",
               i, j,hor, ver);
      corner = dt * dt * fabs(vx*vy) * teren[i][j][5];
      // hor = ver = corner = 0.0;

      // old volume from previous timestep:
      ov = teren[i][j][5]  * teren[i][j][18];
 
      if (teren[i][j][19] == 0.0)
        vxs = vys = 0.0;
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
      /* teren[i][j][23]
        += (-(hor+corner+ver) * vx
            + dt * ov * (teren[i][j][26] - vxs * mi * teren[i][j][2]));
      teren[i][j][24]
        += (-(hor+corner+ver) * vy
            + dt * ov * (teren[i][j][27] - vys * mi * teren[i][j][2])); */

      // gravity+Coulomb+Voellmy  
      teren[i][j][23]
        += (-(hor+corner+ver) * vx
            + dt * ov * (teren[i][j][26] - vxs * mi * teren[i][j][2])
            - dt * teren[i][j][18] * vxs * g/ksi * SQ(teren[i][j][19]));
      teren[i][j][24]
        += (-(hor+corner+ver) * vy
            + dt * ov * (teren[i][j][27] - vys * mi * teren[i][j][2])
            - dt * teren[i][j][18] * vys * g/ksi * SQ(teren[i][j][19]));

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

  printf("rr = %d,  t = %f,  vxmax = %f,  vymax = %f\n", rr, t, vxmax, vymax);

  /////////////////////////// update loop

  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++) { 
        
      teren[i][j][5] = teren[i][j][25] / teren[i][j][18];   

      if (teren[i][j][25] < 0.001) {
        teren[i][j][5]  = 0.0;
        teren[i][j][25] = 0.0;
        teren[i][j][4]  = 0.0;
        teren[i][j][16] = 0.0;
      }           //no mass, no velocity
      else {
        teren[i][j][4]  = teren[i][j][23] / teren[i][j][25];              // vx
        teren[i][j][16] = teren[i][j][24] / teren[i][j][25];              // vy
        teren[i][j][19] = sqrt(SQ(teren[i][j][4]) + SQ(teren[i][j][16])); // v
        teren[i][j][1] = 1;                                           //colours
      } //else end

    }   // End for j.
  }     // End for i.  
		
  /////////////////////////// end of update loop

} // End prediction 
   

////////////////////////////timer//////////////////////////////////////////
 
void timer()
{
  int i, j;
  FILE  *ofp;

  dx = dy = 5.0;
  ofp = fopen("result.out", "w");
  fprintf(ofp, "# t = 0.0\n");
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++)
      fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
              teren[i][j][25], teren[i][j][23], teren[i][j][24]);
    fprintf(ofp, "\n");
  }

  for (t = 0.0; t < 10.0; t += dt) {
    prediction();
    fprintf(ofp, "\n# t = %8.4f\n", t);
    for (i = 1; i < szer; i++) {
      for (j = 1; j < dl; j++)
        fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
                i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
                teren[i][j][25], teren[i][j][23], teren[i][j][24]);
      fprintf(ofp, "\n");
  }
    getchar();
    if (t >= 0.05)
      start = 0;
  }
  
  fprintf(ofp, "\n# t = %8.4f\n", t);
  for (i = 1; i < szer; i++) {
    for (j = 1; j < dl; j++)
      fprintf(ofp, "%4d %4d  %7.3f %7.2f %7.2f  %7.2f %7.2f %7.2f\n",
              i, j, teren[i][j][5], teren[i][j][4], teren[i][j][16],
              teren[i][j][25], teren[i][j][23], teren[i][j][24]);
    fprintf(ofp, "\n");
  }
  fclose(ofp);

} // End timer


//////////////////////////////main/////////////////////////////////


int main(int argc, char **argv)

{
  int a, b;
  ///////////////////wczytanie dem    
  float pom;
  FILE *plik, *wys, *prex;

  plik = fopen(argv[1], "r");
  fscanf(plik, "%d %d %f", &szer, &dl, &pom);

  for (a = 0; a < szer; a++)
    for (b = 0; b < dl; b++) {
      //  fscanf(plik,"%f",&teren[a][b][0]);
      //jezeli w pliku dat jest szerokosc geogr
      // fscanf(plik,"%f",&teren[a][b][0]);
      //jezeli w pliku dat jest dl geogr
      fscanf(plik, "%f", &teren[a][b][0]);
      //wczytanie wysokosci punktow z pliku
      teren[a][b][3] = teren[a][b][0];
      //dane do obliczen, bez przeskalowania
      teren[a][b][0] /= pom;
      //przeskalowanie dla wysokosci w osi z, dane do wyswietlenia
    }

  fclose(plik);
   
  ////////////////// reading initial flowheights from file 

  wys = fopen("wys5.txt", "r");         // Ryggfonn
  // wys = fopen("w7.txt", "r");           // small inclined plane
  for (a = 0;  a < szer; a++)
    for (b = 0; b < dl; b++)
      fscanf(wys, "%f", &teren[a][b][5]);
  fclose(wys);
    
  ////////////////// reading initial velocities from file

  prex = fopen("pre5.txt", "r");     // Ryggfonn
  // prex = fopen("p7.txt", "r");          // Small inclined plane
  for (a = 0; a < szer; a++)
    for (b = 0; b < dl; b++) {
      fscanf(prex, "%f", &teren[a][b][4]); 
      fscanf(prex, "%f", &teren[a][b][16]); 
      fscanf(prex, "%f", &teren[a][b][19]);
    }
  fclose(prex);

  ///////////////////////////////////////////////     
 
 
  start = 1;
  Zmaxmin();
  slopes();
  initialmass();
  timer();
  getchar();

  exit(0);

}
