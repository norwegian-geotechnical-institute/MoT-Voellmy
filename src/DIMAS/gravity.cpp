
#define GLUT_DISABLE_ATEXIT_HACK
#include <windows.h>
#include <time.h>
#include <GL/glut.h>

#include <stdlib.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int screen_width=720;
int screen_height=480;
int pozycjaMyszyX, pozycjaMyszyY;
int up;
int tlo=0;
int size=5;
int siatka=2;
double kameraX, kameraZ, kameraPredkosc, kameraKat, kameraPredkoscObrotu;

bool start=0;
float teren[1001][1001][30];
int szer, dl;
float speed=0;
float zmin=9999;
float zmax=-9999;
//int poz=-7;               //inclined planes&parabolic surface
int poz=-320;           //Ryggfonn

int startx = 0;
int starty = 0;           //Starting points 

/////////////////////////////////////calculation variables//////////////////////////

float mi=0.5;            //Coulomb friction coeff.
int ksi=800;              //Voellmy's friction coeff.
int rr=0;                 //iterations
float vxmax=0;            //max(vx), max(vy) and max(v) for adaptive timesteps
float vymax=0;
float vmax=0;
float vmin=0;
float dt, dtx, dty;                 //timesteps [sec]
float t=0;
float dx=5;               //cell length [m]
float dy=5;               //cell width [m]
float dxmin=0;            //min(dx), min(dy) and min(dxy) for adaptive timesteps
float dymin=0;
float dxy;
float g=10;               //Earth acceleration
float ro=150;             //snow density [kg/m3]

/************************************************************************************************************************************************************************************/
  
  void Zmaxmin()
  {
  for(int i=0; i<szer;i++)
   for(int j=0; j<dl;j++)
           {
            if(teren[i][j][0]<zmin) zmin=teren[i][j][0];          //layer [0] for terrain display calculations
            if(teren[i][j][0]>zmax) zmax=teren[i][j][0];
           }
   }

/************************************************************************************************************************************************************************************/  
 
 void slopes () 
 {
      
for (int i = 1; i<szer; i++)                                                    //szer is grid width                                                                                                     
  {
    for (int j = 1; j<dl; j++)                                                  //dl is grid length
    {       
      
teren[i][j][15]=(teren[i][j-1][3]-teren[i][j+1][3])/(2*dx);                      //dH/dx derivative, pochodna roznicy wysokosci w kierunku x, to nie jest sama roznica wyskoksci, sama roznica wyskoksci to byloby bez dzielenia przez dx(i-1, i+i, 2*dx)
teren[i][j][10]=atanf(teren[i][j][15]);                                          //alpha(x) angle in x direction in radians
teren[i][j][14]=dx/(cos(teren[i][j][10]));                                             //ds(x)

teren[i][j][29]=(teren[i-1][j][3]-teren[i+1][j][3])/(2*dy);                      //dH/dy (j-1, ji+i, 2*dy)
teren[i][j][20]=atanf(teren[i][j][29]);                                          //alpha(y) angle in y direction in radians
teren[i][j][22]=dy/(cos(teren[i][j][20]));   //ds(y)

teren[i][j][2]=(-g)/(sqrt(1+(teren[i][j][15])*(teren[i][j][15])+(teren[i][j][29])*(teren[i][j][29])));     //g component in z direction     
teren[i][j][18]=sqrt(((-teren[i][j][15])*(-teren[i][j][15]))+((-teren[i][j][29])*(-teren[i][j][29]))+1)*dx*dy;    //area of cell

teren[i][j][26]=g*sin(teren[i][j][10]);                                         //g component in x direction
teren[i][j][27]=g*sin(teren[i][j][20]);                                         //g component in y direction



      } //end j
   } // end i
   
   
} // end slopes

//******************************************************

void initialmass() 
 {
      
for (int i = 1; i<szer; i++)                                                    //szer is grid width                                                                                                     
  {
    for (int j = 1; j<dl; j++)                                                  //dl is grid length
    {
teren[i][j][23]=teren[i][j][5]*teren[i][j][4]*teren[i][j][18];
teren[i][j][24]=teren[i][j][5]*teren[i][j][16]*teren[i][j][18];
teren[i][j][25]=teren[i][j][18]*teren[i][j][5]; 


 //  printf("%d\t %d\t vol=%f\t momy=%f\t monx=%f\n", i,j,teren[i][j][25], teren[i][j][24], teren[i][j][23]);

     } //end j
   } // end i

} // end initialmass
//******************************************************


void prediction()
	{ 
int di, dj;
float ver, hor, corner;
float vx, vy, qx, qy, ov, vxs, vys;
float velmax;
/********************************************************calculating ********/
/*
teren[i][j][0]                                                        SCALED terrain height 
teren[i][j][1]                                                        logical value for colouring
teren[i][j][2]                                                        g component in z direction
teren[i][j][3]                                                        real terrain height
teren[i][j][4]                                                        temporary vx values from previous timestep
teren[i][j][5]                                                        temporary hf values from previous timestep
teren[i][j][6]                                                        hf flowheight in (i,j) cell
teren[i][j][7]                                                        vx (for calculating momentum h*v) in (i,j) cell
teren[i][j][16]                                                       temporary vy values from previous timestep
teren[i][j][17]                                                       vy (for calculating momentum h*v) in (i,j) cell
teren[i][j][18]                                                       area of cell [i][j]
teren[i][j][19]                                                       velocity v(xy) for cell i,j

teren[i][j][8]                                                        potential energy in i,j cell (terrain heights plus hf:flowheights)
teren[i][j][9]                                                        kinetic energy for i,j cells
teren[i][j][10]                                                       alpha (x) slope angle in x direction 
dt                                                                    dt timesteps

teren[i][j][14]                                                       ds(x) surface/cell length in x direction
teren[i][j][15]                                                       dH(x) terrain heights difference in x direction (i+1, i-1, 2*dx)

teren[i][j][29]                                                       dH(y) terrain heights difference in y direction (j-1, j+i, 2*dy)
teren[i][j][20]                                                      alpha (y) slope angle in y direction: radians
teren[i][j][21]                                                      alpha (y) slope angle in y direction: degrees
teren[i][j][22]                                                      ds(y) surface/cell length in y direction


teren[i][j][23]                                                      conserved momentum: fh*vx*A
teren[i][j][24]                                                      conserved momentum: fh*vy*A
teren[i][j][25]                                                      conserved mass: fh*A

*/
 

   
rr=rr+1;
//printf ("rr=%d\t t=%f\n", rr, t);

/*
if(rr==3)
{start=0;} 
 */

 
 for (int i = 1; i<szer; i++)                                   
  {
    for (int j = 1; j<dl; j++)
    { 
        

//////////////////////constant timesteps
dt=0.05;  
  
/////////////////////////////adaptive timesteps  
vxmax=max(fabs(teren[i][j][4]),vxmax);                            //maximum (x) velocity in each of timesteps
vymax=max(fabs(teren[i][j][16]),vymax);                            //maximum (y) velocity in each of timesteps
dtx=dx/(2*(vxmax)); 
dty=dy/(2*(vymax));  
/*                                                              

if ((vxmax==0.0)||(vymax==0.0))
{dt=0.05;}
else
{
if(dtx<dty)
dt=dtx;
else
dt=dty;
}
*/


/////velocities        



  if (teren[i][j][16]>=0)
  { di=1; }
  else 
  { di=-1; }


  if (teren[i][j][4]>=0)
  { dj=1; }
  else 
  { dj=-1; }
  

  
vx=fabs(teren[i][j][4]);
vy=fabs(teren[i][j][16]);  
 
  hor=(teren[i][j][22]-vy*dt)*dt*vx;
  corner=dt*dt*vx*vy;
  ver=(teren[i][j][14]-vx*dt)*dt*vy;
 
 qx=teren[i][j][4]*teren[i][j][5];                               //depth integrated flux in x direction (fh*vx)
 qy=teren[i][j][16]*teren[i][j][5];                              //depth integrated flux in y direction (fh*vy)
 ov=teren[i][j][5]*teren[i][j][18];                              //old volume from previous timesteps
 
 if (teren[i][j][19]==0)
 {
 vxs=0;
 vys=0;
}
 else
 {
 vxs=teren[i][j][4]/fabs(teren[i][j][19]); 
 vys=teren[i][j][16]/fabs(teren[i][j][19]);    
}                   
/**/ 
if ((fabs(teren[i][j][16])>0)||(fabs(teren[i][j][4])>0))
{
   printf("%d\t %d\t vol=%f\t fh=%f\t momx=%f\t momy=%f\t vx=%f\t vy=%f\n", i,j,teren[i][j][25], teren[i][j][5], teren[i][j][23],teren[i][j][24], teren[i][j][4], teren[i][j][16]);

}

///////////////////[23], [24] and [25] are conserved values  
//////////////////////flowheights
    teren[i][j][25]=teren[i][j][25]-(hor+corner+ver)*teren[i][j][5];
    teren[i][j+dj][25]=teren[i][j+dj][25]+hor*teren[i][j][5];
    teren[i+di][j+dj][25]=teren[i+di][j+dj][25]+corner*teren[i][j][5];
    teren[i+di][j][25]=teren[i+di][j][25]+ver*teren[i][j][5];
  
 
             
   
  //////////////////////////momentum for vx 
  
  //gravity
    teren[i][j][23]=teren[i][j][23]-(hor+corner+ver)*qx+ov*dt*teren[i][j][26];
    
   //gravity+Coulomb  
   //teren[i][j][23]=teren[i][j][23]-(hor+corner+ver)*qx+ov*dt*teren[i][j][26]-vxs*mi*teren[i][j][2];                   
   
   //gravity+Coulomb+Voellmy  
   //teren[i][j][23]=teren[i][j][23]-(hor+corner+ver)*qx+ov*dt*teren[i][j][26]-vxs*((mi*teren[i][j][2])+((teren[i][j][4]*teren[i][j][4])/(ksi*teren[i][j][5])));                   
   
                      
    teren[i][j+dj][23]=teren[i][j+dj][23]+hor*qx;                   
    teren[i+di][j+dj][23]=teren[i+di][j+dj][23]+corner*qx;                   
    teren[i+di][j][23]=teren[i+di][j][23]+ver*qx;                   
              
   ///////////////////////////momentum for vy 
   //gravity
    teren[i][j][24]=teren[i][j][24]-(hor+corner+ver)*qy+ov*dt*teren[i][j][27];    
    
    //gravity+Coulomb
    //teren[i][j][24]=teren[i][j][24]-(hor+corner+ver)*qy+ov*dt*teren[i][j][27]-vys*mi*teren[i][j][2];                   
    
    //gravity+Coulomb+Voellmy 
    //teren[i][j][24]=teren[i][j][24]-(hor+corner+ver)*qy+ov*dt*teren[i][j][27]-vys*((mi*teren[i][j][2])+((teren[i][j][16]*teren[i][j][16])/(ksi*teren[i][j][5])));                   
                   
    teren[i][j+dj][24]=teren[i][j+dj][24]+hor*qy;                   
    teren[i+di][j+dj][24]=teren[i+di][j+dj][24]+corner*qy;                   
    teren[i+di][j][24]=teren[i+di][j][24]+ver*qy;   
                    
 if ((fabs(teren[i][j][16])>0)||(fabs(teren[i][j][4])>0))
{   
   printf("%d\t %d\t vol=%f\t fh=%f\t nmomx=%f\t nmomy=%f\t vx=%f\t vy=%f\n", i,j,teren[i][j][25], teren[i][j][5], teren[i][j][23],teren[i][j][24], teren[i][j][4], teren[i][j][16]);
} 

 

 
} // End for j.
		} // End for i.  
printf ("rr=%d\t t=%f\n", rr, t);		
printf ("vxmax=%f\t vymax=%f", vxmax, vymax); 
t=t+dt; 


///////////////////////////update loop
for (int i = 1; i<szer; i++)                                   
  {
    for (int j = 1; j<dl; j++)
    { 
        
         teren[i][j][5]=teren[i][j][25]/teren[i][j][18];   

               

    if (teren[i][j][25]<0.001)
    {
    teren[i][j][5]=0;
    teren[i][j][25]=0;
    teren[i][j][4]=0;
    teren[i][j][16]=0;
    }           //no mass, no velocity
             
              else 
              {
              
              //vx
    teren[i][j][4]=teren[i][j][23]/(teren[i][j][25]);
    
              //vy
    teren[i][j][16]=teren[i][j][24]/(teren[i][j][25]);
    
               //v
    teren[i][j][19]=sqrt((teren[i][j][4]*teren[i][j][4])+(teren[i][j][16]*teren[i][j][16]));
    
    
    teren[i][j][1] = 1;        //colours
            
   
  
            
              } //else end

} // End for j.
		} // End for i.  
		
///////////////////////////end of update loop



   		

 
	} // End prediction 
   

////////////////////////////timer//////////////////////////////////////////
 
void timer()
{
for (float t=0; t<10; t=t+0.01)
{
   prediction();
    getchar();
   
}
if (t=0.05)
start=0;
}

//////////////////////////////main/////////////////////////////////


  

int main(int argc, char **argv)
{
    int a,b;
///////////////////wczytanie dem    
    FILE *plik;
    plik=fopen(argv[1],"r");
    float pom;
     fscanf(plik,"%d",&szer); 
     fscanf(plik,"%d",&dl); 
     fscanf(plik,"%f",&pom); 
    	for (a=0;a<szer ;a++)
        	for (b=0;b<dl ;b++)
        	{
              //  fscanf(plik,"%f",&teren[a][b][0]); //jezeli w pliku dat jest szerokosc geogr
               // fscanf(plik,"%f",&teren[a][b][0]); //jezeli w pliku dat jest dl geogr
                fscanf(plik,"%f",&teren[a][b][0]); //wczytanie wysokosci punktow z pliku
                teren[a][b][3]=teren[a][b][0]; //dane do obliczen, bez przeskalowania
                teren[a][b][0]=teren[a][b][0]/pom; //przeskalowanie dla wysokosci w osi z, dane do wyswietlenia
                
            }

     fclose(plik);
     
 ////////////////// reding file initial heightflows    

 
   
 
 
 FILE *wys;
    wys=fopen("wys5.txt","r");
    for  (a=szer;a>0 ;a--)
        	for (b=0;b<dl ;b++)
       
        	{
                fscanf(wys,"%f",&teren[a][b][5]);
                 }

     fclose(wys);
    
 ///////////////////////////////////////////////   
  ////////////////// reading file initial velocities     
    FILE *prex;
    prex=fopen("pre5.txt","r");
    for (a=1;a<szer ;a++)
        	for (b=1;b<dl ;b++)
        	{
                fscanf(prex,"%f",&teren[a][b][4]); 
                fscanf(prex,"%f",&teren[a][b][16]); 
                fscanf(prex,"%f",&teren[a][b][19]);
                  
            }
                 fclose(prex);
  ///////////////////////////////////////////////     
 
 
 
 
 
    
        
 start=1;
    Zmaxmin();
    slopes();
    initialmass();
 timer();
 getchar();
}
