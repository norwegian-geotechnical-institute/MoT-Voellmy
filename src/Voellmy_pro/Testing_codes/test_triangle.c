#include <stdlib.h>
#include <stdio.h>

int **allocate_triangle(int);


int main()

{
  int **triangular_array;
  int i, j;
  
  triangular_array = allocate_triangle(10);
  for (i = 0; i < 10; i++)
    for (j = 0; j < i+1; j++) {
      triangular_array[i][j] = i * j;
      printf("%2d  %2d   %2d\n", i, j, triangular_array[i][j]);
    }
  printf("%2d  %2d   %2d\n", 8, 9, triangular_array[8][9]);

  return 0;
}  
  
  
int **allocate_triangle(int m)

{
  int i;
  int **p;

  /* Allocate array of pointers to 1D subarrays first */
  p = (int**) malloc(m * sizeof(int*));

  /* Now allocate space for each of the 1D subarrays  */
  for (i = 0; i < m; i++)
    p[i] = (int*) calloc(i+1, sizeof(int));

  return p;
}

