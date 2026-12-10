#include <stdio.h>
#include <omp.h>

int main(void)
{
    int tid, i, j, sum;

    #pragma omp parallel num_threads(2) private(tid)
    {
        tid = omp_get_thread_num();
        printf("Hello world, this is thread %d!\n", tid);
        
        #pragma omp for schedule(dynamic, 5) private(i, j, sum) nowait
        for (i = 0; i < 40; i++) {
            sum = 0;
            for (j = 0; j <= i; j++)
                sum += j*j*j;
            printf("Thread %d  loop variable %2d  sum %6d\n", tid, i, sum);
        }
    }

    return 0;
}
