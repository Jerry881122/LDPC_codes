#include "AWGN.h"
#include <stdlib.h>
#include <math.h>
#define RANDMAX 32767


float rand49()  // AWGN noise settingfloat rand49(void)  // uniformly distributed in [0,1) /*RANDMAX=7FFF (32767)*/
{
    int i = rand() % (RANDMAX + 1);
    return (double)i / (double)(RANDMAX + 1);
}

// static double rand49(){    // uniform in (0,1)
//     return ((double)rand() + 1.0)/((double)RAND_MAX + 2.0);
// }

double Normal(void) {   // generate standard normal dist. N(0,1) by Polar form of Box-Muller method
	static int iset=0;
    static double qset;
    double vx,vy,r,temp;
    if (iset==0){
	    do{
		    vx=2.0*rand49()-1.0; // uniformly distributed in [-1,1]
            vy=2.0*rand49()-1.0; // uniformly distributed in [-1,1]
            r=vx*vx+vy*vy;
        } while (r>=1.0 || r==0);
        temp=sqrt(-2.0*log(r)/r);
        qset=vy*temp;
        iset=1;
        return (vx*temp);
    }
    else{
   	    iset=0;
        return qset;
    }
}


// void GetllrAWGN(const int *codeword, int Size, double sigma, double *llr){
//     int i;
//     double scale = 2.0/(sigma*sigma);
//     for(i=0;i<Size;i++){
//         double y = 1-2*codeword[i]+sigma*Normal();
//         llr[i] = scale * y
//     }
// }