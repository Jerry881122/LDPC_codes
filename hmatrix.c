#include <stdio.h>
#include <stdlib.h>
#include <stdbool.h>
#include "hmatrix.h"
#include "config.h"


int **GetHMatrix(int *returnSize, int **returnColumnSize){
    int base[BASE_ROW][BASE_COLUMN];

    // read the base matrix from "H_1_2.txt"
    FILE *fpr;
    fpr=fopen(BASE_MATRIX_PATH,"r");
    int i,j,a,r;    // loop index
	for(i=0;i<BASE_ROW;i++){
		for(j=0;j<BASE_COLUMN;j++){
			fscanf(fpr,"%d",&a);
    		base[i][j]=a;
    	}
    }
  	fclose(fpr);


    // from base matrix to H-matrix
    int **H = malloc(H_ROW * sizeof(*H));
    int *col_sizes = malloc(H_ROW * sizeof(*col_sizes));

    for(i=0;i<H_ROW;i++){
        H[i] = calloc(H_COLUMN, sizeof(int));
        col_sizes[i] = H_COLUMN;
    }

    for(i=0;i<BASE_ROW;i++){
 		for(j=0;j<BASE_COLUMN;j++){
 			if(base[i][j]==-1){     // all zero matrix
                continue;
 			}
			else{	
                for(r=0;r<BASE;r++){    // identity with cyclic shift
                    int shift = (r + base[i][j]) % BASE;
                    H[i * BASE + r][j * BASE + shift] = 1;
                }
			}
		}
	}
    
    
    
    
    *returnSize = H_ROW;
    *returnColumnSize = col_sizes;
    return H;
}



bool isValidCodeword(int **H, const int *codeword){
    bool flag = 1;
    int i,j;

    for(i=0;i<H_ROW;i++){
        int acc = 0;
        for(j=0;j<CODELENGTH;j++){
            acc ^= (codeword[j] & H[i][j]);
        }
        if(acc!=0) return false;
    }
    return true;
}