#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "config.h"


int **GetGMatrix(int **H, int H_Size, int *H_ColumnSize, int *returnSize, int **returnColumnSize){

    int i,j,k;

    // duplicate H matrix for operation
    int **W = malloc(H_ROW * sizeof(*W));
    if(!W) return NULL;
    for(i=0;i<H_ROW;i++){
        W[i] = malloc(H_COLUMN * sizeof(*W[i]));
        memcpy(W[i],H[i],H_COLUMN*sizeof(int));
    }

    // get the matrix with left identity, W = [P | I]
    for (i=0;i<H_ROW;i++){

        int pivot_col = INFOLENGTH + i;     // pivot = (pivot_row, pivot_col)
        int pivot_row = i;

        // operate Gaussian elimination, and find the "1" to place in the pivot
        while(pivot_row < H_ROW && W[pivot_row][pivot_col]==0){
            pivot_row++;
        }
        if(pivot_row==H_ROW){
            printf("No identity Existed\n");
            return NULL;
        }
        int *tmp = W[i];
        W[i] = W[pivot_row];
        W[pivot_row] = tmp;

        // eliminate the existing "1" along the column of pivot
        for(j=0;j<H_ROW;j++){
            if(j != i && W[j][pivot_col]){
                for(k=0;k<H_COLUMN;k++)
                    W[j][k] = W[j][k] ^ W[i][k];
            }
        }
    }


    // form G = [I | P^t]
    int **G = malloc(INFOLENGTH * sizeof(*G));
    if(!G)  return NULL;
    int *col_sizes = malloc(INFOLENGTH * sizeof(*col_sizes));
    if(!col_sizes) return NULL;
    for(i=0;i<INFOLENGTH;i++)
        G[i] = calloc(CODELENGTH, sizeof(*G[i]));
    

    for(i=0;i<INFOLENGTH;i++){
        G[i][i] = 1;

        for(j=0;j<H_ROW;j++)
            G[i][INFOLENGTH+j] = W[j][i];
        col_sizes[i] = CODELENGTH;
    }

    for(i=0;i<H_ROW;i++){
        free(W[i]);
    }
    free(W);
    
    *returnSize = INFOLENGTH;
    *returnColumnSize = col_sizes;
    return G;
}