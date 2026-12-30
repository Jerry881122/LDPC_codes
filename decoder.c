#include <stdlib.h>
#include <float.h>
#include <math.h>
#include <stdbool.h>
#include "config.h"
#include "decoder.h"
#include "hmatrix.h"


static void MinSum(double *matrix, int *H){
    /*
    approximate min-sum 
    ### minsum = (sign|a|*sign|b|) * min(|a|, |b|)
    
    choose the min value for every element, we can simply choose the overall min1 and min2
    */


    double sign = 1.0;
    int i;
    double min1=DBL_MAX, min2=DBL_MAX;
    int min1_index = -1;
    for(i=0;i<H_COLUMN;i++){
        if(H[i]==1){
            sign = sign * (matrix[i]>=0 ? 1.0 : -1.0);  // overall sign
            double abs_llr = fabs(matrix[i]);
            if(min1 > abs_llr){ 
                min2 = min1;        // old min1 become new min2
                min1 = abs_llr;
                min1_index = i;
            }
            else if(min2 > abs_llr && min1 <= abs_llr) 
                min2 = abs_llr;
        }
    }
    for(i=0;i<H_COLUMN;i++){
        if(H[i]==1){
            double value = (i==min1_index ? min2 : min1) * SCALE_FACTOR;    // select the min value
            double sign_prime = (matrix[i] >= 0 ? 1.0 : -1.0);
            if(sign_prime * sign > 0)
                matrix[i] = value;
            else
                matrix[i] = -value;
        }
    }
}


void FloodingDecoder(double *llr, int**H, int *decoded){
    /* 
    Flooding decoder, update llr information every iteration
        step1. CN to VN update
        step2. check if legal codeword (cH=0)
        stpe3. VN to CN update
        step4. back to step1.
    */
    
    int i,j;
    double **matrix = malloc(H_ROW * sizeof(*matrix));  // store the BP results
    if(!matrix) return;
    for(i=0;i<H_ROW;i++)
        matrix[i] = calloc(H_COLUMN, sizeof(*matrix[i]));

    double *llr_result = malloc(H_COLUMN * sizeof(*llr_result));    // decoded llr result: hard-decision(llr_result) = decoded
    if(!llr_result) return;

    

    // initialized with channel llr value
    for(i=0;i<H_ROW;i++)
        for(j=0;j<H_COLUMN;j++)
            if(H[i][j]==1)
                matrix[i][j] = llr[j];
            else
                matrix[i][j] = 0.0;


    int iteration;
    for(iteration=0; iteration<ITERATION_MAX; iteration++){
        
        // CN to VN update
        for(i=0;i<H_ROW;i++)
            MinSum(matrix[i], H[i]);    // operate for every row (that is, check node)


        
        // Get the decoding LLR result
        for(j=0;j<H_COLUMN;j++){
            llr_result[j] = llr[j];
            for(i=0;i<H_ROW;i++){
                llr_result[j] += matrix[i][j];
            }
        }
        // Get hard-decision and check cH=0
        for(i=0;i<H_COLUMN;i++)
            decoded[i] = llr_result[i]>=0 ? 0 : 1;
        if(isValidCodeword(H, decoded) == 1){   // legal codeword, early termination 
            break;
        }

        // VN to CN update
        for(i=0;i<H_ROW;i++){
            for(j=0;j<H_COLUMN;j++){
                if(H[i][j]==1)
                    matrix[i][j] = llr_result[j] - matrix[i][j];
            }
        }
    }

    for(i=0;i<H_ROW;i++) free(matrix[i]);
    free(matrix);
    free(llr_result);
}


void LayerDecoder(double *llr, int**H, int *decoded){
    /* 
    Flooding decoder, update llr information every iteration
        step1. CN to VN update
        step2. check if legal codeword (cH=0)
        stpe3. VN to CN update
        step4. back to step1.
    */
    
    int i,j;
    double **matrix = malloc(H_ROW * sizeof(*matrix));  // store the BP results
    if(!matrix) return;
    for(i=0;i<H_ROW;i++)
        matrix[i] = calloc(H_COLUMN, sizeof(*matrix[i]));

    double *llr_result = malloc(H_COLUMN * sizeof(*llr_result));    // decoded llr result: hard-decision(llr_result) = decoded
    if(!llr_result) return;

    
    // initialized with channel llr value
    // for(i=0;i<H_ROW;i++)
    //     for(j=0;j<H_COLUMN;j++)
    //         if(H[i][j]==1)
    //             matrix[i][j] = llr[j];
    //         else
    //             matrix[i][j] = 0.0;

    // initialized with channel llr value
    for(i=0;i<H_COLUMN;i++)
        llr_result[i] = llr[i];


    if(H_ROW % LAYERSIZE != 0)  return;     // using the worng layersize
    int LayerCount = H_ROW/LAYERSIZE;
    int iteration,layer;
    for(iteration=0; iteration<ITERATION_MAX; iteration++){
        
        for(layer=0;layer<LayerCount;layer++){

            // per layer operation
            for(i=layer*LAYERSIZE;i<(layer+1)*LAYERSIZE;i++){
                
                // VN to CN update
                for(j=0;j<H_COLUMN;j++){
                    if(H[i][j]==1){
                        llr_result[j] -= matrix[i][j];
                        matrix[i][j] = llr_result[j];
                    }
                }

                // CN to VN update
                MinSum(matrix[i], H[i]);    // operate for every row (that is, check node)
            
                
                // Get the decoding LLR result
                for(j=0;j<H_COLUMN;j++){
                    if(H[i][j]==1)
                        llr_result[j] += matrix[i][j];
                }
            
            }
        }
        // Get hard-decision and check cH=0
        for(i=0;i<H_COLUMN;i++)
            decoded[i] = llr_result[i]>=0 ? 0 : 1;
        if(isValidCodeword(H, decoded) == 1){   // legal codeword, early termination 
            break;
        }
    }

    for(i=0;i<H_ROW;i++) free(matrix[i]);
    free(matrix);
    free(llr_result);
}