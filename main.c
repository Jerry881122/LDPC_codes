#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdbool.h>
#include "config.h"
#include "hmatrix.h"
#include "gmatrix.h"
#include "AWGN.h"
#include "decoder.h"

typedef enum{
    Flooding,
    Layer
} decoder_type;

void print_parameter(decoder_type type){
    printf("LDPC code (N,K) = (%d, %d)\n", CODELENGTH, INFOLENGTH);
    printf("Scale factor = %f\n", SCALE_FACTOR);
    switch(type){
        case Flooding: 
            printf("Flooding decoding, iteration = %d\n",ITERATION_MAX); 
            break;
        case Layer:
            printf("Layer decoding, iteration = %d\n",LAYER_ITERATION); 
            break;
    }
    printf("Total Error Frame = %d\n\n", ERROR_FRAME);
}

int main(){

    // select used decoder
    decoder_type type = Layer;
    void (*decoder)(double *, int **, int *) = NULL;
    switch(type){
        case Flooding: decoder = FloodingDecoder; break;
        case Layer: decoder = LayerDecoder; break;
    }
    print_parameter(type);

    int **H = NULL;
    int H_Size;
    int *H_ColumnSize = NULL;

    H = GetHMatrix(&H_Size, &H_ColumnSize);

    int **G = NULL;
    int G_Size;
    int *G_ColumnSize = NULL;

    G = GetGMatrix(H,H_Size,H_ColumnSize,&G_Size,&G_ColumnSize);

    int message[INFOLENGTH];
    int codeword[CODELENGTH];
    double llr[CODELENGTH];
    int decoded[CODELENGTH];
    
    int i,j;
    double SNR_db;
    for(SNR_db=SNR_BEGIN; SNR_db<=SNR_END; SNR_db=SNR_db+SNR_INCREASE){

        
        //AWGN noise setting
        double coderate = (double)INFOLENGTH/CODELENGTH;
		double var = 1.0/(2.0*coderate*pow(10.0,SNR_db/10.0));
		double sigma = sqrt(var);
        double scale = 2.0/(var);   // llr scale
        
        int error_frame = 0;
        int frame = 0;
        int total_error_bit = 0;

        while(error_frame < ERROR_FRAME){
            for(i=0;i<INFOLENGTH;i++)
                message[i] = rand()%2;
            
            for(i=0;i<CODELENGTH;i++){
                int acc = 0;
                for(j=0;j<INFOLENGTH;j++){
                    acc ^= (message[j] & G[j][i]);
                }
                codeword[i] = acc;
            }

            for(i=0;i<CODELENGTH;i++){
                double y = (1-2*codeword[i])+sigma*Normal();    // BPSK
                llr[i] = y;
                // llr[i] = scale * y;
            }

            // undergo decoder
            decoder(llr, H, decoded);

            // check decoding results
            int error_bit = 0;
            for(i=0;i<INFOLENGTH;i++)
                if(decoded[i] != message[i]) error_bit++;
            if(error_bit > 0){
                error_frame++;
                total_error_bit += error_bit;
            }


            frame++;
        }

        printf("SNR = %f, error bits = %d, total frame = %d, FER = %f, BER = %f\n", SNR_db, total_error_bit, frame, (double)error_frame/frame, (double)total_error_bit/(frame*INFOLENGTH));

        // printf("is valid codeword = %d\n", isValidCodeword(H,codeword));
    }

}