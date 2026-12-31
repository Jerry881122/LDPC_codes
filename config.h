#ifndef CONFIG_H
#define CONFIG_H


#define SNR_BEGIN 0.6
#define SNR_INCREASE 0.2
#define SNR_END 1.6
#define ITERATION_MAX 20
#define ERROR_FRAME 100
#define SCALE_FACTOR 0.75

#define LAYERSIZE 21
#define LAYER_ITERATION 5 



#define BASE_MATRIX_PATH "H_1_2.txt"

#define BASE_ROW 16
#define BASE_COLUMN 32
#define BASE 21

#define H_ROW ((BASE_ROW) * (BASE))
#define H_COLUMN ((BASE_COLUMN) * (BASE))

#define CODELENGTH ((BASE_COLUMN) * (BASE))
#define INFOLENGTH (((BASE_COLUMN) * (BASE)) - ((BASE_ROW) * (BASE)))



#endif