#ifndef DECODER_H
#define DECODER_H
#include <stdbool.h>

static void MinSum(double *matrix, int *H);
void FloodingDecoder(double *llr, int**H, int *decoded);
void LayerDecoder(double *llr, int**H, int *decoded);

#endif


