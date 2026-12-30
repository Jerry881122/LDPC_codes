#ifndef HMATRIX
#define HMATRIX
#include <stdbool.h>

int **GetHMatrix(int *returnSize, int **returnColumnSize);
bool isValidCodeword(int **H, const int *codeword);

#endif