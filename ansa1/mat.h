/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Matrice arithmetic             *
 * ****************************** */

#ifndef ANSA1_MAT_H
#define ANSA1_MAT_H

#include "param.h"
#include "poly.h"

#ifdef ANSA_LIB

typedef struct {
  ANSA1_POLY_FFT mat[ANSA1_L + 1][ANSA1_L + 1];
} ANSA1_MAT_FFT;

typedef struct {
  ANSA1_POLY_32 mat[ANSA1_L + 1][ANSA1_L + 1];
} ANSA1_MAT_32;

int ansa1_gram(ANSA1_MAT_FFT *out, const ANSA1_MAT_FFT *a, const uint64_t dim,
                const uint64_t n);

#else
typedef struct {
  ANSA1_POLY_32 mat[ANSA1_L + 1][ANSA1_L + 1];
} ANSA1_MAT_32;
#endif
#endif
