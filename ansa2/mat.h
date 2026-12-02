/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Matrice arithmetic             *
 * ****************************** */

#ifndef ANSA2_MAT_H
#define ANSA2_MAT_H

#include "param.h"
#include "poly.h"

#ifdef ANSA_LIB

typedef struct {
  ANSA2_POLY_FFT mat[ANSA2_L + 1][ANSA2_L + 1];
} ANSA2_MAT_FFT;

typedef struct {
  ANSA2_POLY_32 mat[ANSA2_L + 1][ANSA2_L + 1];
} ANSA2_MAT_32;

int ansa2_gram(ANSA2_MAT_FFT *out, const ANSA2_MAT_FFT *a, const uint64_t dim,
                const uint64_t n);

#else
typedef struct {
  ANSA2_POLY_32 mat[ANSA2_L + 1][ANSA2_L + 1];
} ANSA2_MAT_32;
#endif
#endif
