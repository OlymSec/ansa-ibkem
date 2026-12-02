/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Lattice Gaussian sampler       *
 * ****************************** */

#ifndef _SAMPLE_FFT_H
#define _SAMPLE_FFT_H

#include "mat.h"
#include <stdint.h>

int ansa2_fft_ldl(ANSA2_MAT_FFT *tree_root, ANSA2_POLY_FFT *tree_dim2, const ANSA2_MAT_FFT *g,
                   const uint64_t dim, const double sigma);
int ansa2_sample_preimage(ANSA2_POLY_FFT *s, const ANSA2_MAT_FFT *b, const ANSA2_MAT_FFT *tree_root,
                           const ANSA2_POLY_FFT *tree_dim2, const ANSA2_POLY_FFT *c,
                           const uint64_t dim, const uint64_t is_extract);

#endif
