/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * FFT                            *
 * ****************************** */

#ifndef _FFT_H
#define _FFT_H

#include "poly.h"
#include <stdint.h>

void ansa2_fft_init();

void ansa2_fft_reduce_k(ANSA2_POLY_FFT_HIGH *a, const uint64_t n);
void ansa2_ifft_reduce_k(ANSA2_POLY_FFT_HIGH *a, const uint64_t n);
void ansa2_fft(ANSA2_POLY_FFT *a, const uint64_t n);
void ansa2_ifft(ANSA2_POLY_FFT *a, const uint64_t n);
void ansa2_split_fft(ANSA2_POLY_FFT *f0, ANSA2_POLY_FFT *f1, const ANSA2_POLY_FFT *a, const uint64_t n);
void ansa2_merge_fft(ANSA2_POLY_FFT *a, const ANSA2_POLY_FFT *f0, const ANSA2_POLY_FFT *f1,
               const uint64_t n);
void ansa2_split_fft_r(ANSA2_POLY_R *f0, ANSA2_POLY_FFT *f1, const ANSA2_POLY_R *a, const uint64_t n);

#endif
