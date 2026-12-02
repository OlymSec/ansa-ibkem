/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * FFT                            *
 * ****************************** */

#ifndef _FFT_H
#define _FFT_H

#include "poly.h"
#include <stdint.h>

void ansa1_fft_init();

void ansa1_fft_reduce_k(ANSA1_POLY_FFT_HIGH *a, const uint64_t n);
void ansa1_ifft_reduce_k(ANSA1_POLY_FFT_HIGH *a, const uint64_t n);
void ansa1_fft(ANSA1_POLY_FFT *a, const uint64_t n);
void ansa1_ifft(ANSA1_POLY_FFT *a, const uint64_t n);
void ansa1_split_fft(ANSA1_POLY_FFT *f0, ANSA1_POLY_FFT *f1, const ANSA1_POLY_FFT *a, const uint64_t n);
void ansa1_merge_fft(ANSA1_POLY_FFT *a, const ANSA1_POLY_FFT *f0, const ANSA1_POLY_FFT *f1,
               const uint64_t n);
void ansa1_split_fft_r(ANSA1_POLY_R *f0, ANSA1_POLY_FFT *f1, const ANSA1_POLY_R *a, const uint64_t n);

#endif
