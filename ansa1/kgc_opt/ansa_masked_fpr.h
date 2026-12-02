#ifndef ANSA1_MASKED_FPR_H
#define ANSA1_MASKED_FPR_H

#include <complex.h>
#include <stdint.h>

#include "poly.h"

#ifndef ANSA1_MASKED_FPR_SHARES
#define ANSA1_MASKED_FPR_SHARES 2U
#endif

#if ANSA1_MASKED_FPR_SHARES < 2U
#error "ANSA1_MASKED_FPR_SHARES must be at least 2"
#endif

typedef uint64_t ansa1_fpr;

typedef struct {
  uint64_t share[ANSA1_MASKED_FPR_SHARES];
} ansa1_masked_fpr;

typedef struct {
  ansa1_masked_fpr re;
  ansa1_masked_fpr im;
} ansa1_masked_fpc;

typedef struct {
  ansa1_masked_fpc poly[ANSA1_N];
} ANSA1_MASKED_POLY_FFT;

void ansa1_masked_fpr_from_double(ansa1_masked_fpr *dst, double x);
double ansa1_masked_fpr_to_double(const ansa1_masked_fpr *src);
void ansa1_masked_fpr_refresh(ansa1_masked_fpr *x);
void ansa1_masked_fpr_add(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y);
void ansa1_masked_fpr_sub(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y);
void ansa1_masked_fpr_mul(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y);
void ansa1_masked_fpr_neg(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x);

void ansa1_masked_fpc_from_complex(ansa1_masked_fpc *dst, double complex x);
double complex ansa1_masked_fpc_to_complex(const ansa1_masked_fpc *src);
void ansa1_masked_fpc_add(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y);
void ansa1_masked_fpc_sub(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y);
void ansa1_masked_fpc_mul(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y);

void ansa1_masked_fft_from_poly(ANSA1_MASKED_POLY_FFT *dst,
                                const ANSA1_POLY_FFT *src);
void ansa1_masked_fft_to_poly(ANSA1_POLY_FFT *dst,
                              const ANSA1_MASKED_POLY_FFT *src);
void ansa1_masked_fft_refresh(ANSA1_MASKED_POLY_FFT *x);
void ansa1_masked_fft_add_inplace(ANSA1_MASKED_POLY_FFT *dst,
                                  const ANSA1_MASKED_POLY_FFT *rhs);
void ansa1_masked_fft_sub_inplace(ANSA1_MASKED_POLY_FFT *dst,
                                  const ANSA1_MASKED_POLY_FFT *rhs);
void ansa1_masked_fft_pointwise_mul(ANSA1_MASKED_POLY_FFT *dst,
                                    const ANSA1_MASKED_POLY_FFT *lhs,
                                    const ANSA1_MASKED_POLY_FFT *rhs);

int ansa1_masked_fpr_selftest(void);

#endif
