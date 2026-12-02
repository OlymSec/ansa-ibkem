#ifndef ANSA2_MASKED_FPR_H
#define ANSA2_MASKED_FPR_H

#include <complex.h>
#include <stdint.h>

#include "poly.h"

#ifndef ANSA2_MASKED_FPR_SHARES
#define ANSA2_MASKED_FPR_SHARES 2U
#endif

#if ANSA2_MASKED_FPR_SHARES < 2U
#error "ANSA2_MASKED_FPR_SHARES must be at least 2"
#endif

typedef uint64_t ansa2_fpr;

typedef struct {
  uint64_t share[ANSA2_MASKED_FPR_SHARES];
} ansa2_masked_fpr;

typedef struct {
  ansa2_masked_fpr re;
  ansa2_masked_fpr im;
} ansa2_masked_fpc;

typedef struct {
  ansa2_masked_fpc poly[ANSA2_N];
} ANSA2_MASKED_POLY_FFT;

void ansa2_masked_fpr_from_double(ansa2_masked_fpr *dst, double x);
double ansa2_masked_fpr_to_double(const ansa2_masked_fpr *src);
void ansa2_masked_fpr_refresh(ansa2_masked_fpr *x);
void ansa2_masked_fpr_add(ansa2_masked_fpr *dst, const ansa2_masked_fpr *x,
                          const ansa2_masked_fpr *y);
void ansa2_masked_fpr_sub(ansa2_masked_fpr *dst, const ansa2_masked_fpr *x,
                          const ansa2_masked_fpr *y);
void ansa2_masked_fpr_mul(ansa2_masked_fpr *dst, const ansa2_masked_fpr *x,
                          const ansa2_masked_fpr *y);
void ansa2_masked_fpr_neg(ansa2_masked_fpr *dst, const ansa2_masked_fpr *x);

void ansa2_masked_fpc_from_complex(ansa2_masked_fpc *dst, double complex x);
double complex ansa2_masked_fpc_to_complex(const ansa2_masked_fpc *src);
void ansa2_masked_fpc_add(ansa2_masked_fpc *dst, const ansa2_masked_fpc *x,
                          const ansa2_masked_fpc *y);
void ansa2_masked_fpc_sub(ansa2_masked_fpc *dst, const ansa2_masked_fpc *x,
                          const ansa2_masked_fpc *y);
void ansa2_masked_fpc_mul(ansa2_masked_fpc *dst, const ansa2_masked_fpc *x,
                          const ansa2_masked_fpc *y);

void ansa2_masked_fft_from_poly(ANSA2_MASKED_POLY_FFT *dst,
                                const ANSA2_POLY_FFT *src);
void ansa2_masked_fft_to_poly(ANSA2_POLY_FFT *dst,
                              const ANSA2_MASKED_POLY_FFT *src);
void ansa2_masked_fft_refresh(ANSA2_MASKED_POLY_FFT *x);
void ansa2_masked_fft_add_inplace(ANSA2_MASKED_POLY_FFT *dst,
                                  const ANSA2_MASKED_POLY_FFT *rhs);
void ansa2_masked_fft_sub_inplace(ANSA2_MASKED_POLY_FFT *dst,
                                  const ANSA2_MASKED_POLY_FFT *rhs);
void ansa2_masked_fft_pointwise_mul(ANSA2_MASKED_POLY_FFT *dst,
                                    const ANSA2_MASKED_POLY_FFT *lhs,
                                    const ANSA2_MASKED_POLY_FFT *rhs);

int ansa2_masked_fpr_selftest(void);

#endif
