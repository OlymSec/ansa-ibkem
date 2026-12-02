/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Polynomial arithmetic          *
 * ****************************** */

#ifndef ANSA1_POLY_H
#define ANSA1_POLY_H

#include "param.h"

#include <stdint.h>

#include <gmp.h>
#include <mpc.h>

#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#ifdef ANSA_LIB
#include <complex.h>
typedef struct {
  double complex poly[ANSA1_N];
} ANSA1_POLY_FFT;

typedef struct {
  mpc_t poly[ANSA1_N];
} ANSA1_POLY_FFT_HIGH;

typedef struct {
  mpz_t poly[ANSA1_N];
} ANSA1_POLY_Z;

#define ansa_clean(ptr, size)	memset(ptr, 0, size)

#define ansa_safe_free(ptr, size)	do{ if ((ptr) != NULL) { ansa_clean(ptr, size); free(ptr); } }while(0)
#define mpz_safe_clear(r)	do{ ansa_clean(r->_mp_d, r->_mp_alloc * sizeof(mp_limb_t)); mpz_clear(r);}while(0)

typedef struct {
  int32_t poly[ANSA1_N];
} ANSA1_POLY_32;

typedef struct {
  double poly[ANSA1_N];
} ANSA1_POLY_R;

static inline void ansa1_poly_z_init(ANSA1_POLY_Z *a, const uint64_t n) {
  uint64_t i;

  for (i = 0; i < n; i++) {
    mpz_init(a->poly[i]);
  }
}

static inline void ansa1_poly_z_clear(ANSA1_POLY_Z *a, const uint64_t n) {
  uint64_t i;

  for (i = 0; i < n; i++) {
    mpz_clear(a->poly[i]);
  }
}

static inline void ansa1_poly_fft_init_high(ANSA1_POLY_FFT_HIGH *a, const uint64_t n) {
  uint64_t i;

  for (i = 0; i < n; i++) {
    mpc_init2(a->poly[i], ANSA1_REDUCE_K_PREC);
  }
}

static inline void ansa1_poly_fft_clear_high(ANSA1_POLY_FFT_HIGH *a, const uint64_t n) {
  uint64_t i;

  for (i = 0; i < n; i++) {
    mpc_clear(a->poly[i]);
  }
}

int ansa1_poly_mul_zz(ANSA1_POLY_Z *out, const ANSA1_POLY_Z *a, const ANSA1_POLY_Z *b,
                       const uint64_t n);
#else

typedef struct {
  int32_t poly[ANSA1_N];
} ANSA1_POLY_32;
#endif

#endif
