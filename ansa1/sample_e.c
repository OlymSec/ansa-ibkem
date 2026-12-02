/* Scalar KEM error sampler. */

#include "sample_z.h"
#include "fastrandombytes.h"
#include "param.h"
#include "red.h"

#include <stdint.h>

#ifndef ANSA1_SAMPLE_E_BIT_LOOP
#define ANSA1_SAMPLE_E_BIT_LOOP 0
#endif

static inline int32_t ansa1_sample_e_byte_diff(const unsigned char a,
                                               const unsigned char b) {
#if ANSA1_SAMPLE_E_BIT_LOOP
  int32_t x = 0;
  uint64_t j;

  for (j = 0; j < 8; j++) {
    x += ((a >> j) & 0x1) - ((b >> j) & 0x1);
  }
  return x;
#else
  return (int32_t)__builtin_popcount((unsigned int)a) -
         (int32_t)__builtin_popcount((unsigned int)b);
#endif
}

void ansa1_sample_e(ANSA1_POLY_32 *out) {
  unsigned char r[ANSA1_N << 1];
  uint64_t i;

  ansa1_fastrandombytes(r, ANSA1_N << 1);

  for (i = 0; i < ANSA1_N; i++) {
    const uint64_t j = i << 1;
    out->poly[i] = ansa1_sample_e_byte_diff(r[j], r[j + 1]);
  }
}

void ansa1_sample_e_nonnegative(ANSA1_POLY_32 *out) {
  unsigned char r[ANSA1_N << 1];
  uint64_t i;

  ansa1_fastrandombytes(r, ANSA1_N << 1);

  for (i = 0; i < ANSA1_N; i++) {
    const uint64_t j = i << 1;
    const int32_t x = ansa1_sample_e_byte_diff(r[j], r[j + 1]);
    out->poly[i] = (int32_t)ansa1_con_add((uint64_t)x, ANSA1_Q);
  }
}
