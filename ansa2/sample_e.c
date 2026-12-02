/* Scalar KEM error sampler. */

#include "sample_z.h"
#include "fastrandombytes.h"
#include "param.h"

#include <stdint.h>

void ansa2_sample_e(ANSA2_POLY_32 *out) {
  unsigned char r[ANSA2_N << 1];
  uint64_t i;
  uint64_t j;

  ansa2_fastrandombytes(r, ANSA2_N << 1);

  for (i = 0; i < ANSA2_N; i++) {
    out->poly[i] = 0;
    for (j = 0; j < 8; j++) {
      out->poly[i] +=
          ((r[i << 1] >> j) & 0x1) - ((r[(i << 1) + 1] >> j) & 0x1);
    }
  }
}
