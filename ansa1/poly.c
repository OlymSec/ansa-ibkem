/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Polynomial arithmetic          *
 * ****************************** */

#include "poly.h"
#include "param.h"
#include <stdint.h>
#include <stdlib.h>

#include <gmp.h>

/* Karatsuba multiplication on mpz_t arrays. */
static int karatsuba_zz(mpz_t *out, const mpz_t *a, const mpz_t *b,
                        const uint64_t n) {
  uint64_t i, j;
  uint64_t n2 = n >> 1;

  if (n <= 16) {
    for (i = 0; i < (n << 1); i++) {
      mpz_set_ui(out[i], 0);
    }

    for (i = 0; i < n; i++) {
      for (j = 0; j < n; j++) {
        mpz_addmul(out[i + j], a[i], b[j]);
      }
    }
    return 0;
  } else {
    int ret = 0;
    mpz_t *ax = NULL;
    mpz_t *bx = NULL;
    mpz_t *axbx = NULL;

    ax = malloc(sizeof(mpz_t) * n2);
    if (!ax) {
      return 1;
    }
    bx = malloc(sizeof(mpz_t) * n2);
    if (!bx) {
      ansa_safe_free(ax, sizeof(mpz_t) * n2);
      return 1;
    }
    axbx = malloc(sizeof(mpz_t) * n);
    if (!axbx) {
      ansa_safe_free(bx, sizeof(mpz_t) * n2);
      ansa_safe_free(ax, sizeof(mpz_t) * n2);
      return 1;
    }

    for (i = 0; i < n2; i++) {
      mpz_inits(ax[i], bx[i], axbx[i], axbx[i + n2], NULL);

      mpz_add(ax[i], a[i], a[i + n2]);
      mpz_add(bx[i], b[i], b[i + n2]);
    }

    if (karatsuba_zz(out, a, b, n2) ||
        karatsuba_zz(out + n, a + n2, b + n2, n2) ||
        karatsuba_zz(axbx, ax, bx, n2)) {
      ret = 1;
    } else {
      for (i = 0; i < n; i++) {
        mpz_sub(axbx[i], axbx[i], out[i]);
        mpz_sub(axbx[i], axbx[i], out[i + n]);
      }

      for (i = 0; i < n; i++) {
        mpz_add(out[i + n2], out[i + n2], axbx[i]);
      }
    }

    for (i = 0; i < n2; i++) {
      mpz_clears(ax[i], bx[i], axbx[i], axbx[i + n2], NULL);
    }

    ansa_safe_free(axbx, sizeof(mpz_t) * n);
    ansa_safe_free(bx, sizeof(mpz_t) * n2);
    ansa_safe_free(ax, sizeof(mpz_t) * n2);
    return ret;
  }
}

/* Polynomial multiplication over Z[x] / (x^ANSA1_N + 1) */
int ansa1_poly_mul_zz(ANSA1_POLY_Z *out, const ANSA1_POLY_Z *a, const ANSA1_POLY_Z *b,
                       const uint64_t n) {
  int ret = 0;
  mpz_t *tmp = NULL;

  uint64_t i;

  tmp = malloc(sizeof(mpz_t) * (n << 1));
  if (!tmp) {
    return 1;
  }

  for (i = 0; i < (n << 1); i++) {
    mpz_init(tmp[i]);
  }

  if (karatsuba_zz(tmp, a->poly, b->poly, n)) {
    ret = 1;
  } else {
    for (i = 0; i < n; i++) {
      mpz_sub(out->poly[i], tmp[i], tmp[i + n]);
    }
  }

  for (i = 0; i < (n << 1); i++) {
    mpz_safe_clear(tmp[i]);
  }

  ansa_safe_free(tmp, sizeof(mpz_t) * (n << 1));
  return ret;
}
