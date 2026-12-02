#include "fastrandombytes.h"
#include "fft.h"
#include "ansa_antrag_bridge.h"
#include "ansa_antrag_internal.h"
#include "ntt.h"
#include "red.h"

#include <complex.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

#if ANSA2_Q != 8380417LL
#error "ansa2_antrag_keygen currently supports only ANSA2_Q == 8380417"
#endif

#ifndef ANSA2_ANTRAG_XI
#define ANSA2_ANTRAG_XI 0.9
#endif

typedef int32_t ansa2_antrag_small_t;
typedef int32_t ansa2_antrag_large_t;

static double ansa2_antrag_keygen_alpha(void) {
  return 1.17;
}

static void ansa2_antrag_keygen_frand(double *r, uint64_t *buf,
                                       const size_t n) {
  static const double pow2m64 = 0x1p-64;

  ansa2_fastrandombytes((unsigned char *)buf,
                         (unsigned long long)(n * sizeof(uint64_t)));
  for (size_t i = 0; i < n; i++) {
    r[i] = (double)buf[i] * pow2m64;
  }
}

/*
 * ANSA2 keeps the full conjugate-symmetric FFT vector, while Antrag's
 * annular sampler works over the first N/2 embedding classes. Populate the
 * missing half explicitly so that ansa2_ifft() lands back in the real
 * coefficient domain.
 */
static void ansa2_antrag_keygen_set_pair(ANSA2_POLY_FFT *fft,
                                          const size_t idx,
                                          const double complex value) {
  fft->poly[idx] = value;
  fft->poly[ANSA2_N - 1 - idx] = conj(value);
}

static int ansa2_antrag_keygen_decode_odd(
    ansa2_antrag_small_t out[ANSA2_N], const ANSA2_POLY_FFT *coeffs) {
  uint8_t parity = 0;
  int64_t alt = 0;
  size_t worst = 0;
  double maxdiff = -1.0;

  for (size_t i = 0; i < ANSA2_N; i++) {
    const double x = creal(coeffs->poly[i]);
    const int64_t xi = llrint(x);
    const double diff = fabs(x - (double)xi);

    if (xi < INT32_MIN || xi > INT32_MAX) {
      return 0;
    }
    parity ^= (uint8_t)xi;
    if (diff > maxdiff) {
      maxdiff = diff;
      worst = i;
      alt = (x > (double)xi) ? (xi + 1) : (xi - 1);
    }
    out[i] = (ansa2_antrag_small_t)xi;
  }

  if ((parity & 1u) == 0) {
    if (alt < INT32_MIN || alt > INT32_MAX) {
      return 0;
    }
    out[worst] = (ansa2_antrag_small_t)alt;
  }
  return 1;
}

static int ansa2_antrag_keygen_ntru_equation_ok(
    const int32_t f[ANSA2_N], const int32_t g[ANSA2_N],
    const int32_t F[ANSA2_N], const int32_t G[ANSA2_N]) {
  __int128 acc[ANSA2_N];

  memset(acc, 0, sizeof(acc));
  for (size_t i = 0; i < ANSA2_N; i++) {
    for (size_t j = 0; j < ANSA2_N; j++) {
      const __int128 term =
          (__int128)f[i] * (__int128)G[j] -
          (__int128)g[i] * (__int128)F[j];
      const size_t k = i + j;

      if (k >= ANSA2_N) {
        acc[k - ANSA2_N] -= term;
      } else {
        acc[k] += term;
      }
    }
  }

  if (acc[0] != (__int128)ANSA2_Q) {
    ansa_clean(acc, sizeof(acc));
    return 0;
  }
  for (size_t i = 1; i < ANSA2_N; i++) {
    if (acc[i] != 0) {
      ansa_clean(acc, sizeof(acc));
      return 0;
    }
  }
  ansa_clean(acc, sizeof(acc));
  return 1;
}

int ansa2_antrag_keygen(ANSA2_MAT_32 *basis, ANSA2_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out) {
  const double alpha = ansa2_antrag_keygen_alpha();
  const double xi = ANSA2_ANTRAG_XI;
  const double alow =
      0.5 * (alpha + 1.0 / alpha) - 0.5 * xi * (alpha - 1.0 / alpha);
  const double ahigh =
      0.5 * (alpha + 1.0 / alpha) + 0.5 * xi * (alpha - 1.0 / alpha);
  const double qlow = (double)ANSA2_Q * alow * alow;
  const double qhigh = (double)ANSA2_Q * ahigh * ahigh;
  const double qlow2 = (double)ANSA2_Q / (alpha * alpha);
  const double qhigh2 = (double)ANSA2_Q * alpha * alpha;
  double r[2 * ANSA2_N];
  uint64_t rbuf[2 * ANSA2_N];
  ANSA2_POLY_FFT f_fft;
  ANSA2_POLY_FFT g_fft;
  ANSA2_POLY_32 f;
  ANSA2_POLY_32 g;
  ANSA2_POLY_32 F;
  ANSA2_POLY_32 G;
  uint8_t tmp[32 * ANSA2_N];
  uint64_t attempts = 0;

  memset(&f_fft, 0, sizeof(f_fft));
  memset(&g_fft, 0, sizeof(g_fft));
  memset(&f, 0, sizeof(f));
  memset(&g, 0, sizeof(g));
  memset(&F, 0, sizeof(F));
  memset(&G, 0, sizeof(G));
  memset(tmp, 0, sizeof(tmp));
  ansa2_fastrandombytes_setseed(seed, 32);

  for (;;) {
    int accept = 1;

    attempts++;
    memset(&f_fft, 0, sizeof(f_fft));
    memset(&g_fft, 0, sizeof(g_fft));
    ansa2_antrag_keygen_frand(r, rbuf, 2 * ANSA2_N);
    for (size_t i = 0; i < ANSA2_N / 2; i++) {
      const double z = sqrt(qlow + (qhigh - qlow) * r[i]);
      const double af = z * cos((M_PI / 2.0) * r[i + ANSA2_N / 2]);
      const double ag = z * sin((M_PI / 2.0) * r[i + ANSA2_N / 2]);
      const double theta_f = 2.0 * M_PI * r[i + ANSA2_N];
      const double theta_g = 2.0 * M_PI * r[i + 3 * ANSA2_N / 2];

      ansa2_antrag_keygen_set_pair(
          &f_fft, i, af * (cos(theta_f) + I * sin(theta_f)));
      ansa2_antrag_keygen_set_pair(
          &g_fft, i, ag * (cos(theta_g) + I * sin(theta_g)));
    }

    ansa2_ifft(&f_fft, ANSA2_N);
    ansa2_ifft(&g_fft, ANSA2_N);
    if (!ansa2_antrag_keygen_decode_odd(f.poly, &f_fft) ||
        !ansa2_antrag_keygen_decode_odd(g.poly, &g_fft)) {
      continue;
    }

    for (size_t i = 0; i < ANSA2_N; i++) {
      f_fft.poly[i] = (double)f.poly[i];
      g_fft.poly[i] = (double)g.poly[i];
    }
    ansa2_fft(&f_fft, ANSA2_N);
    ansa2_fft(&g_fft, ANSA2_N);
    for (size_t i = 0; i < ANSA2_N / 2; i++) {
      const double f_abs = cabs(f_fft.poly[i]);
      const double g_abs = cabs(g_fft.poly[i]);
      const double zi = f_abs * f_abs + g_abs * g_abs;

      if (zi < qlow2 || zi > qhigh2) {
        accept = 0;
        break;
      }
    }
    if (!accept) {
      continue;
    }

    {
      ANSA2_POLY_32 f_ntt;
      ANSA2_POLY_32 g_ntt;

      memcpy(&f_ntt, &f, sizeof(f_ntt));
      memcpy(&g_ntt, &g, sizeof(g_ntt));
      ansa2_ntt(&f_ntt);
      ansa2_ntt(&g_ntt);
      for (size_t i = 0; i < ANSA2_N; i++) {
        if (f_ntt.poly[i] == 0) {
          accept = 0;
          break;
        }
        h->poly[i] = ansa2_ntt_domain_div_coeff(g_ntt.poly[i], f_ntt.poly[i]);
      }
      ansa_clean(&f_ntt, sizeof(f_ntt));
      ansa_clean(&g_ntt, sizeof(g_ntt));
    }
    if (!accept) {
      continue;
    }

    if (!ansa2_antrag_solve_ntru(F.poly, G.poly, f.poly, g.poly, tmp)) {
      continue;
    }
    if (!ansa2_antrag_keygen_ntru_equation_ok(f.poly, g.poly, F.poly,
                                              G.poly)) {
      continue;
    }

    for (size_t i = 0; i < ANSA2_N; i++) {
      basis->mat[0][0].poly[i] = g.poly[i];
      basis->mat[0][1].poly[i] = -f.poly[i];
      basis->mat[1][0].poly[i] = G.poly[i];
      basis->mat[1][1].poly[i] = -F.poly[i];
    }
    break;
  }

  ansa2_fastrandombytes_reset();
  if (attempts_out != NULL) {
    *attempts_out = attempts;
  }

  ansa_clean(tmp, sizeof(tmp));
  ansa_clean(&G, sizeof(G));
  ansa_clean(&F, sizeof(F));
  ansa_clean(&g, sizeof(g));
  ansa_clean(&f, sizeof(f));
  ansa_clean(&g_fft, sizeof(g_fft));
  ansa_clean(&f_fft, sizeof(f_fft));
  ansa_clean(rbuf, sizeof(rbuf));
  ansa_clean(r, sizeof(r));
  return 0;
}
