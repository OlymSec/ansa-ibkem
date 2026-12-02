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

#if ANSA1_Q != 8380417LL
#error "ansa1_antrag_keygen currently supports only ANSA1_Q == 8380417"
#endif

#ifndef ANSA1_ANTRAG_XI
#define ANSA1_ANTRAG_XI 0.9
#endif

typedef int32_t ansa1_antrag_small_t;
typedef int32_t ansa1_antrag_large_t;

static double ansa1_antrag_keygen_alpha(void) {
#if ANSA1_N == 1024
  return 1.17;
#else
#error "Unsupported ANSA1_N for Antrag keygen"
#endif
}

static void ansa1_antrag_keygen_frand(double *r, uint64_t *buf,
                                       const size_t n) {
  static const double pow2m64 = 0x1p-64;

  ansa1_fastrandombytes((unsigned char *)buf,
                         (unsigned long long)(n * sizeof(uint64_t)));
  for (size_t i = 0; i < n; i++) {
    r[i] = (double)buf[i] * pow2m64;
  }
}

/*
 * ANSA1 keeps the full conjugate-symmetric FFT vector, while Antrag's
 * annular sampler works over the first N/2 embedding classes. Populate the
 * missing half explicitly so that ansa1_ifft() lands back in the real
 * coefficient domain.
 */
static void ansa1_antrag_keygen_set_pair(ANSA1_POLY_FFT *fft,
                                          const size_t idx,
                                          const double complex value) {
  fft->poly[idx] = value;
  fft->poly[ANSA1_N - 1 - idx] = conj(value);
}

static int ansa1_antrag_keygen_decode_odd(
    ansa1_antrag_small_t out[ANSA1_N], const ANSA1_POLY_FFT *coeffs) {
  uint8_t parity = 0;
  int64_t alt = 0;
  size_t worst = 0;
  double maxdiff = -1.0;

  for (size_t i = 0; i < ANSA1_N; i++) {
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
    out[i] = (ansa1_antrag_small_t)xi;
  }

  if ((parity & 1u) == 0) {
    if (alt < INT32_MIN || alt > INT32_MAX) {
      return 0;
    }
    out[worst] = (ansa1_antrag_small_t)alt;
  }
  return 1;
}

static int ansa1_antrag_keygen_ntru_equation_ok(
    const int32_t f[ANSA1_N], const int32_t g[ANSA1_N],
    const int32_t F[ANSA1_N], const int32_t G[ANSA1_N]) {
  __int128 acc[ANSA1_N];

  memset(acc, 0, sizeof(acc));
  for (size_t i = 0; i < ANSA1_N; i++) {
    for (size_t j = 0; j < ANSA1_N; j++) {
      const __int128 term =
          (__int128)f[i] * (__int128)G[j] -
          (__int128)g[i] * (__int128)F[j];
      const size_t k = i + j;

      if (k >= ANSA1_N) {
        acc[k - ANSA1_N] -= term;
      } else {
        acc[k] += term;
      }
    }
  }

  if (acc[0] != (__int128)ANSA1_Q) {
    ansa_clean(acc, sizeof(acc));
    return 0;
  }
  for (size_t i = 1; i < ANSA1_N; i++) {
    if (acc[i] != 0) {
      ansa_clean(acc, sizeof(acc));
      return 0;
    }
  }
  ansa_clean(acc, sizeof(acc));
  return 1;
}

int ansa1_antrag_keygen(ANSA1_MAT_32 *basis, ANSA1_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out) {
  const double alpha = ansa1_antrag_keygen_alpha();
  const double xi = ANSA1_ANTRAG_XI;
  const double alow =
      0.5 * (alpha + 1.0 / alpha) - 0.5 * xi * (alpha - 1.0 / alpha);
  const double ahigh =
      0.5 * (alpha + 1.0 / alpha) + 0.5 * xi * (alpha - 1.0 / alpha);
  const double qlow = (double)ANSA1_Q * alow * alow;
  const double qhigh = (double)ANSA1_Q * ahigh * ahigh;
  const double qlow2 = (double)ANSA1_Q / (alpha * alpha);
  const double qhigh2 = (double)ANSA1_Q * alpha * alpha;
  double r[2 * ANSA1_N];
  uint64_t rbuf[2 * ANSA1_N];
  ANSA1_POLY_FFT f_fft;
  ANSA1_POLY_FFT g_fft;
  ANSA1_POLY_32 f;
  ANSA1_POLY_32 g;
  ANSA1_POLY_32 F;
  ANSA1_POLY_32 G;
  uint8_t tmp[32 * ANSA1_N];
  uint64_t attempts = 0;

  memset(&f_fft, 0, sizeof(f_fft));
  memset(&g_fft, 0, sizeof(g_fft));
  memset(&f, 0, sizeof(f));
  memset(&g, 0, sizeof(g));
  memset(&F, 0, sizeof(F));
  memset(&G, 0, sizeof(G));
  memset(tmp, 0, sizeof(tmp));
  ansa1_fastrandombytes_setseed(seed, 32);

  for (;;) {
    int accept = 1;

    attempts++;
    memset(&f_fft, 0, sizeof(f_fft));
    memset(&g_fft, 0, sizeof(g_fft));
    ansa1_antrag_keygen_frand(r, rbuf, 2 * ANSA1_N);
    for (size_t i = 0; i < ANSA1_N / 2; i++) {
      const double z = sqrt(qlow + (qhigh - qlow) * r[i]);
      const double af = z * cos((M_PI / 2.0) * r[i + ANSA1_N / 2]);
      const double ag = z * sin((M_PI / 2.0) * r[i + ANSA1_N / 2]);
      const double theta_f = 2.0 * M_PI * r[i + ANSA1_N];
      const double theta_g = 2.0 * M_PI * r[i + 3 * ANSA1_N / 2];

      ansa1_antrag_keygen_set_pair(
          &f_fft, i, af * (cos(theta_f) + I * sin(theta_f)));
      ansa1_antrag_keygen_set_pair(
          &g_fft, i, ag * (cos(theta_g) + I * sin(theta_g)));
    }

    ansa1_ifft(&f_fft, ANSA1_N);
    ansa1_ifft(&g_fft, ANSA1_N);
    if (!ansa1_antrag_keygen_decode_odd(f.poly, &f_fft) ||
        !ansa1_antrag_keygen_decode_odd(g.poly, &g_fft)) {
      continue;
    }

    for (size_t i = 0; i < ANSA1_N; i++) {
      f_fft.poly[i] = (double)f.poly[i];
      g_fft.poly[i] = (double)g.poly[i];
    }
    ansa1_fft(&f_fft, ANSA1_N);
    ansa1_fft(&g_fft, ANSA1_N);
    for (size_t i = 0; i < ANSA1_N / 2; i++) {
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
      ANSA1_POLY_32 f_ntt;
      ANSA1_POLY_32 g_ntt;

      memcpy(&f_ntt, &f, sizeof(f_ntt));
      memcpy(&g_ntt, &g, sizeof(g_ntt));
      ansa1_ntt(&f_ntt);
      ansa1_ntt(&g_ntt);
      for (size_t i = 0; i < ANSA1_N; i++) {
        if (f_ntt.poly[i] == 0) {
          accept = 0;
          break;
        }
        h->poly[i] = ansa1_ntt_domain_div_coeff(g_ntt.poly[i], f_ntt.poly[i]);
      }
      ansa_clean(&f_ntt, sizeof(f_ntt));
      ansa_clean(&g_ntt, sizeof(g_ntt));
    }
    if (!accept) {
      continue;
    }

    if (!ansa1_antrag_solve_ntru(F.poly, G.poly, f.poly, g.poly, tmp)) {
      continue;
    }
    if (!ansa1_antrag_keygen_ntru_equation_ok(f.poly, g.poly, F.poly,
                                              G.poly)) {
      continue;
    }

    for (size_t i = 0; i < ANSA1_N; i++) {
      basis->mat[0][0].poly[i] = g.poly[i];
      basis->mat[0][1].poly[i] = -f.poly[i];
      basis->mat[1][0].poly[i] = G.poly[i];
      basis->mat[1][1].poly[i] = -F.poly[i];
    }
    break;
  }

  ansa1_fastrandombytes_reset();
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
