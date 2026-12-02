#include "ansa_hash.h"
#include "fft.h"
#include "ansa_masked_fpr.h"
#include "ansa_antrag_bridge.h"
#include "ansa_antrag_internal.h"
#include "kgc_internal.h"
#include "ntt.h"

#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#ifndef ANTRAG_D
#define ANTRAG_D ANSA1_N
#endif

#ifndef ANTRAG_Q
#define ANTRAG_Q ANSA1_Q
#endif

#define ANSA1_ANTRAG_CDT_SIZE 13

#ifndef ANSA1_ANTRAG_POWER_HARDEN_EXTRACT
#define ANSA1_ANTRAG_POWER_HARDEN_EXTRACT 0
#endif

#ifndef ANSA1_ANTRAG_EM_HARDEN_EXTRACT
#define ANSA1_ANTRAG_EM_HARDEN_EXTRACT 0
#endif

#define ANSA1_ANTRAG_HPRR20_ACCEPT 1

#if ANSA1_ANTRAG_POWER_HARDEN_EXTRACT != 0 && \
    ANSA1_ANTRAG_POWER_HARDEN_EXTRACT != 1
#error "ANSA1_ANTRAG_POWER_HARDEN_EXTRACT must be 0 or 1"
#endif

#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT != 0 && \
    ANSA1_ANTRAG_EM_HARDEN_EXTRACT != 1
#error "ANSA1_ANTRAG_EM_HARDEN_EXTRACT must be 0 or 1"
#endif

static const uint64_t ansa1_antrag_cdt[ANSA1_ANTRAG_CDT_SIZE] = {
    8714550203572485459ULL, 15167461245424710305ULL, 17787379758939858126ULL,
    18370611690584600047ULL, 18441801233867722595ULL, 18446565681127995604ULL,
    18446740516879622458ULL, 18446744034665246449ULL, 18446744073474018229ULL,
    18446744073708771597ULL, 18446744073709550198ULL, 18446744073709551614ULL,
    18446744073709551615ULL};


#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L) && \
    !defined(__STDC_NO_THREADS__)
#define ANSA1_ANTRAG_THREAD_LOCAL _Thread_local
#else
#define ANSA1_ANTRAG_THREAD_LOCAL __thread
#endif

typedef struct {
  ANSA1_POLY_FFT b10;
  ANSA1_POLY_FFT b11;
  ANSA1_POLY_FFT b20;
  ANSA1_POLY_FFT b21;
  ANSA1_POLY_FFT gso_b10;
  ANSA1_POLY_FFT gso_b11;
  ANSA1_POLY_FFT gso_b20;
  ANSA1_POLY_FFT gso_b21;
  ANSA1_POLY_FFT beta10;
  ANSA1_POLY_FFT beta11;
  ANSA1_POLY_FFT beta20;
  ANSA1_POLY_FFT beta21;
  ANSA1_POLY_FFT sigma1;
  ANSA1_POLY_FFT sigma2;
#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT
  ANSA1_MASKED_POLY_FFT mb10;
  ANSA1_MASKED_POLY_FFT mb11;
  ANSA1_MASKED_POLY_FFT mb20;
  ANSA1_MASKED_POLY_FFT mb21;
  ANSA1_MASKED_POLY_FFT mbeta10;
  ANSA1_MASKED_POLY_FFT mbeta11;
  ANSA1_MASKED_POLY_FFT mbeta20;
  ANSA1_MASKED_POLY_FFT mbeta21;
  ANSA1_MASKED_POLY_FFT msigma1;
  ANSA1_MASKED_POLY_FFT msigma2;
#endif
} ansa1_antrag_extract_ansa_secret;

typedef struct {
  int alg;
  int valid;
  int status;
  int pad;
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES];
  ansa1_antrag_extract_ansa_secret sk;
} ansa1_antrag_extract_ansa_cache;

static int ansa1_antrag_extract_cache_valid(
    const ansa1_antrag_extract_ansa_cache *cache) {
  return cache != NULL && cache->alg == ANSA1_TRAPDOOR_IMPL_ANTRAG &&
         cache->valid && cache->status == 0;
}


static ANSA1_ANTRAG_THREAD_LOCAL ansa1_antrag_extract_ansa_cache
    ansa1_antrag_extract_ansa_cache_state;

static int ansa1_antrag_basis_equal(const ANSA1_MAT_32 *a,
                                     const ANSA1_MAT_32 *b) {
  return memcmp(a, b, sizeof(*a)) == 0;
}

static void ansa1_antrag_basis2hash(
    unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES],
    const ANSA1_MAT_32 *basis) {
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES + 1U];
  uint32_t basis_len;

  basis_bytes[0] = (unsigned char)'B';
  basis_len = ansa1_decode_mat64(basis_bytes + 1U, basis);
  SHA3_512(basis_hash, basis_bytes, basis_len + 1U);
  ansa_clean(basis_bytes, sizeof(basis_bytes));
}

static void ansa1_antrag_ansa_fft_from_coeff_array(ANSA1_POLY_FFT *dst,
                                                      const int32_t *src) {
  uint32_t i;

  for (i = 0; i < ANSA1_N; i++) {
    dst->poly[i] = (double)src[i];
  }
  ansa1_fft(dst, ANSA1_N);
}

static void ansa1_antrag_ansa_fft_from_coeff_poly(ANSA1_POLY_FFT *dst,
                                                     const ANSA1_POLY_32 *src) {
  ansa1_antrag_ansa_fft_from_coeff_array(dst, src->poly);
}

//32K for u, v, e
static void ansa1_antrag_normaldist(ANSA1_POLY_FFT *dst) {
  static const uint64_t mask53 = 0x1FFFFFFFFFFFFFULL;
  static const double two_pi = 2.0 * M_PI;
  static const double pow2m53 = 0x1p-53;
  static const double pow2m54 = 0x1p-54;
  uint64_t u[ANTRAG_D / 2];	//8K
  uint64_t v[ANTRAG_D / 2];	//8K
  uint64_t e[ANTRAG_D];		//16K
  double a[ANTRAG_D / 2];
  double b[ANTRAG_D / 2];
  uint32_t i;

  (void)ansa1_antrag_randombytes((uint8_t *)u, sizeof(u));
  (void)ansa1_antrag_randombytes((uint8_t *)v, sizeof(v));
  (void)ansa1_antrag_randombytes((uint8_t *)e, sizeof(e));

  for (i = 0; i < ANTRAG_D / 2; i++) {
    const double uf =
        two_pi * (double)(u[i] & mask53) * pow2m53;
    double vf = 0.5 + (double)(v[i] & mask53) * pow2m54;
    int geom;
    double radius;

    if (e[2 * i] == 0) {
      geom = 63 + ffsll((long long)e[2 * i + 1]);
    } else {
      geom = ffsll((long long)e[2 * i]) - 1;
    }
    radius = sqrt(ANTRAG_D * (M_LN2 * (double)geom - log(vf)));
    a[i] = radius * cos(uf);
    b[i] = radius * sin(uf);
  }

  for (i = 0; i < ANSA1_N / 2; i++) {
    const uint32_t k = i >> 1;
    double complex z;

    if ((i & 1U) == 0U) {
      z = a[k] + I * a[k + ANSA1_N / 4];
    } else {
      z = b[k] + I * b[k + ANSA1_N / 4];
    }
    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = conj(z);
  }

  ansa_clean(e, sizeof(e));
  ansa_clean(v, sizeof(v));
  ansa_clean(u, sizeof(u));
  ansa_clean(b, sizeof(b));
  ansa_clean(a, sizeof(a));
}

static int ansa1_antrag_base_sampler_u64(const uint64_t r) {
  int res = 0;
  uint32_t i;

#if ANSA1_ANTRAG_POWER_HARDEN_EXTRACT
  uint8_t cmp[ANSA1_ANTRAG_CDT_SIZE];

  for (i = 0; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    cmp[i] = (uint8_t)(r >= ansa1_antrag_cdt[i]);
  }
  for (i = 0; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    res += (int)(cmp[i] & 1U);
  }
  ansa_clean(cmp, sizeof(cmp));
#else
  for (i = 0; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    res += (int)(r >= ansa1_antrag_cdt[i]);
  }
#endif
  return res;
}

/*
 * Falcon Round3/HPRR20-style lazy Bernoulli sampler for exp(-x). ANTRAG uses
 * the fixed-width inner sampler at sigma = R, so the scale factor is 1.
 */
static uint64_t ansa1_antrag_hprr20_expm_p63(const double x) {
  static const double two63 = 9223372036854775808.0;
  double y;

  y = 0.000000002073772366009083061987;
  y = 0.000000025299506379442070029551 - y * x;
  y = 0.000000275607356160477811864927 - y * x;
  y = 0.000002755586350219122514855659 - y * x;
  y = 0.000024801566833585381209939524 - y * x;
  y = 0.000198412739277311890541063977 - y * x;
  y = 0.001388888894063186997887560103 - y * x;
  y = 0.008333333327800835146903501993 - y * x;
  y = 0.041666666666110491190622155955 - y * x;
  y = 0.166666666666984014666397229121 - y * x;
  y = 0.500000000000019206858326015208 - y * x;
  y = 0.999999999999994892974086724280 - y * x;
  y = 1.000000000000000000000000000000 - y * x;
  return (uint64_t)(y * two63);
}

static uint64_t ansa1_antrag_rng_get64(void) {
  uint64_t x;

  (void)ansa1_antrag_randombytes((uint8_t *)&x, sizeof(x));
  return x;
}

static uint8_t ansa1_antrag_rng_get8(void) {
  uint8_t x;

  (void)ansa1_antrag_randombytes(&x, sizeof(x));
  return x;
}

static uint8_t ansa1_antrag_hprr20_random_u8(void) {
  return ansa1_antrag_rng_get8();
}

static uint64_t ansa1_antrag_hprr20_berexp_threshold(double x) {
  static const double log2 = 0.69314718055994530941723212146;
  static const double inv_log2 = 1.4426950408889634073599246810;
  int s;
  double r;
  uint32_t sw;

  if (!(x >= 0.0)) {
    x = 0.0;
  }

  s = (int)(x * inv_log2);
  r = x - (double)s * log2;
  sw = (uint32_t)s;
  sw ^= (sw ^ 63U) & (uint32_t)-((63U - sw) >> 31);
  s = (int)sw;

  return ((ansa1_antrag_hprr20_expm_p63(r) << 1) - 1U) >> s;
}

static int ansa1_antrag_hprr20_berexp_with_threshold(uint64_t z) {
  uint32_t w;
  int i;

  i = 64;
  do {
    i -= 8;
    w = (uint32_t)ansa1_antrag_hprr20_random_u8() -
        ((uint32_t)(z >> i) & 0xFFU);
  } while (!w && i > 0);
  return (int)(w >> 31);
}

#if !ANSA1_ANTRAG_POWER_HARDEN_EXTRACT
static int ansa1_antrag_hprr20_berexp(double x) {
  return ansa1_antrag_hprr20_berexp_with_threshold(
      ansa1_antrag_hprr20_berexp_threshold(x));
}
#endif

#if ANSA1_ANTRAG_POWER_HARDEN_EXTRACT
#define ANSA1_ANTRAG_POWER_CANDIDATES 4U
#define ANSA1_ANTRAG_POWER_Z0_COUNT (ANSA1_ANTRAG_CDT_SIZE + 1U)

static const uint8_t ansa1_antrag_power_sign_table[16] = {
    2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2, 2, 1, 1, 2};

static uint64_t ansa1_antrag_ct_mask_u32_eq(uint32_t a, uint32_t b) {
  uint32_t x = a ^ b;
  uint64_t mask;

  x |= (uint32_t)(0U - x);
  mask = (uint64_t)(0U - (uint32_t)((x >> 31) ^ 1U));
  return mask | (mask << 32);
}

static int ansa1_antrag_ct_select_i32(int oldv, int newv, uint64_t mask) {
  const uint32_t m = (uint32_t)mask;
  const uint32_t x = (uint32_t)oldv;
  const uint32_t y = (uint32_t)newv;

  return (int)(x ^ ((x ^ y) & m));
}

static uint64_t ansa1_antrag_ct_select_u64(uint64_t oldv, uint64_t newv,
                                           uint64_t mask) {
  return oldv ^ ((oldv ^ newv) & mask);
}

static int ansa1_antrag_power_base_sampler(void) {
  return ansa1_antrag_base_sampler_u64(ansa1_antrag_rng_get64());
}

static void ansa1_antrag_power_compute_tables(
    uint64_t threshold[2][ANSA1_ANTRAG_POWER_Z0_COUNT],
    int z_rel[2][ANSA1_ANTRAG_POWER_Z0_COUNT], const double frac) {
  static const double inv_2r2 =
      1.0 / (2.0 * ANSA1_ANTRAG_R * ANSA1_ANTRAG_R);
  uint32_t z0;

  for (z0 = 0; z0 < ANSA1_ANTRAG_POWER_Z0_COUNT; z0++) {
    const int z0_i = (int)z0;
    const double z0_sq = (double)(z0_i * z0_i);
    double z_minus_u;
    double x;

    z_rel[0][z0] = -z0_i;
    z_minus_u = (double)z_rel[0][z0] - frac;
    x = (z_minus_u * z_minus_u - z0_sq) * inv_2r2;
    threshold[0][z0] = ansa1_antrag_hprr20_berexp_threshold(x);

    z_rel[1][z0] = z0_i + 1;
    z_minus_u = (double)z_rel[1][z0] - frac;
    x = (z_minus_u * z_minus_u - z0_sq) * inv_2r2;
    threshold[1][z0] = ansa1_antrag_hprr20_berexp_threshold(x);
  }
}

static int ansa1_antrag_sampler_z_power_hardened(const double u) {
  const double uf_d = floor(u);
  const int uf = (int)uf_d;
  const double frac = u - uf_d;

  for (;;) {
    uint64_t threshold[2][ANSA1_ANTRAG_POWER_Z0_COUNT];
    int z_rel_table[2][ANSA1_ANTRAG_POWER_Z0_COUNT];
    int z0_candidate[ANSA1_ANTRAG_POWER_CANDIDATES];
    uint64_t selected_threshold = 0;
    int selected_z0 = 0;
    int selected_z_rel = 0;
    uint8_t selector;
    uint8_t sign_code;
    uint32_t i;
    uint32_t sign_idx;
    uint32_t z0_idx;

    sign_code =
        ansa1_antrag_power_sign_table[ansa1_antrag_rng_get8() & 0x0FU];
    selector = ansa1_antrag_rng_get8();
    z0_idx = (uint32_t)(selector & (ANSA1_ANTRAG_POWER_CANDIDATES - 1U));

    for (i = 0; i < ANSA1_ANTRAG_POWER_CANDIDATES; i++) {
      const uint64_t mask = ansa1_antrag_ct_mask_u32_eq(i, z0_idx);

      z0_candidate[i] = ansa1_antrag_power_base_sampler();
      selected_z0 =
          ansa1_antrag_ct_select_i32(selected_z0, z0_candidate[i], mask);
    }

    ansa1_antrag_power_compute_tables(threshold, z_rel_table, frac);
    for (sign_idx = 0; sign_idx < 2U; sign_idx++) {
      const uint32_t sign_code_i = sign_idx + 1U;
      const uint64_t sign_mask =
          ansa1_antrag_ct_mask_u32_eq(sign_code_i, (uint32_t)sign_code);
      uint32_t z0;

      for (z0 = 0; z0 < ANSA1_ANTRAG_POWER_Z0_COUNT; z0++) {
        const uint64_t z0_mask =
            ansa1_antrag_ct_mask_u32_eq(z0, (uint32_t)selected_z0);
        const uint64_t mask = sign_mask & z0_mask;

        selected_threshold = ansa1_antrag_ct_select_u64(
            selected_threshold, threshold[sign_idx][z0], mask);
        selected_z_rel = ansa1_antrag_ct_select_i32(
            selected_z_rel, z_rel_table[sign_idx][z0], mask);
      }
    }

    ansa_clean(z0_candidate, sizeof(z0_candidate));
    ansa_clean(z_rel_table, sizeof(z_rel_table));
    ansa_clean(threshold, sizeof(threshold));

    if (ansa1_antrag_hprr20_berexp_with_threshold(selected_threshold)) {
      return uf + selected_z_rel;
    }
  }
}
#else
static int ansa1_antrag_base_sampler(void) {
  return ansa1_antrag_base_sampler_u64(ansa1_antrag_rng_get64());
}
#endif

static int ansa1_antrag_sampler_z(const double u) {
#if ANSA1_ANTRAG_POWER_HARDEN_EXTRACT
  return ansa1_antrag_sampler_z_power_hardened(u);
#else
  const int uf = (int)floor(u);

  for (;;) {
    const uint8_t entropy = ansa1_antrag_rng_get8();
    uint32_t i;

    for (i = 0; i < 8; i++) {
      const int z0 = ansa1_antrag_base_sampler();
      const int b = (entropy >> i) & 1;
      const int z = (2 * b - 1) * z0 + b + uf;
      const double x = (((double)(z - u) * (double)(z - u)) -
                        (double)(z0 * z0)) /
                       (2.0 * ANSA1_ANTRAG_R * ANSA1_ANTRAG_R);

      if (ansa1_antrag_hprr20_berexp(x)) {
        return z;
      }
    }
  }
#endif
}

int ansa1_antrag_sampler_selfcheck(void) {
  static const long double tol = 1e-12L;
  static const int tail_limit = 64;
  const long double sigma = (long double)ANSA1_ANTRAG_R;
  long double obs[ANSA1_ANTRAG_CDT_SIZE + 1];
  long double target_prefix = 0.0L;
  long double target_sum = 0.0L;
  uint32_t i;

  if (sigma <= 0.0L) {
    return 1;
  }
#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT
  if (ansa1_masked_fpr_selftest() != 0) {
    return 1;
  }
#endif
  if (ansa1_antrag_cdt[0] == 0ULL) {
    return 1;
  }
  for (i = 1; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    if (ansa1_antrag_cdt[i] < ansa1_antrag_cdt[i - 1]) {
      return 1;
    }
  }

  for (i = 0; i < (uint32_t)tail_limit; i++) {
    const long double k = (long double)i;
    target_sum += expl(-(k * k) / (2.0L * sigma * sigma));
  }
  if (!(target_sum > 0.0L)) {
    return 1;
  }

  obs[0] = (long double)ansa1_antrag_cdt[0] * 0x1p-64L;
  for (i = 1; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    obs[i] = (long double)(ansa1_antrag_cdt[i] - ansa1_antrag_cdt[i - 1]) * 0x1p-64L;
  }
  obs[ANSA1_ANTRAG_CDT_SIZE] =
      1.0L - (long double)ansa1_antrag_cdt[ANSA1_ANTRAG_CDT_SIZE - 1] * 0x1p-64L;

  for (i = 0; i < ANSA1_ANTRAG_CDT_SIZE; i++) {
    const long double k = (long double)i;
    const long double target =
        expl(-(k * k) / (2.0L * sigma * sigma)) / target_sum;

    target_prefix += target;
    if (fabsl(obs[i] - target) > tol) {
      return 1;
    }
  }

  if (fabsl(obs[ANSA1_ANTRAG_CDT_SIZE] - (1.0L - target_prefix)) > tol) {
    return 1;
  }
  return 0;
}

static int ansa1_antrag_sample_discrete_gauss(ANSA1_POLY_FFT *dst,
                                                       const ANSA1_POLY_FFT *src) {
  uint32_t i;

  if (dst != src) {
    memcpy(dst, src, sizeof(*dst));
  }
  ansa1_ifft(dst, ANSA1_N);
  for (i = 0; i < ANSA1_N; i++) {
    dst->poly[i] = (double)ansa1_antrag_sampler_z(creal(dst->poly[i]));
  }
  ansa1_fft(dst, ANSA1_N);
  return 1;
}

#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT
static void ansa1_antrag_ansa_masked_fft_from_poly(
    ANSA1_MASKED_POLY_FFT *dst, const ANSA1_POLY_FFT *src) {
  ansa1_masked_fft_from_poly(dst, src);
}

static void ansa1_antrag_ansa_masked_fft_to_poly(
    ANSA1_POLY_FFT *dst, const ANSA1_MASKED_POLY_FFT *src) {
  ansa1_masked_fft_to_poly(dst, src);
}

static void ansa1_antrag_ansa_masked_fft_add_inplace(
    ANSA1_MASKED_POLY_FFT *dst, const ANSA1_MASKED_POLY_FFT *rhs) {
  ansa1_masked_fft_add_inplace(dst, rhs);
}

static void ansa1_antrag_ansa_masked_fft_sub_inplace(
    ANSA1_MASKED_POLY_FFT *dst, const ANSA1_MASKED_POLY_FFT *rhs) {
  ansa1_masked_fft_sub_inplace(dst, rhs);
}

static void ansa1_antrag_ansa_masked_fft_pointwise_mul(
    ANSA1_MASKED_POLY_FFT *dst, const ANSA1_MASKED_POLY_FFT *lhs,
    const ANSA1_MASKED_POLY_FFT *rhs) {
  ansa1_masked_fft_pointwise_mul(dst, lhs, rhs);
}
#else
static void ansa1_antrag_ansa_fft_add_inplace(ANSA1_POLY_FFT *dst,
                                                 const ANSA1_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double complex z = dst->poly[i] + rhs->poly[i];

    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = conj(z);
  }
}

static void ansa1_antrag_ansa_fft_sub_inplace(ANSA1_POLY_FFT *dst,
                                                 const ANSA1_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double complex z = dst->poly[i] - rhs->poly[i];

    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = conj(z);
  }
}

static void ansa1_antrag_ansa_fft_pointwise_mul(
    ANSA1_POLY_FFT *dst, const ANSA1_POLY_FFT *lhs,
    const ANSA1_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double complex z = lhs->poly[i] * rhs->poly[i];

    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = conj(z);
	    }
	}
#endif

static int ansa1_antrag_ansa_secret_from_basis(
    ansa1_antrag_extract_ansa_secret *sk, const ANSA1_MAT_32 *basis) {
  const double sigma_sq = ansa1_sigma_l[ANSA1_L] * ansa1_sigma_l[ANSA1_L];
  uint32_t i;

  memset(sk, 0, sizeof(*sk));
  ansa1_antrag_ansa_fft_from_coeff_poly(&sk->b10, &basis->mat[0][0]);	//fft
  ansa1_antrag_ansa_fft_from_coeff_poly(&sk->b11, &basis->mat[0][1]);
  ansa1_antrag_ansa_fft_from_coeff_poly(&sk->b20, &basis->mat[1][0]);
  ansa1_antrag_ansa_fft_from_coeff_poly(&sk->b21, &basis->mat[1][1]);

  memcpy(&sk->gso_b10, &sk->b10, sizeof(sk->gso_b10));
  memcpy(&sk->gso_b11, &sk->b11, sizeof(sk->gso_b11));
  memcpy(&sk->gso_b20, &sk->b20, sizeof(sk->gso_b20));
  memcpy(&sk->gso_b21, &sk->b21, sizeof(sk->gso_b21));

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double denom =
        creal(sk->b10.poly[i] * conj(sk->b10.poly[i]) +
              sk->b11.poly[i] * conj(sk->b11.poly[i]));
    double complex mu;

    if (denom <= 0.0) {
      return ANSA1_ANTRAG_EXTRACT_FALLBACK_TO_FALCON;
    }
    mu = (sk->b20.poly[i] * conj(sk->b10.poly[i]) +
          sk->b21.poly[i] * conj(sk->b11.poly[i])) /
         denom;
    sk->gso_b20.poly[i] -= mu * sk->b10.poly[i];
    sk->gso_b21.poly[i] -= mu * sk->b11.poly[i];
    sk->gso_b20.poly[ANSA1_N - 1 - i] = conj(sk->gso_b20.poly[i]);
    sk->gso_b21.poly[ANSA1_N - 1 - i] = conj(sk->gso_b21.poly[i]);
  }

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double norm1 =
        creal(sk->gso_b10.poly[i] * conj(sk->gso_b10.poly[i]) +
              sk->gso_b11.poly[i] * conj(sk->gso_b11.poly[i]));
    const double norm2 =
        creal(sk->gso_b20.poly[i] * conj(sk->gso_b20.poly[i]) +
              sk->gso_b21.poly[i] * conj(sk->gso_b21.poly[i]));
    double sigma1_sq;
    double sigma2_sq;

    if (norm1 <= 0.0 || norm2 <= 0.0) {
      return ANSA1_ANTRAG_EXTRACT_FALLBACK_TO_FALCON;
    }
    if (sigma_sq <= ANSA1_ANTRAG_R_SQUARE * norm1 ||
        sigma_sq <= ANSA1_ANTRAG_R_SQUARE * norm2) {
      return ANSA1_ANTRAG_EXTRACT_FALLBACK_TO_FALCON;
    }

    sk->beta10.poly[i] = conj(sk->gso_b10.poly[i]) / norm1;
    sk->beta11.poly[i] = conj(sk->gso_b11.poly[i]) / norm1;
    sk->beta20.poly[i] = conj(sk->gso_b20.poly[i]) / norm2;
    sk->beta21.poly[i] = conj(sk->gso_b21.poly[i]) / norm2;
    sk->beta10.poly[ANSA1_N - 1 - i] = conj(sk->beta10.poly[i]);
    sk->beta11.poly[ANSA1_N - 1 - i] = conj(sk->beta11.poly[i]);
    sk->beta20.poly[ANSA1_N - 1 - i] = conj(sk->beta20.poly[i]);
    sk->beta21.poly[ANSA1_N - 1 - i] = conj(sk->beta21.poly[i]);

    sigma1_sq = sigma_sq / norm1 - ANSA1_ANTRAG_R_SQUARE;
    sigma2_sq = sigma_sq / norm2 - ANSA1_ANTRAG_R_SQUARE;
    if (sigma1_sq < 0.0) {
      sigma1_sq = 0.0;
    }
    if (sigma2_sq < 0.0) {
      sigma2_sq = 0.0;
    }
    sk->sigma1.poly[i] = sqrt(sigma1_sq);
    sk->sigma2.poly[i] = sqrt(sigma2_sq);
    sk->sigma1.poly[ANSA1_N - 1 - i] = sk->sigma1.poly[i];
	    sk->sigma2.poly[ANSA1_N - 1 - i] = sk->sigma2.poly[i];
	  }

#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mb10, &sk->b10);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mb11, &sk->b11);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mb20, &sk->b20);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mb21, &sk->b21);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mbeta10, &sk->beta10);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mbeta11, &sk->beta11);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mbeta20, &sk->beta20);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->mbeta21, &sk->beta21);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->msigma1, &sk->sigma1);
  ansa1_antrag_ansa_masked_fft_from_poly(&sk->msigma2, &sk->sigma2);
#endif

	  return 0;
	}

static const ansa1_antrag_extract_ansa_secret *
ansa1_antrag_prepare_extract_ansa_secret(const ANSA1_MAT_32 *basis,
                                           int *status) {
  ansa1_antrag_extract_ansa_cache *cache =
      &ansa1_antrag_extract_ansa_cache_state;

  if (cache->valid && ansa1_antrag_basis_equal(&cache->basis, basis)) {
    *status = cache->status;
    if (cache->status != 0) {
      return NULL;
    }
    return &cache->sk;
  }

  if (cache->valid && cache->status == 0) {
    ansa_clean(&cache->sk, sizeof(cache->sk));
  }
  memcpy(&cache->basis, basis, sizeof(cache->basis));
  cache->status = ansa1_antrag_ansa_secret_from_basis(&cache->sk, basis);
  if (cache->status != 0) {
    ansa_clean(&cache->sk, sizeof(cache->sk));
  }
  cache->valid = 1;

  *status = cache->status;
  if (cache->status != 0) {
    return NULL;
  }
  return &cache->sk;
}

#include "encode.h"
int ansa1_keyload_antrag_prec(void **master_prvkey, ANSA1_POLY_32 *h,
					   const unsigned char *basis_bytes, const unsigned char *h_bytes){				   
	ansa1_antrag_extract_ansa_cache *cache = malloc(sizeof(ansa1_antrag_extract_ansa_cache));
	if (cache == NULL) {
	  return -1;
	}
	memset(cache, 0, sizeof(*cache));
	ansa1_encode_mat64(&cache->basis, basis_bytes);
	cache->status = ansa1_antrag_ansa_secret_from_basis(&cache->sk, &cache->basis);
	if (cache->status != 0) {
	  ansa_clean(cache, sizeof(*cache));
	  free(cache);
	  cache = NULL;
	  return -1;
	}
	else{
		ansa1_encode_poly_nm(h, h_bytes);
		memcpy(&cache->h, h, sizeof(cache->h));
		if (ansa1_public_key_hash(cache->pkh, h) != 0) {
		  ansa_clean(cache, sizeof(*cache));
		  free(cache);
		  return -1;
		}
		ansa1_antrag_basis2hash(cache->basis_hash, &cache->basis);
		cache->valid = 1;		
	}
	cache->alg = ANSA1_TRAPDOOR_IMPL_ANTRAG;
	*(void **) master_prvkey = cache;
	return 0;
}

void ansa1_master_prvkey_free_antrag(void *master_prvkey) {
  if (master_prvkey == NULL) {
    return;
  }
  ansa_clean(master_prvkey, sizeof(ansa1_antrag_extract_ansa_cache));
  free(master_prvkey);
}

static int ansa1_antrag_ansa_sample_fft(ANSA1_POLY_FFT *dst,
                                           const ANSA1_POLY_FFT *src) {
  return ansa1_antrag_sample_discrete_gauss(dst, src);
}

static int ansa1_antrag_ansa_sampler(
    const ansa1_antrag_extract_ansa_secret *sk, const ANSA1_POLY_32 *a_time,
    ANSA1_POLY_FFT *v0_fft, ANSA1_POLY_FFT *v1_fft,
    const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]) {
#if ANSA1_ANTRAG_EM_HARDEN_EXTRACT
  ANSA1_POLY_FFT c1_fft;
  ANSA1_POLY_FFT y1_fft;
  ANSA1_POLY_FFT y2_fft;
  ANSA1_POLY_FFT d_fft;
  ANSA1_POLY_FFT x1_fft;
  ANSA1_POLY_FFT x2_fft;
  ANSA1_MASKED_POLY_FFT mc1_fft;
  ANSA1_MASKED_POLY_FFT mc2_fft;
  ANSA1_MASKED_POLY_FFT my1_fft;
  ANSA1_MASKED_POLY_FFT my2_fft;
  ANSA1_MASKED_POLY_FFT md_fft;
  ANSA1_MASKED_POLY_FFT mtmp_fft;
  ANSA1_MASKED_POLY_FFT mx1_fft;
  ANSA1_MASKED_POLY_FFT mx2_fft;
  ANSA1_MASKED_POLY_FFT mv0_fft;
  ANSA1_MASKED_POLY_FFT mv1_fft;
  unsigned char seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES + 1U];
  int ok = 1;

  ansa1_antrag_ansa_fft_from_coeff_poly(&c1_fft, a_time);
  ansa1_antrag_ansa_masked_fft_from_poly(&mc1_fft, &c1_fft);
  memset(&mc2_fft, 0, sizeof(mc2_fft));

  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 0;
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ansa1_antrag_normaldist(&y1_fft);

  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 1;
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ansa1_antrag_normaldist(&y2_fft);

  ansa1_antrag_ansa_masked_fft_from_poly(&my1_fft, &y1_fft);
  ansa1_antrag_ansa_masked_fft_from_poly(&my2_fft, &y2_fft);
  ansa1_antrag_ansa_masked_fft_pointwise_mul(&my1_fft, &my1_fft, &sk->msigma1);
  ansa1_antrag_ansa_masked_fft_pointwise_mul(&my2_fft, &my2_fft, &sk->msigma2);

  ansa1_antrag_ansa_masked_fft_pointwise_mul(&md_fft, &mc1_fft, &sk->mbeta20);
  ansa1_antrag_ansa_masked_fft_sub_inplace(&md_fft, &my2_fft);

  ansa1_antrag_ansa_masked_fft_to_poly(&d_fft, &md_fft);
  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 3;
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ok &= ansa1_antrag_ansa_sample_fft(&x2_fft, &d_fft);
  ansa1_antrag_ansa_masked_fft_from_poly(&mx2_fft, &x2_fft);

  ansa1_antrag_ansa_masked_fft_pointwise_mul(&mv0_fft, &mx2_fft, &sk->mb20);
  ansa1_antrag_ansa_masked_fft_pointwise_mul(&mv1_fft, &mx2_fft, &sk->mb21);
  ansa1_antrag_ansa_masked_fft_sub_inplace(&mc1_fft, &mv0_fft);
  ansa1_antrag_ansa_masked_fft_sub_inplace(&mc2_fft, &mv1_fft);

  ansa1_antrag_ansa_masked_fft_pointwise_mul(&md_fft, &mc1_fft, &sk->mbeta10);
  ansa1_antrag_ansa_masked_fft_pointwise_mul(&mtmp_fft, &mc2_fft, &sk->mbeta11);
  ansa1_antrag_ansa_masked_fft_add_inplace(&md_fft, &mtmp_fft);
  ansa1_antrag_ansa_masked_fft_sub_inplace(&md_fft, &my1_fft);

  ansa1_antrag_ansa_masked_fft_to_poly(&d_fft, &md_fft);
  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 2;
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ok &= ansa1_antrag_ansa_sample_fft(&x1_fft, &d_fft);
  ansa1_antrag_rng_reset();
  ansa1_antrag_ansa_masked_fft_from_poly(&mx1_fft, &x1_fft);

  ansa1_antrag_ansa_masked_fft_pointwise_mul(&mtmp_fft, &mx1_fft, &sk->mb10);
  ansa1_antrag_ansa_masked_fft_add_inplace(&mv0_fft, &mtmp_fft);
  ansa1_antrag_ansa_masked_fft_pointwise_mul(&mtmp_fft, &mx1_fft, &sk->mb11);
  ansa1_antrag_ansa_masked_fft_add_inplace(&mv1_fft, &mtmp_fft);

  ansa1_antrag_ansa_masked_fft_to_poly(v0_fft, &mv0_fft);
  ansa1_antrag_ansa_masked_fft_to_poly(v1_fft, &mv1_fft);

  ansa_clean(&mv1_fft, sizeof(mv1_fft));
  ansa_clean(&mv0_fft, sizeof(mv0_fft));
  ansa_clean(&mx2_fft, sizeof(mx2_fft));
  ansa_clean(&mx1_fft, sizeof(mx1_fft));
  ansa_clean(&mtmp_fft, sizeof(mtmp_fft));
  ansa_clean(&md_fft, sizeof(md_fft));
  ansa_clean(&my2_fft, sizeof(my2_fft));
  ansa_clean(&my1_fft, sizeof(my1_fft));
  ansa_clean(&mc2_fft, sizeof(mc2_fft));
  ansa_clean(&mc1_fft, sizeof(mc1_fft));
  ansa_clean(&x2_fft, sizeof(x2_fft));
  ansa_clean(&x1_fft, sizeof(x1_fft));
  ansa_clean(&d_fft, sizeof(d_fft));
  ansa_clean(&y2_fft, sizeof(y2_fft));
  ansa_clean(&y1_fft, sizeof(y1_fft));
  ansa_clean(&c1_fft, sizeof(c1_fft));
  ansa_clean(seeds, sizeof(seeds));
  return ok;
#else
  ANSA1_POLY_FFT c1_fft;
  ANSA1_POLY_FFT c2_fft;
  ANSA1_POLY_FFT y1_fft;
  ANSA1_POLY_FFT y2_fft;
  ANSA1_POLY_FFT d_fft;
  ANSA1_POLY_FFT tmp_fft;
  ANSA1_POLY_FFT x1_fft;
  ANSA1_POLY_FFT x2_fft;
  unsigned char seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES + 1U];
  int ok = 1;

  ansa1_antrag_ansa_fft_from_coeff_poly(&c1_fft, a_time);
  memset(&c2_fft, 0, sizeof(c2_fft));

  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 0;	//seed||0 for y1
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ansa1_antrag_normaldist(&y1_fft);	//y1 sample from gs	32K random
  
  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 1;	//seed||1 for y2
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ansa1_antrag_normaldist(&y2_fft);	//y2 sample from gs	32K random
  
  ansa1_antrag_ansa_fft_pointwise_mul(&y1_fft, &y1_fft, &sk->sigma1);
  ansa1_antrag_ansa_fft_pointwise_mul(&y2_fft, &y2_fft, &sk->sigma2);

  ansa1_antrag_ansa_fft_pointwise_mul(&d_fft, &c1_fft, &sk->beta20);
  ansa1_antrag_ansa_fft_sub_inplace(&d_fft, &y2_fft);

  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 3;	//seed||3 for x2
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ok &= ansa1_antrag_ansa_sample_fft(&x2_fft, &d_fft);	//x2 sample from gs

  ansa1_antrag_ansa_fft_pointwise_mul(v0_fft, &x2_fft, &sk->b20);
  ansa1_antrag_ansa_fft_pointwise_mul(v1_fft, &x2_fft, &sk->b21);
  ansa1_antrag_ansa_fft_sub_inplace(&c1_fft, v0_fft);
  ansa1_antrag_ansa_fft_sub_inplace(&c2_fft, v1_fft);

  ansa1_antrag_ansa_fft_pointwise_mul(&d_fft, &c1_fft, &sk->beta10);
  ansa1_antrag_ansa_fft_pointwise_mul(&tmp_fft, &c2_fft, &sk->beta11);
  ansa1_antrag_ansa_fft_add_inplace(&d_fft, &tmp_fft);
  ansa1_antrag_ansa_fft_sub_inplace(&d_fft, &y1_fft);
  
  memcpy(seeds, seed, ANSA1_ANTRAG_EXTRACT_SEED_BYTES);
  seeds[ANSA1_ANTRAG_EXTRACT_SEED_BYTES] = 2;	//seed||2 for x1
  ansa1_antrag_rng_seed(seeds, sizeof(seeds));
  ok &= ansa1_antrag_ansa_sample_fft(&x1_fft, &d_fft);	//x1 sample from gs
  ansa1_antrag_rng_reset();	//reset

  ansa1_antrag_ansa_fft_pointwise_mul(&tmp_fft, &x1_fft, &sk->b10);
  ansa1_antrag_ansa_fft_add_inplace(v0_fft, &tmp_fft);
  ansa1_antrag_ansa_fft_pointwise_mul(&tmp_fft, &x1_fft, &sk->b11);
  ansa1_antrag_ansa_fft_add_inplace(v1_fft, &tmp_fft);

  ansa_clean(&x2_fft, sizeof(x2_fft));
  ansa_clean(&x1_fft, sizeof(x1_fft));
  ansa_clean(&tmp_fft, sizeof(tmp_fft));
  ansa_clean(&d_fft, sizeof(d_fft));
  ansa_clean(&y2_fft, sizeof(y2_fft));
  ansa_clean(&y1_fft, sizeof(y1_fft));
  ansa_clean(&c2_fft, sizeof(c2_fft));
  ansa_clean(&c1_fft, sizeof(c1_fft));
  ansa_clean(seeds, sizeof(seeds));
  return ok;
#endif
}

static int32_t ansa1_antrag_round_to_i32(const double x) {
  return (int32_t)llrint(x);
}

static int32_t ansa1_antrag_center_mod_q(const int64_t x) {
  int64_t r = x % (int64_t)ANSA1_Q;
  const int64_t bias = ((int64_t)ANSA1_Q - 1) / 2;

  if (r > bias) {
    r -= (int64_t)ANSA1_Q;
  } else if (r < -bias) {
    r += (int64_t)ANSA1_Q;
  }
  return (int32_t)r;
}

static int ansa1_antrag_extract_ansa_internal(
    ANSA1_POLY_32 *t, const ansa1_antrag_extract_ansa_secret *sk, const ANSA1_POLY_32 *a_time,
    const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]) {//a in time domain
  ANSA1_POLY_FFT v0_fft;
  ANSA1_POLY_FFT v1_fft;
  ANSA1_POLY_FFT v1_time;
  int status = 0;
  uint32_t i;

  if (!ansa1_antrag_ansa_sampler(sk, a_time, &v0_fft, &v1_fft, seed)) {
    status = 1;
  }

  memcpy(&v1_time, &v1_fft, sizeof(v1_time));
  ansa1_ifft(&v1_time, ANSA1_N);
  for (i = 0; i < ANSA1_N; i++) {
    const int32_t v1_i = ansa1_antrag_round_to_i32(creal(v1_time.poly[i]));

    t[0].poly[i] = ansa1_antrag_center_mod_q(-(int64_t)v1_i);
  }

  ansa1_ntt(&t[0]);

  ansa_clean(&v1_time, sizeof(v1_time));
  ansa_clean(&v1_fft, sizeof(v1_fft));
  ansa_clean(&v0_fft, sizeof(v0_fft));
  return status;
}

int ansa1_antrag_extract_ibe_poly(ANSA1_POLY_32 *t,
                                   const ANSA1_MAT_32 *basis,
                                   const ANSA1_POLY_32 *a,
                                   const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]) {
  int status; 								   
  const ansa1_antrag_extract_ansa_secret *sk = ansa1_antrag_prepare_extract_ansa_secret(basis, &status);
  if (status != 0) {
  	return status;
  }									

  return ansa1_antrag_extract_ansa_internal(t, sk, a, seed);
}

int ansa1_antrag_extract_ibe_poly_prec(
    ANSA1_POLY_32 *t, const void *master_prvkey, const ANSA1_POLY_32 *a,
    const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]) {
  const ansa1_antrag_extract_ansa_cache *cache =
      (const ansa1_antrag_extract_ansa_cache *)master_prvkey;
  const ansa1_antrag_extract_ansa_secret *sk;

  if (!ansa1_antrag_extract_cache_valid(cache)) {
    return -1;
  }
  sk = &cache->sk;
  return ansa1_antrag_extract_ansa_internal(t, sk, a, seed);
}
