#include "ansa_antrag_bridge.h"
#include "encode.h"
#include "fft.h"
#include "id2poly.h"
#include "kgc.h"
#include "ntt.h"
#include "red.h"

#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define PROFILE_ID_BYTES 32U
#define PROFILE_DEFAULT_KEYS 8U
#define PROFILE_DEFAULT_IDS_PER_KEY 256U
#define PROFILE_KAPPA 40U

typedef struct {
  uint64_t samples;
  uint64_t coeff_count;
  long double coeff_sum;
  long double coeff_sq_sum;
  long double coeff_abs_sum;
  long double s0_l2_sum;
  long double t_l2_sum;
  long double witness_l2_sum;
  int32_t max_abs;
  uint64_t relation_bad_samples;
  int32_t relation_max_abs;
} PROFILE_STATS;

static uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z;

  *state += 0x9E3779B97F4A7C15ULL;
  z = *state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static void fill_seed(unsigned char seed[32], const uint32_t key_idx) {
  uint64_t state = 0xA0761D6478BD642FULL ^ (uint64_t)key_idx;
  uint32_t i;
  uint32_t j;

  for (i = 0; i < 4U; i++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8U; j++) {
      seed[8U * i + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static void fill_id(unsigned char id[PROFILE_ID_BYTES],
                    const uint32_t key_idx, const uint32_t sample_idx) {
  uint64_t state = 0x243F6A8885A308D3ULL ^ ((uint64_t)key_idx << 32) ^
                   (uint64_t)sample_idx;
  uint32_t i;
  uint32_t j;

  for (i = 0; i < PROFILE_ID_BYTES / 8U; i++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8U; j++) {
      id[8U * i + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static int32_t center_mod_q(const int64_t x) {
  int64_t r = x % (int64_t)ANSA2_Q;

  if (r > (int64_t)ANSA2_COEFF_BIAS) {
    r -= (int64_t)ANSA2_Q;
  } else if (r < -(int64_t)ANSA2_COEFF_BIAS) {
    r += (int64_t)ANSA2_Q;
  }
  return (int32_t)r;
}

static int cmp_long_double_asc(const void *a, const void *b) {
  const long double da = *(const long double *)a;
  const long double db = *(const long double *)b;

  if (da < db) {
    return -1;
  }
  if (da > db) {
    return 1;
  }
  return 0;
}

static int cmp_double_desc(const void *a, const void *b) {
  const double da = *(const double *)a;
  const double db = *(const double *)b;

  if (da < db) {
    return 1;
  }
  if (da > db) {
    return -1;
  }
  return 0;
}

static long double quantile_sorted(const long double *sorted, uint64_t n,
                                   const long double q) {
  long double pos;
  uint64_t lo;
  uint64_t hi;
  long double frac;

  if (n == 0U) {
    return 0.0L;
  }
  if (n == 1U) {
    return sorted[0];
  }
  pos = q * (long double)(n - 1U);
  lo = (uint64_t)floorl(pos);
  hi = lo + 1U;
  if (hi >= n) {
    return sorted[n - 1U];
  }
  frac = pos - (long double)lo;
  return sorted[lo] * (1.0L - frac) + sorted[hi] * frac;
}

static long double profile_signed_sparse(const ANSA2_POLY_32 *s0,
                                         const ANSA2_POLY_32 *t) {
  ANSA2_POLY_FFT f0_fft;
  ANSA2_POLY_FFT f1_fft;
  double energies[ANSA2_N];
  const uint32_t m = ANSA2_N / PROFILE_KAPPA;
  const uint32_t r = ANSA2_N - m * PROFILE_KAPPA;
  long double total = 0.0L;
  uint32_t i;

  memset(&f0_fft, 0, sizeof(f0_fft));
  memset(&f1_fft, 0, sizeof(f1_fft));
  for (i = 0; i < ANSA2_N; i++) {
    f0_fft.poly[i] = (double)s0->poly[i];
    f1_fft.poly[i] = (double)t->poly[i];
  }
  ansa2_fft(&f0_fft, ANSA2_N);
  ansa2_fft(&f1_fft, ANSA2_N);

  for (i = 0; i < ANSA2_N; i++) {
    const double a0 = creal(f0_fft.poly[i]);
    const double b0 = cimag(f0_fft.poly[i]);
    const double a1 = creal(f1_fft.poly[i]);
    const double b1 = cimag(f1_fft.poly[i]);

    energies[i] = a0 * a0 + b0 * b0 + a1 * a1 + b1 * b1;
  }
  qsort(energies, ANSA2_N, sizeof(energies[0]), cmp_double_desc);
  for (i = 0; i < m; i++) {
    total += (long double)PROFILE_KAPPA * (long double)energies[i];
  }
  if (r > 0U && m < ANSA2_N) {
    total += (long double)r * (long double)energies[m];
  }
  ansa_clean(&f1_fft, sizeof(f1_fft));
  ansa_clean(&f0_fft, sizeof(f0_fft));
  return total / (long double)ANSA2_N;
}

static void stats_add_poly(PROFILE_STATS *stats, const ANSA2_POLY_32 *a,
                           long double *l2_sq) {
  uint32_t i;

  for (i = 0; i < ANSA2_N; i++) {
    const int32_t x = a->poly[i];
    const int32_t ax = x < 0 ? -x : x;

    stats->coeff_count++;
    stats->coeff_sum += (long double)x;
    stats->coeff_sq_sum += (long double)x * (long double)x;
    stats->coeff_abs_sum += (long double)ax;
    *l2_sq += (long double)x * (long double)x;
    if (ax > stats->max_abs) {
      stats->max_abs = ax;
    }
  }
}

static void stats_add_sample(PROFILE_STATS *stats, const ANSA2_POLY_32 *s0,
                             const ANSA2_POLY_32 *t,
                             const int relation_bad,
                             const int32_t relation_max_abs,
                             long double *l2_out,
                             long double *width_out) {
  long double s0_l2_sq = 0.0L;
  long double t_l2_sq = 0.0L;
  const long double dim = 2.0L * (long double)ANSA2_N;
  const long double sigma1 = (long double)ansa2_sigma_l[ANSA2_L];
  long double witness_l2_sq;

  stats_add_poly(stats, s0, &s0_l2_sq);
  stats_add_poly(stats, t, &t_l2_sq);
  witness_l2_sq = s0_l2_sq + t_l2_sq;

  stats->samples++;
  stats->s0_l2_sum += sqrtl(s0_l2_sq);
  stats->t_l2_sum += sqrtl(t_l2_sq);
  stats->witness_l2_sum += sqrtl(witness_l2_sq);
  if (relation_bad) {
    stats->relation_bad_samples++;
    if (relation_max_abs > stats->relation_max_abs) {
      stats->relation_max_abs = relation_max_abs;
    }
  }
  *l2_out = sqrtl(witness_l2_sq);
  *width_out = sqrtl(witness_l2_sq / dim) / sigma1;
}

static void derive_s0_from_t(ANSA2_POLY_32 *s0, int *relation_bad,
                             int32_t *relation_max_abs,
                             const ANSA2_POLY_32 *a,
                             const ANSA2_POLY_32 *h_ntt,
                             const ANSA2_POLY_32 *t_ntt) {
  ANSA2_POLY_32 ht;
  uint32_t i;

  *relation_bad = 0;
  *relation_max_abs = 0;
  ansa2_ntt_mul_intt(&ht, h_ntt, t_ntt);
  for (i = 0; i < ANSA2_N; i++) {
    int32_t residual;
    int32_t abs_residual;

    ht.poly[i] = center_mod_q(ht.poly[i]);
    s0->poly[i] = center_mod_q((int64_t)a->poly[i] - ht.poly[i]);
    residual = center_mod_q((int64_t)s0->poly[i] + ht.poly[i] - a->poly[i]);
    abs_residual = residual < 0 ? -residual : residual;
    if (abs_residual != 0) {
      *relation_bad = 1;
      if (abs_residual > *relation_max_abs) {
        *relation_max_abs = abs_residual;
      }
    }
  }
  ansa_clean(&ht, sizeof(ht));
}

static int parse_u32_arg(uint32_t *out, const char *name, const char *value) {
  char *end = NULL;
  unsigned long parsed;

  parsed = strtoul(value, &end, 10);
  if (end == value || *end != '\0' || parsed == 0UL || parsed > UINT32_MAX) {
    fprintf(stderr, "invalid %s: %s\n", name, value);
    return 1;
  }
  *out = (uint32_t)parsed;
  return 0;
}

int main(int argc, char **argv) {
  uint32_t key_count = PROFILE_DEFAULT_KEYS;
  uint32_t ids_per_key = PROFILE_DEFAULT_IDS_PER_KEY;
  uint64_t sample_count;
  long double *l2_values;
  long double *width_values;
  long double *profile_values;
  long double *profile_width_values;
  PROFILE_STATS stats;
  uint64_t sample_pos = 0;
  uint32_t argi;

  for (argi = 1; argi < (uint32_t)argc; argi++) {
    if (argi + 1U < (uint32_t)argc && strcmp(argv[argi], "--keys") == 0) {
      if (parse_u32_arg(&key_count, "--keys", argv[++argi]) != 0) {
        return 2;
      }
    } else if (argi + 1U < (uint32_t)argc &&
               strcmp(argv[argi], "--ids-per-key") == 0) {
      if (parse_u32_arg(&ids_per_key, "--ids-per-key", argv[++argi]) != 0) {
        return 2;
      }
    } else {
      fprintf(stderr,
              "usage: %s [--keys N] [--ids-per-key N]\n",
              argv[0]);
      return 2;
    }
  }

  sample_count = (uint64_t)key_count * (uint64_t)ids_per_key;
  if (sample_count == 0U || sample_count > (SIZE_MAX / sizeof(long double))) {
    fprintf(stderr, "sample count is too large\n");
    return 1;
  }
  l2_values = (long double *)calloc((size_t)sample_count, sizeof(*l2_values));
  width_values =
      (long double *)calloc((size_t)sample_count, sizeof(*width_values));
  profile_values =
      (long double *)calloc((size_t)sample_count, sizeof(*profile_values));
  profile_width_values =
      (long double *)calloc((size_t)sample_count, sizeof(*profile_width_values));
  if (l2_values == NULL || width_values == NULL || profile_values == NULL ||
      profile_width_values == NULL) {
    fprintf(stderr, "allocation failed\n");
    free(profile_width_values);
    free(profile_values);
    free(width_values);
    free(l2_values);
    return 1;
  }

  memset(&stats, 0, sizeof(stats));
  for (uint32_t key_idx = 0; key_idx < key_count; key_idx++) {
    ANSA2_MAT_32 basis;
    ANSA2_POLY_32 h;
    ANSA2_POLY_32 h_loaded;
    unsigned char master_seed[32];
    unsigned char basis_bytes[ANSA2_MAT_32_BYTES];
    unsigned char h_bytes[ANSA2_POLY_32_BYTES];
    unsigned char pkh[ANSA2_PKH_BYTES];
    void *master_ctx = NULL;

    fill_seed(master_seed, key_idx);
    if (ansa2_antrag_keygen(&basis, &h, master_seed, NULL) != 0) {
      fprintf(stderr, "ansa2_antrag_keygen failed at key=%u\n", key_idx);
      return 1;
    }
    ansa2_decode_mat64(basis_bytes, &basis);
    ansa2_decode_poly(h_bytes, &h);
    if (ansa2_public_key_hash(pkh, &h) != 0 ||
        ansa2_load_master_key_prec(&master_ctx, &h_loaded, basis_bytes,
                                   h_bytes, ANSA2_TRAPDOOR_IMPL) != 0) {
      fprintf(stderr, "master-key load failed at key=%u\n", key_idx);
      ansa2_free_master_key(master_ctx);
      return 1;
    }

    for (uint32_t sample_idx = 0; sample_idx < ids_per_key; sample_idx++) {
      unsigned char id[PROFILE_ID_BYTES];
      unsigned char t_bytes[ANSA2_IDKEY_BYTES(ANSA2_L)];
      ANSA2_POLY_32 a;
      ANSA2_POLY_32 t_ntt;
      ANSA2_POLY_32 t_coeff;
      ANSA2_POLY_32 s0;
      long double l2;
      long double width;
      long double prof;
      int relation_bad;
      int32_t relation_max_abs;
      uint32_t i;

      fill_id(id, key_idx, sample_idx);
      if (ansa2_id2poly_ex(&a, &h, pkh, id, sizeof(id), ID_USAGE_KEM, 0) != 0 ||
          ansa2_extract_by_id_prec(t_bytes, master_ctx, id, sizeof(id)) != 0) {
        fprintf(stderr, "extract failed at key=%u sample=%u\n", key_idx,
                sample_idx);
        ansa2_free_master_key(master_ctx);
        return 1;
      }
      ansa2_encode_poly_nm(&t_ntt, t_bytes);
      memcpy(&t_coeff, &t_ntt, sizeof(t_coeff));
      ansa2_intt(&t_coeff);
      for (i = 0; i < ANSA2_N; i++) {
        t_coeff.poly[i] = center_mod_q(t_coeff.poly[i]);
      }
      derive_s0_from_t(&s0, &relation_bad, &relation_max_abs, &a, &h,
                       &t_ntt);
      stats_add_sample(&stats, &s0, &t_coeff, relation_bad, relation_max_abs,
                       &l2, &width);
      prof = profile_signed_sparse(&s0, &t_coeff);
      l2_values[sample_pos] = l2;
      width_values[sample_pos] = width;
      profile_values[sample_pos] = prof;
      profile_width_values[sample_pos] =
          sqrtl(prof / (long double)ANSA2_N) /
          (long double)ansa2_sigma_l[ANSA2_L];
      sample_pos++;
    }
    ansa2_free_master_key(master_ctx);
  }

  qsort(l2_values, (size_t)sample_count, sizeof(*l2_values),
        cmp_long_double_asc);
  qsort(width_values, (size_t)sample_count, sizeof(*width_values),
        cmp_long_double_asc);
  qsort(profile_values, (size_t)sample_count, sizeof(*profile_values),
        cmp_long_double_asc);
  qsort(profile_width_values, (size_t)sample_count,
        sizeof(*profile_width_values), cmp_long_double_asc);

  printf("ANSA2 extraction witness width profile\n");
  printf("keys=%u ids_per_key=%u samples=%llu Qs=2^%d sigma1=%.12f "
         "kappa=%u\n\n",
         key_count, ids_per_key, (unsigned long long)sample_count, ANSA_QS_LOG,
         ansa2_sigma_l[ANSA2_L], PROFILE_KAPPA);
  printf("witness relation\n");
  printf("  relation bad samples   : %llu\n",
         (unsigned long long)stats.relation_bad_samples);
  printf("  relation max |residual|: %d\n\n", stats.relation_max_abs);
  printf("coefficient summary over (s0,t)\n");
  printf("  coeff mean       : %.6Lf\n",
         stats.coeff_sum / (long double)stats.coeff_count);
  printf("  coeff variance   : %.6Lf\n",
         stats.coeff_sq_sum / (long double)stats.coeff_count -
             (stats.coeff_sum / (long double)stats.coeff_count) *
                 (stats.coeff_sum / (long double)stats.coeff_count));
  printf("  coeff |x| mean   : %.6Lf\n",
         stats.coeff_abs_sum / (long double)stats.coeff_count);
  printf("  max |coeff|      : %d\n\n", stats.max_abs);
  printf("L2 witness width ||(s0,t)||_2\n");
  printf("  mean             : %.6Lf\n",
         stats.witness_l2_sum / (long double)stats.samples);
  printf("  mean ||s0||_2    : %.6Lf\n",
         stats.s0_l2_sum / (long double)stats.samples);
  printf("  mean ||t||_2     : %.6Lf\n",
         stats.t_l2_sum / (long double)stats.samples);
  printf("  median           : %.6Lf\n",
         quantile_sorted(l2_values, sample_count, 0.50L));
  printf("  q0.950           : %.6Lf\n",
         quantile_sorted(l2_values, sample_count, 0.95L));
  printf("  q0.990           : %.6Lf\n",
         quantile_sorted(l2_values, sample_count, 0.99L));
  printf("  max              : %.6Lf\n", l2_values[sample_count - 1U]);
  printf("\nRMS width ratio sqrt(||(s0,t)||_2^2/(2N))/sigma1\n");
  printf("  mean             : %.6Lf\n",
         (stats.witness_l2_sum / (long double)stats.samples) /
             ((long double)ansa2_sigma_l[ANSA2_L] *
              sqrtl(2.0L * (long double)ANSA2_N)));
  printf("  median           : %.6Lf\n",
         quantile_sorted(width_values, sample_count, 0.50L));
  printf("  q0.950           : %.6Lf\n",
         quantile_sorted(width_values, sample_count, 0.95L));
  printf("  q0.990           : %.6Lf\n",
         quantile_sorted(width_values, sample_count, 0.99L));
  printf("  max              : %.6Lf\n", width_values[sample_count - 1U]);
  printf("\nN_kappa^{+-}(s0,t) profile\n");
  printf("  median           : %.6Lf\n",
         quantile_sorted(profile_values, sample_count, 0.50L));
  printf("  q0.950           : %.6Lf\n",
         quantile_sorted(profile_values, sample_count, 0.95L));
  printf("  q0.990           : %.6Lf\n",
         quantile_sorted(profile_values, sample_count, 0.99L));
  printf("  max              : %.6Lf\n", profile_values[sample_count - 1U]);
  printf("\nprofile gamma/sigma1 from N_kappa^{+-}(S) <= gamma^2 N\n");
  printf("  median           : %.6Lf\n",
         quantile_sorted(profile_width_values, sample_count, 0.50L));
  printf("  q0.950           : %.6Lf\n",
         quantile_sorted(profile_width_values, sample_count, 0.95L));
  printf("  q0.990           : %.6Lf\n",
         quantile_sorted(profile_width_values, sample_count, 0.99L));
  printf("  max              : %.6Lf\n",
         profile_width_values[sample_count - 1U]);

  free(profile_width_values);
  free(profile_values);
  free(width_values);
  free(l2_values);
  return 0;
}
