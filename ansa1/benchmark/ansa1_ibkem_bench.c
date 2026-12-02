#include "cpucycles.h"
#include "ansa_kem.h"
#include "encode.h"
#include "kgc.h"
#include "poly.h"
#include "randombytes.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef BENCH_REPETITIONS
#define BENCH_REPETITIONS 2U
#endif
#ifndef BENCH_SECONDS
#define BENCH_SECONDS 10ULL
#endif
#define BENCH_TARGET_NS (BENCH_SECONDS * 1000000000ULL)
#define BENCH_ID_BYTES 32U
#define BENCH_KEY_BYTES 32U
#define DECAP_POOL 64U
#define BENCH_OP_COUNT 6U

static double ansa1_active_alpha(void) {
  return 1.17;
}

static void print_ansa_params(void) {
  printf("ANSA1 parameters:\n");
  printf("  alpha           : %.3f\n", ansa1_active_alpha());
  printf("  R               : %.2f\n", (double)ANSA1_ANTRAG_R);
  printf("  sigma_1         : %.12f\n", (double)ANSA1_ANTRAG_SIGMA1);
  printf("  compression     : d_u=%u d_v=%u\n",
         (unsigned)ANSA1_CT_DU, (unsigned)ANSA1_CT_DV);
  printf("  ciphertext      : compressed=%u B raw=%u B\n\n",
         (unsigned)ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L),
         (unsigned)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L));
  fflush(stdout);
}

typedef struct {
  const char *name;
  double vals[BENCH_REPETITIONS];
} bench_result;

typedef struct {
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes[ANSA1_POLY_32_BYTES];
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char t_bytes[ANSA1_IDKEY_BYTES(ANSA1_L)];
  void *master_ctx;
  void *user_ctx;
  unsigned char id[BENCH_ID_BYTES];
  unsigned char ct_comp[DECAP_POOL * ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)];
  unsigned char k_comp[DECAP_POOL * BENCH_KEY_BYTES];
  unsigned char ct_raw[DECAP_POOL * ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
  unsigned char k_raw[DECAP_POOL * BENCH_KEY_BYTES];
  uint32_t decap_comp_idx;
  uint32_t decap_raw_idx;
} bench_ctx;

static uint64_t monotonic_ns(void) {
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static double mean_ops(const double *vals, uint32_t n) {
  double s = 0.0;
  uint32_t i;
  for (i = 0; i < n; i++) {
    s += vals[i];
  }
  return s / (double)n;
}

static double min_ops(const double *vals, uint32_t n) {
  double m = vals[0];
  uint32_t i;
  for (i = 1; i < n; i++) {
    if (vals[i] < m) {
      m = vals[i];
    }
  }
  return m;
}

static double max_ops(const double *vals, uint32_t n) {
  double m = vals[0];
  uint32_t i;
  for (i = 1; i < n; i++) {
    if (vals[i] > m) {
      m = vals[i];
    }
  }
  return m;
}

static double stddev_ops(const double *vals, uint32_t n) {
  double mean = mean_ops(vals, n);
  double acc = 0.0;
  uint32_t i;
  for (i = 0; i < n; i++) {
    double d = vals[i] - mean;
    acc += d * d;
  }
  return sqrt(acc / (double)n);
}

static void print_summary(const bench_result *result) {
  double mean = mean_ops(result->vals, BENCH_REPETITIONS);
  double minv = min_ops(result->vals, BENCH_REPETITIONS);
  double maxv = max_ops(result->vals, BENCH_REPETITIONS);
  double stddev = stddev_ops(result->vals, BENCH_REPETITIONS);
  uint32_t i;

  printf("%-32s mean=%.2f ops/s min=%.2f max=%.2f stddev=%.2f over %u reps of %llu s each\n",
         result->name, mean, minv, maxv, stddev,
         BENCH_REPETITIONS, (unsigned long long)BENCH_SECONDS);
  for (i = 0; i < BENCH_REPETITIONS; i++) {
    printf("  rep %2u: %.2f ops/s\n", i + 1U, result->vals[i]);
  }
}

static void print_csv_summary(const bench_result *results, uint32_t count) {
  uint32_t i;
  uint32_t j;

  fputs("metric,mean_ops,min_ops,max_ops,stddev_ops", stdout);
  for (j = 0; j < BENCH_REPETITIONS; j++) {
    printf(",rep%u", j + 1U);
  }
  putchar('\n');
  for (i = 0; i < count; i++) {
    printf("%s,%.2f,%.2f,%.2f,%.2f",
           results[i].name,
           mean_ops(results[i].vals, BENCH_REPETITIONS),
           min_ops(results[i].vals, BENCH_REPETITIONS),
           max_ops(results[i].vals, BENCH_REPETITIONS),
           stddev_ops(results[i].vals, BENCH_REPETITIONS));
    for (j = 0; j < BENCH_REPETITIONS; j++) {
      printf(",%.2f", results[i].vals[j]);
    }
    putchar('\n');
  }
}

static void cleanup_ctx(bench_ctx *ctx) {
  ansa1_free_user_key(ctx->user_ctx);
  ctx->user_ctx = NULL;
  ansa1_free_master_key(ctx->master_ctx);
  ctx->master_ctx = NULL;
}

static int setup_fixed_context(bench_ctx *ctx) {
  if (ansa1_randombytes(ctx->id, sizeof(ctx->id)) != 0) {
    fprintf(stderr, "benchmark: randombytes(id) failed\n");
    return 1;
  }
  if (ansa1_keygen(ctx->basis_bytes, ctx->h_bytes, ANSA1_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "benchmark: keygen failed during setup\n");
    return 1;
  }
  ansa1_load_master_key(&ctx->basis, &ctx->h, ctx->basis_bytes, ctx->h_bytes);
  if (ansa1_public_key_hash(ctx->pkh, &ctx->h) != 0) {
    fprintf(stderr, "benchmark: public_key_hash failed during setup\n");
    return 1;
  }
  if (ansa1_load_master_key_prec(&ctx->master_ctx, &ctx->h,
                                 ctx->basis_bytes, ctx->h_bytes,
                                 ANSA1_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "benchmark: load_master_key_prec failed during setup\n");
    return 1;
  }
  if (ansa1_extract_by_id_prec(ctx->t_bytes, ctx->master_ctx, ctx->id,
                               sizeof(ctx->id)) != 0) {
    fprintf(stderr, "benchmark: extract_by_id_prec failed during setup\n");
    return 1;
  }
  if (ansa1_load_user_key_prec(&ctx->user_ctx, ctx->t_bytes,
                               (unsigned int)sizeof(ctx->t_bytes), &ctx->h,
                               ctx->pkh, ctx->id,
                               (unsigned int)sizeof(ctx->id)) != 0) {
    fprintf(stderr, "benchmark: load_user_key_prec failed during setup\n");
    return 1;
  }
  ctx->decap_comp_idx = 0;
  ctx->decap_raw_idx = 0;
  return 0;
}

static int prepare_decap_inputs(bench_ctx *ctx) {
  uint32_t i;
  for (i = 0; i < DECAP_POOL; i++) {
    int clen;
    clen = ansa1_encap_by_id(
        ctx->ct_comp + i * ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L),
        ctx->k_comp + i * BENCH_KEY_BYTES,
        ctx->id, sizeof(ctx->id), &ctx->h, ctx->pkh, 1);
    if (clen != (int)ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)) {
      fprintf(stderr, "benchmark: compressed encap prep failed at %u (len=%d)\n", i, clen);
      return 1;
    }
    clen = ansa1_encap_by_id(
        ctx->ct_raw + i * ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L),
        ctx->k_raw + i * BENCH_KEY_BYTES,
        ctx->id, sizeof(ctx->id), &ctx->h, ctx->pkh, 0);
    if (clen != (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)) {
      fprintf(stderr, "benchmark: raw encap prep failed at %u (len=%d)\n", i, clen);
      return 1;
    }
  }
  ctx->decap_comp_idx = 0;
  ctx->decap_raw_idx = 0;
  return 0;
}

static int op_keygen(bench_ctx *ctx) {
  return ansa1_keygen(ctx->basis_bytes, ctx->h_bytes, ANSA1_TRAPDOOR_IMPL);
}

static int op_extract(bench_ctx *ctx) {
  return ansa1_extract_by_id_prec(ctx->t_bytes, ctx->master_ctx, ctx->id,
                                  sizeof(ctx->id));
}

static int op_encap_comp(bench_ctx *ctx) {
  int clen = ansa1_encap_by_id(ctx->ct_comp, ctx->k_comp, ctx->id, sizeof(ctx->id), &ctx->h, ctx->pkh, 1);
  return clen == (int)ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L) ? 0 : 1;
}

static int op_encap_raw(bench_ctx *ctx) {
  int clen = ansa1_encap_by_id(ctx->ct_raw, ctx->k_raw, ctx->id, sizeof(ctx->id), &ctx->h, ctx->pkh, 0);
  return clen == (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L) ? 0 : 1;
}

static int op_decap_comp(bench_ctx *ctx) {
  uint32_t idx = ctx->decap_comp_idx++ % DECAP_POOL;
  unsigned char k[BENCH_KEY_BYTES];
  const unsigned char *ct = ctx->ct_comp + idx * ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L);
  const unsigned char *k_ref = ctx->k_comp + idx * BENCH_KEY_BYTES;
  if (ansa1_decap_by_prec(k, ct, (int)ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L),
                          &ctx->h, ctx->pkh, ctx->user_ctx) != 0) {
    return 1;
  }
  return memcmp(k, k_ref, BENCH_KEY_BYTES) == 0 ? 0 : 1;
}

static int op_decap_raw(bench_ctx *ctx) {
  uint32_t idx = ctx->decap_raw_idx++ % DECAP_POOL;
  unsigned char k[BENCH_KEY_BYTES];
  const unsigned char *ct = ctx->ct_raw + idx * ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L);
  const unsigned char *k_ref = ctx->k_raw + idx * BENCH_KEY_BYTES;
  if (ansa1_decap_by_prec(k, ct, (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L), &ctx->h,
                          ctx->pkh, ctx->user_ctx) != 0) {
    return 1;
  }
  return memcmp(k, k_ref, BENCH_KEY_BYTES) == 0 ? 0 : 1;
}

static int bench_operation(bench_result *result, bench_ctx *ctx,
                           int (*prepare)(bench_ctx *),
                           int (*op)(bench_ctx *)) {
  uint32_t rep;

  for (rep = 0; rep < BENCH_REPETITIONS; rep++) {
    uint64_t start_ns;
    uint64_t end_ns;
    uint64_t count = 0;

    if (prepare != NULL && prepare(ctx) != 0) {
      fprintf(stderr, "benchmark: preparation failed for %s (rep %u)\n", result->name, rep + 1U);
      return 1;
    }

    start_ns = monotonic_ns();
    do {
      if (op(ctx) != 0) {
        fprintf(stderr, "benchmark: operation failed for %s (rep %u, iter %llu)\n",
                result->name, rep + 1U, (unsigned long long)count);
        return 1;
      }
      count++;
      end_ns = monotonic_ns();
    } while (end_ns - start_ns < BENCH_TARGET_NS);

    result->vals[rep] = ((double)count * 1000000000.0) / (double)(end_ns - start_ns);
  }

  return 0;
}

int main(int argc, char **argv) {
  bench_ctx ctx;
  bench_result results[BENCH_OP_COUNT] = {
      {"KeyGen", {0}},
      {"Extraction", {0}},
      {"Encapsulation", {0}},
      {"Encapsulation with compression", {0}},
      {"Decapsulation", {0}},
      {"Decapsulation with compression", {0}},
  };
  int csv_only = (argc > 1 && strcmp(argv[1], "--csv") == 0);
  memset(&ctx, 0, sizeof(ctx));

  if (!csv_only) {
    printf("ANSA1 IBKEM throughput benchmark\n");
    print_ansa_params();
    printf("All figures are throughput measurements in operations per second (ops); each benchmark run lasts %llu s, and each reported value is the mean over %u repetitions.\n\n",
           (unsigned long long)BENCH_SECONDS, BENCH_REPETITIONS);
  }

  if (setup_fixed_context(&ctx) != 0) {
    cleanup_ctx(&ctx);
    return 1;
  }

  if (bench_operation(&results[0], &ctx, NULL, op_keygen) != 0 ||
      bench_operation(&results[1], &ctx, NULL, op_extract) != 0 ||
      bench_operation(&results[2], &ctx, NULL, op_encap_raw) != 0 ||
      bench_operation(&results[3], &ctx, NULL, op_encap_comp) != 0 ||
      bench_operation(&results[4], &ctx, prepare_decap_inputs, op_decap_raw) != 0 ||
      bench_operation(&results[5], &ctx, prepare_decap_inputs, op_decap_comp) != 0) {
    cleanup_ctx(&ctx);
    return 1;
  }

  if (!csv_only) {
    uint32_t i;
    for (i = 0; i < BENCH_OP_COUNT; i++) {
      print_summary(&results[i]);
    }
    putchar('\n');
  }

  print_csv_summary(results, BENCH_OP_COUNT);
  cleanup_ctx(&ctx);
  return 0;
}
