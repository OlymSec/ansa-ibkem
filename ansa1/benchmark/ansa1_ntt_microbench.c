#include "ansa_hash.h"
#include "cpucycles.h"
#include "id2poly.h"
#include "ntt.h"
#include "param.h"
#include "poly.h"
#include "sample_z.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NTT_MICRO_WARMUP
#define NTT_MICRO_WARMUP 64U
#endif

#ifndef NTT_MICRO_ROUNDS
#define NTT_MICRO_ROUNDS 2048U
#endif

#define MICRO_ID_BYTES 32U
#define MICRO_ID_VARIANTS 16U

typedef struct {
  const char *name;
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint64_t checksum;
} micro_result;

typedef struct {
  ANSA1_POLY_32 plain[MICRO_ID_VARIANTS];
  ANSA1_POLY_32 signed_plain[MICRO_ID_VARIANTS];
  ANSA1_POLY_32 ntt[MICRO_ID_VARIANTS];
  ANSA1_POLY_32 rhs_ntt[MICRO_ID_VARIANTS];
  ANSA1_POLY_32 h_ntt;
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char ids[MICRO_ID_VARIANTS][MICRO_ID_BYTES];
} micro_ctx;

typedef int (*micro_op)(micro_ctx *ctx, uint32_t iter, uint64_t *checksum);

static uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z;

  *state += 0x9E3779B97F4A7C15ULL;
  z = *state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static uint64_t elapsed_ns(const struct timespec *start,
                           const struct timespec *end) {
  return (uint64_t)(end->tv_sec - start->tv_sec) * 1000000000ULL +
         (uint64_t)(end->tv_nsec - start->tv_nsec);
}

static void fill_id(unsigned char id[MICRO_ID_BYTES], const uint32_t idx) {
  uint64_t state = 0x243F6A8885A308D3ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < (MICRO_ID_BYTES / 8U); block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8U; j++) {
      id[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static void fill_poly_nonneg(ANSA1_POLY_32 *a, uint64_t seed) {
  uint32_t i;

  for (i = 0; i < ANSA1_N; i++) {
    a->poly[i] = (int32_t)(splitmix64_next(&seed) % (uint64_t)ANSA1_Q);
  }
}

static void fill_poly_signed(ANSA1_POLY_32 *a, uint64_t seed) {
  uint32_t i;

  for (i = 0; i < ANSA1_N; i++) {
    int32_t x = (int32_t)(splitmix64_next(&seed) % (uint64_t)ANSA1_Q);
    if (x > (int32_t)(ANSA1_Q / 2)) {
      x -= (int32_t)ANSA1_Q;
    }
    a->poly[i] = x;
  }
}

static uint64_t checksum_poly(const ANSA1_POLY_32 *a) {
  uint64_t acc = 0xD6E8FEB86659FD93ULL;

  acc ^= (uint32_t)a->poly[0];
  acc = (acc << 9) | (acc >> (64U - 9U));
  acc ^= (uint32_t)a->poly[ANSA1_N / 2U];
  acc = (acc << 13) | (acc >> (64U - 13U));
  acc ^= (uint32_t)a->poly[ANSA1_N - 1U];
  return acc;
}

static uint64_t mix_checksum_u64(uint64_t acc, uint64_t value) {
  acc ^= value + 0x9E3779B97F4A7C15ULL;
  acc = (acc << 7) | (acc >> (64U - 7U));
  acc *= 0x100000001B3ULL;
  return acc;
}

static int setup_ctx(micro_ctx *ctx) {
  uint32_t i;

  memset(ctx, 0, sizeof(*ctx));
  for (i = 0; i < MICRO_ID_VARIANTS; i++) {
    fill_id(ctx->ids[i], i);
    fill_poly_nonneg(&ctx->plain[i], 0x1000U + i);
    fill_poly_signed(&ctx->signed_plain[i], 0x5000U + i);
    ctx->ntt[i] = ctx->plain[i];
    ansa1_ntt_nonneg(&ctx->ntt[i]);
    ctx->rhs_ntt[i] = ctx->signed_plain[i];
    ansa1_ntt(&ctx->rhs_ntt[i]);
  }

  ctx->h_ntt = ctx->plain[0];
  ansa1_ntt_nonneg(&ctx->h_ntt);
  if (ansa1_public_key_hash(ctx->pkh, &ctx->h_ntt) != 0) {
    fprintf(stderr, "ansa1_public_key_hash failed\n");
    return 1;
  }
  return 0;
}

static int op_id2poly_ntt(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a;
  const unsigned char *id = ctx->ids[iter % MICRO_ID_VARIANTS];

  if (ansa1_id2poly(&a, &ctx->h_ntt, ctx->pkh, id, MICRO_ID_BYTES) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_id2poly_coeff(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a;
  const unsigned char *id = ctx->ids[iter % MICRO_ID_VARIANTS];

  if (ansa1_id2poly_ex(&a, &ctx->h_ntt, ctx->pkh, id, MICRO_ID_BYTES,
                       ID_USAGE_KEM, 0) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_ntt_nonneg(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a = ctx->plain[iter % MICRO_ID_VARIANTS];

  ansa1_ntt_nonneg(&a);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_ntt_signed(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a = ctx->signed_plain[iter % MICRO_ID_VARIANTS];

  ansa1_ntt(&a);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_intt(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a = ctx->ntt[iter % MICRO_ID_VARIANTS];

  ansa1_intt(&a);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_intt_dual(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a = ctx->ntt[iter % MICRO_ID_VARIANTS];
  ANSA1_POLY_32 b = ctx->rhs_ntt[iter % MICRO_ID_VARIANTS];

  ansa1_intt_dual(&a, &b);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&b));
  return 0;
}

static int op_ntt_mul_intt(micro_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 out;
  const uint32_t idx = iter % MICRO_ID_VARIANTS;

  ansa1_ntt_mul_intt(&out, &ctx->ntt[idx], &ctx->rhs_ntt[idx]);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out));
  return 0;
}

static int op_ntt_mul_intt_dual(micro_ctx *ctx, uint32_t iter,
                                uint64_t *checksum) {
  ANSA1_POLY_32 out0;
  ANSA1_POLY_32 out1;
  const uint32_t idx = iter % MICRO_ID_VARIANTS;
  const uint32_t idx1 = (idx + 1U) % MICRO_ID_VARIANTS;

  ansa1_ntt_mul_intt_dual(&out0, &ctx->ntt[idx], &ctx->rhs_ntt[idx], &out1,
                          &ctx->ntt[idx1], &ctx->rhs_ntt[idx]);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out0));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out1));
  return 0;
}

static int op_ntt_mul_intt_dual_distinct(micro_ctx *ctx, uint32_t iter,
                                         uint64_t *checksum) {
  ANSA1_POLY_32 out0;
  ANSA1_POLY_32 out1;
  const uint32_t idx = iter % MICRO_ID_VARIANTS;
  const uint32_t idx1 = (idx + 1U) % MICRO_ID_VARIANTS;

  ansa1_ntt_mul_intt_dual(&out0, &ctx->ntt[idx], &ctx->rhs_ntt[idx], &out1,
                          &ctx->ntt[idx1], &ctx->rhs_ntt[idx1]);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out0));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out1));
  return 0;
}

static int run_bench(micro_ctx *ctx, const char *name, micro_op op,
                     micro_result *result) {
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  uint32_t i;
  uint64_t checksum = 0xD6E8FEB86659FD93ULL;

  memset(result, 0, sizeof(*result));
  result->name = name;

  for (i = 0; i < NTT_MICRO_WARMUP; i++) {
    if (op(ctx, i, &checksum) != 0) {
      fprintf(stderr, "%s warmup failed at iter=%u\n", name, i);
      return 1;
    }
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < NTT_MICRO_ROUNDS; i++) {
    if (op(ctx, i, &checksum) != 0) {
      fprintf(stderr, "%s failed at iter=%u\n", name, i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);

  result->checksum = checksum;
  result->total_cycles = (unsigned long long)(c1 - c0);
  result->total_ns = elapsed_ns(&t0, &t1);
  return 0;
}

static double ns_per_op(const micro_result *result) {
  return (double)result->total_ns / (double)NTT_MICRO_ROUNDS;
}

static double cycles_per_op(const micro_result *result) {
  return (double)result->total_cycles / (double)NTT_MICRO_ROUNDS;
}

static double ops_per_sec(const micro_result *result) {
  const double ns = ns_per_op(result);

  if (ns <= 0.0) {
    return 0.0;
  }
  return 1000000000.0 / ns;
}

static void print_result(const micro_result *result) {
  printf("%-24s ns/op=%10.2f ops/s=%10.2f cycles/op=%10.2f checksum=%016llx\n",
         result->name, ns_per_op(result), ops_per_sec(result),
         cycles_per_op(result), (unsigned long long)result->checksum);
}

int main(int argc, char **argv) {
  micro_ctx ctx;
  micro_result results[] = {
      {"id2poly_ntt", 0, 0, 0},
      {"id2poly_coeff", 0, 0, 0},
      {"ntt_nonneg", 0, 0, 0},
      {"ntt_signed", 0, 0, 0},
      {"intt", 0, 0, 0},
      {"intt_dual", 0, 0, 0},
      {"ntt_mul_intt", 0, 0, 0},
      {"ntt_mul_intt_dual", 0, 0, 0},
      {"ntt_mul_intt_dual_distinct", 0, 0, 0},
  };
  const struct {
    micro_op op;
  } ops[] = {
      {op_id2poly_ntt},       {op_id2poly_coeff}, {op_ntt_nonneg},
      {op_ntt_signed},        {op_intt},          {op_intt_dual},
      {op_ntt_mul_intt},      {op_ntt_mul_intt_dual},
      {op_ntt_mul_intt_dual_distinct},
  };
  const char *only = (argc > 1) ? argv[1] : NULL;
  uint32_t i;
  int ran = 0;

  printf("ANSA1 NTT/id2poly microbenchmark\n");
  printf("  warmup rounds   : %u\n", NTT_MICRO_WARMUP);
  printf("  measured rounds : %u\n", NTT_MICRO_ROUNDS);
  printf("  id variants     : %u\n\n", MICRO_ID_VARIANTS);

  if (setup_ctx(&ctx) != 0) {
    return 1;
  }

  for (i = 0; i < (uint32_t)(sizeof(results) / sizeof(results[0])); i++) {
    if (only != NULL && strcmp(only, results[i].name) != 0) {
      continue;
    }
    if (run_bench(&ctx, results[i].name, ops[i].op, &results[i]) != 0) {
      return 1;
    }
    print_result(&results[i]);
    ran = 1;
  }

  if (!ran) {
    fprintf(stderr, "unknown benchmark name: %s\n", only ? only : "(null)");
    return 1;
  }

  if (only == NULL) {
    printf("\nDerived:\n");
    printf("  id2poly NTT part approx ns/op     : %.2f\n",
           ns_per_op(&results[0]) - ns_per_op(&results[1]));
    printf("  id2poly NTT part approx cycles/op : %.2f\n",
           cycles_per_op(&results[0]) - cycles_per_op(&results[1]));
  }

  return 0;
}
