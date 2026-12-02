#include "ansa_hash.h"
#include "cpucycles.h"
#include "ansa_antrag_bridge.h"
#include "encode.h"
#include "id2poly.h"
#include "kgc.h"
#include "kgc_internal.h"

#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef EXTRACT_WARMUP
#define EXTRACT_WARMUP 32U
#endif
#ifndef EXTRACT_ROUNDS
#define EXTRACT_ROUNDS 512U
#endif
#define EXTRACT_ID_BYTES 32U
#define EXTRACT_ID_VARIANTS 16U

typedef struct {
  const char *name;
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint64_t checksum;
} extract_bench_result;

typedef struct {
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes[ANSA1_POLY_32_BYTES];
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES];
  void *master_ctx;
  unsigned char ids[EXTRACT_ID_VARIANTS][EXTRACT_ID_BYTES];
  ANSA1_POLY_32 a_cached[EXTRACT_ID_VARIANTS];
  ANSA1_POLY_32 t_cached[EXTRACT_ID_VARIANTS];
  unsigned char seed_cached[EXTRACT_ID_VARIANTS][ANSA1_EXTRACT_SEED_BYTES];
} extract_bench_ctx;

typedef int (*extract_bench_op)(extract_bench_ctx *ctx, uint32_t iter,
                                uint64_t *checksum);

static uint64_t splitmix64_next(uint64_t *state) {
  uint64_t z;

  *state += 0x9E3779B97F4A7C15ULL;
  z = *state;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

static void fill_seed32(unsigned char seed[32], const uint32_t idx) {
  uint64_t state = 0x6A09E667F3BCC909ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < 4U; block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8U; j++) {
      seed[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static void fill_id(unsigned char id[EXTRACT_ID_BYTES], const uint32_t idx) {
  uint64_t state = 0x243F6A8885A308D3ULL ^ (uint64_t)idx;
  uint32_t block;
  uint32_t j;

  for (block = 0; block < (EXTRACT_ID_BYTES / 8U); block++) {
    const uint64_t word = splitmix64_next(&state);
    for (j = 0; j < 8U; j++) {
      id[block * 8U + j] = (unsigned char)(word >> (8U * j));
    }
  }
}

static uint64_t elapsed_ns(const struct timespec *start,
                           const struct timespec *end) {
  return (uint64_t)(end->tv_sec - start->tv_sec) * 1000000000ULL +
         (uint64_t)(end->tv_nsec - start->tv_nsec);
}

static uint64_t checksum_bytes(const unsigned char *buf, size_t len) {
  uint64_t acc = 0x9E3779B97F4A7C15ULL;
  size_t i;

  for (i = 0; i < len; i++) {
    acc ^= (uint64_t)buf[i];
    acc = (acc << 7) | (acc >> (64U - 7U));
    acc *= 0x100000001B3ULL;
  }
  return acc;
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

static void bench_basis2hash(
    unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES],
    const ANSA1_MAT_32 *basis) {
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES + 1U];
  uint32_t basis_len;

  basis_bytes[0] = (unsigned char)'B';
  basis_len = ansa1_decode_mat64(basis_bytes + 1U, basis);
  SHA3_512(basis_hash, basis_bytes, basis_len + 1U);
  ansa_clean(basis_bytes, sizeof(basis_bytes));
}

static int bench_id2seed_from_basis_hash(
    unsigned char seed[ANSA1_EXTRACT_SEED_BYTES],
    const unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES],
    const unsigned char *id, const unsigned int id_len) {
  unsigned char hash_in_stack[ANSA1_BASIS_HASH_BYTES +
                              ANSA1_ID2POLY_STACK_BYTES + 1U];
  unsigned char *hash_in = hash_in_stack;
  const size_t hash_in_len = ANSA1_BASIS_HASH_BYTES + (size_t)id_len + 1U;

  if (hash_in_len > sizeof(hash_in_stack)) {
    hash_in = (unsigned char *)malloc(hash_in_len);
    if (hash_in == NULL) {
      return 1;
    }
  }

  hash_in[0] = (unsigned char)'G';
  memcpy(hash_in + 1U, basis_hash, ANSA1_BASIS_HASH_BYTES);
  memcpy(hash_in + 1U + ANSA1_BASIS_HASH_BYTES, id, id_len);
  SHAKE256(seed, ANSA1_EXTRACT_SEED_BYTES, hash_in, hash_in_len);

  ansa_clean(hash_in, hash_in_len);
  if (hash_in != hash_in_stack) {
    free(hash_in);
  }
  return 0;
}

static int setup_ctx(extract_bench_ctx *ctx) {
  unsigned char keygen_seed[32];
  uint32_t i;
  ANSA1_POLY_32 h_loaded;

  memset(ctx, 0, sizeof(*ctx));
  fill_seed32(keygen_seed, 0x1000U);
  if (ansa1_antrag_keygen(&ctx->basis, &ctx->h, keygen_seed, NULL) != 0) {
    fprintf(stderr, "ansa1_antrag_keygen failed\n");
    return 1;
  }

  ansa1_decode_mat64(ctx->basis_bytes, &ctx->basis);
  ansa1_decode_poly(ctx->h_bytes, &ctx->h);
  if (ansa1_public_key_hash(ctx->pkh, &ctx->h) != 0) {
    fprintf(stderr, "ansa1_public_key_hash failed\n");
    return 1;
  }
  bench_basis2hash(ctx->basis_hash, &ctx->basis);

  if (ansa1_load_master_key_prec(&ctx->master_ctx, &h_loaded,
                                 ctx->basis_bytes, ctx->h_bytes,
                                 ANSA1_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "ansa1_load_master_key_prec failed\n");
    return 1;
  }

  for (i = 0; i < EXTRACT_ID_VARIANTS; i++) {
    fill_id(ctx->ids[i], i);
    if (ansa1_id2poly_ex(&ctx->a_cached[i], &ctx->h, ctx->pkh, ctx->ids[i],
                         EXTRACT_ID_BYTES, ID_USAGE_KEM, 0) != 0) {
      fprintf(stderr, "ansa1_id2poly_ex failed at id=%u\n", i);
      return 1;
    }
    if (bench_id2seed_from_basis_hash(ctx->seed_cached[i], ctx->basis_hash,
                                      ctx->ids[i], EXTRACT_ID_BYTES) != 0) {
      fprintf(stderr, "bench_id2seed_from_basis_hash failed at id=%u\n", i);
      return 1;
    }
    if (ansa1_antrag_extract_ibe_poly_prec(&ctx->t_cached[i], ctx->master_ctx,
                                           &ctx->a_cached[i],
                                           ctx->seed_cached[i]) != 0) {
      fprintf(stderr, "ansa1_antrag_extract_ibe_poly_prec failed at id=%u\n", i);
      return 1;
    }
  }

  return 0;
}

static void teardown_ctx(extract_bench_ctx *ctx) {
  ansa1_free_master_key(ctx->master_ctx);
  ctx->master_ctx = NULL;
}

static int op_extract_api_prec(extract_bench_ctx *ctx, uint32_t iter,
                               uint64_t *checksum) {
  unsigned char t_bytes[ANSA1_IDKEY_BYTES(ANSA1_L)];
  const unsigned char *id = ctx->ids[iter % EXTRACT_ID_VARIANTS];

  if (ansa1_extract_by_id_prec(t_bytes, ctx->master_ctx, id,
                               EXTRACT_ID_BYTES) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_bytes(t_bytes, sizeof(t_bytes)));
  return 0;
}

static int op_id2poly_cached_pkh(extract_bench_ctx *ctx, uint32_t iter,
                                 uint64_t *checksum) {
  ANSA1_POLY_32 a;
  const unsigned char *id = ctx->ids[iter % EXTRACT_ID_VARIANTS];

  if (ansa1_id2poly_ex(&a, &ctx->h, ctx->pkh, id, EXTRACT_ID_BYTES,
                       ID_USAGE_KEM, 0) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_seed_from_basis_hash_hot(extract_bench_ctx *ctx, uint32_t iter,
                                       uint64_t *checksum) {
  unsigned char seed[ANSA1_EXTRACT_SEED_BYTES];
  const unsigned char *id = ctx->ids[iter % EXTRACT_ID_VARIANTS];

  if (bench_id2seed_from_basis_hash(seed, ctx->basis_hash, id,
                                    EXTRACT_ID_BYTES) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_bytes(seed, sizeof(seed)));
  return 0;
}

static int op_encode_t_bytes(extract_bench_ctx *ctx, uint32_t iter,
                             uint64_t *checksum) {
  unsigned char t_bytes[ANSA1_IDKEY_BYTES(ANSA1_L)];
  const uint32_t idx = iter % EXTRACT_ID_VARIANTS;

  ansa1_decode_poly_vec(t_bytes, &ctx->t_cached[idx], ANSA1_L);
  *checksum = mix_checksum_u64(*checksum, checksum_bytes(t_bytes, sizeof(t_bytes)));
  return 0;
}

static int op_extract_core_prec(extract_bench_ctx *ctx, uint32_t iter,
                                uint64_t *checksum) {
  ANSA1_POLY_32 t;
  const uint32_t idx = iter % EXTRACT_ID_VARIANTS;

  if (ansa1_antrag_extract_ibe_poly_prec(&t, ctx->master_ctx,
                                         &ctx->a_cached[idx],
                                         ctx->seed_cached[idx]) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&t));
  return 0;
}

static int run_bench(extract_bench_ctx *ctx, const char *name,
                     extract_bench_op op, extract_bench_result *result) {
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  uint32_t i;
  uint64_t checksum = 0xD6E8FEB86659FD93ULL;

  memset(result, 0, sizeof(*result));
  result->name = name;

  for (i = 0; i < EXTRACT_WARMUP; i++) {
    if (op(ctx, i, &checksum) != 0) {
      fprintf(stderr, "%s warmup failed at iter=%u\n", name, i);
      return 1;
    }
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < EXTRACT_ROUNDS; i++) {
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

static double ns_per_op(const extract_bench_result *result) {
  return (double)result->total_ns / (double)EXTRACT_ROUNDS;
}

static double cycles_per_op(const extract_bench_result *result) {
  return (double)result->total_cycles / (double)EXTRACT_ROUNDS;
}

static double tps(const extract_bench_result *result) {
  const double ns = ns_per_op(result);

  if (ns <= 0.0) {
    return 0.0;
  }
  return 1000000000.0 / ns;
}

static void print_result(const extract_bench_result *result) {
  printf("%-26s ns/op=%10.2f tps=%10.2f cycles/op=%10.2f checksum=%016llx\n",
         result->name, ns_per_op(result), tps(result), cycles_per_op(result),
         (unsigned long long)result->checksum);
}

int main(void) {
  extract_bench_ctx ctx;
  extract_bench_result results[] = {
      {"extract_by_id_prec", 0, 0, 0},
      {"id2poly_cached_pkh", 0, 0, 0},
      {"seed_basis_hash_hot", 0, 0, 0},
      {"encode_t_bytes", 0, 0, 0},
      {"extract_core_prec", 0, 0, 0},
  };

  printf("ANSA1 extract performance benchmark\n");
  printf("  warmup rounds   : %u\n", EXTRACT_WARMUP);
  printf("  measured rounds : %u\n", EXTRACT_ROUNDS);
  printf("  id variants     : %u\n", EXTRACT_ID_VARIANTS);

  if (setup_ctx(&ctx) != 0) {
    teardown_ctx(&ctx);
    return 1;
  }

  if (run_bench(&ctx, results[0].name, op_extract_api_prec, &results[0]) != 0 ||
      run_bench(&ctx, results[1].name, op_id2poly_cached_pkh, &results[1]) != 0 ||
      run_bench(&ctx, results[2].name, op_seed_from_basis_hash_hot,
                &results[2]) != 0 ||
      run_bench(&ctx, results[3].name, op_encode_t_bytes, &results[3]) != 0 ||
      run_bench(&ctx, results[4].name, op_extract_core_prec, &results[4]) != 0) {
    teardown_ctx(&ctx);
    return 1;
  }

  putchar('\n');
  print_result(&results[0]);
  putchar('\n');
  print_result(&results[1]);
  print_result(&results[2]);
  print_result(&results[3]);
  print_result(&results[4]);

  putchar('\n');
  printf("delta extract_api_prec - extract_core_prec: %.2f ns/op, %.2f cycles/op\n",
         ns_per_op(&results[0]) - ns_per_op(&results[4]),
         cycles_per_op(&results[0]) - cycles_per_op(&results[4]));
  printf("sum id2poly + seed + encode: %.2f ns/op, %.2f cycles/op\n",
         ns_per_op(&results[1]) + ns_per_op(&results[2]) + ns_per_op(&results[3]),
         cycles_per_op(&results[1]) + cycles_per_op(&results[2]) +
             cycles_per_op(&results[3]));

  teardown_ctx(&ctx);
  return 0;
}
