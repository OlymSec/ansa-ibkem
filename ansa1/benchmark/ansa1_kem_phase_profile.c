#include "ansa_hash.h"
#include "ansa_kem.h"
#include "ciphertext_codec_internal.h"
#include "cpucycles.h"
#include "encode.h"
#include "fastrandombytes.h"
#include "id2poly.h"
#include "kgc.h"
#include "ntt.h"
#include "param.h"
#include "poly.h"
#include "randombytes.h"
#include "red.h"
#include "sample_z.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef KEM_PHASE_ROUNDS
#define KEM_PHASE_ROUNDS 4096U
#endif

#ifndef KEM_PHASE_WARMUP
#define KEM_PHASE_WARMUP 128U
#endif

#define PROFILE_ID_BYTES 32U
#define PROFILE_KEY_BYTES 32U
#ifndef KEM_PHASE_ID_VARIANTS
#define KEM_PHASE_ID_VARIANTS 64U
#endif
#if KEM_PHASE_ID_VARIANTS == 0U
#error "KEM_PHASE_ID_VARIANTS must be at least 1"
#endif
#define PROFILE_VARIANTS 16U

typedef struct {
  const char *name;
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint64_t checksum;
} phase_result;

typedef struct {
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  ANSA1_POLY_32 a[KEM_PHASE_ID_VARIANTS];
  ANSA1_POLY_32 t[ANSA1_L];
  ANSA1_POLY_32 e_ntt[PROFILE_VARIANTS];
  ANSA1_POLY_32 c_raw[ANSA1_L + 1];
  ANSA1_POLY_32 c_comp[ANSA1_L + 1];
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes[ANSA1_POLY_32_BYTES];
  unsigned char t_bytes[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char ids[KEM_PHASE_ID_VARIANTS][PROFILE_ID_BYTES];
  unsigned char msg[PROFILE_VARIANTS][ANSA1_MSG_BYTES];
  unsigned char seed[PROFILE_VARIANTS][ANSA1_KEM_DERIV_BYTES];
  unsigned char ct_raw[ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
  unsigned char ct_comp[ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)];
  unsigned char k[PROFILE_KEY_BYTES];
  void *master_ctx;
  void *user_ctx;
} phase_ctx;

typedef int (*phase_op)(phase_ctx *ctx, uint32_t iter, uint64_t *checksum);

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
  int64_t sec = (int64_t)end->tv_sec - (int64_t)start->tv_sec;
  int64_t nsec = (int64_t)end->tv_nsec - (int64_t)start->tv_nsec;

  if (nsec < 0) {
    sec--;
    nsec += 1000000000LL;
  }
  if (sec < 0) {
    return 0;
  }
  return (uint64_t)sec * 1000000000ULL + (uint64_t)nsec;
}

static uint64_t checksum_poly(const ANSA1_POLY_32 *a) {
  uint64_t acc = 0xC6BC279692B5C323ULL;

  acc ^= (uint32_t)a->poly[0];
  acc = (acc << 11) | (acc >> (64U - 11U));
  acc ^= (uint32_t)a->poly[ANSA1_N / 3U];
  acc = (acc << 17) | (acc >> (64U - 17U));
  acc ^= (uint32_t)a->poly[ANSA1_N - 1U];
  return acc;
}

static uint64_t mix_checksum_u64(uint64_t acc, uint64_t value) {
  acc ^= value + 0x9E3779B97F4A7C15ULL;
  acc = (acc << 7) | (acc >> (64U - 7U));
  acc *= 0x100000001B3ULL;
  return acc;
}

static void fill_bytes(unsigned char *out, const uint64_t len, uint64_t seed) {
  uint64_t i = 0;

  while (i < len) {
    uint64_t word = splitmix64_next(&seed);
    uint64_t j;

    for (j = 0; j < 8U && i < len; j++, i++) {
      out[i] = (unsigned char)(word >> (8U * j));
    }
  }
}

static int encrypt_to_poly_profile(ANSA1_POLY_32 c[ANSA1_L + 1],
                                   const unsigned char *m,
                                   const unsigned char *seed,
                                   const ANSA1_POLY_32 *a,
                                   const ANSA1_POLY_32 *h,
                                   uint64_t *sample_ns,
                                   uint64_t *mul_dual_ns,
                                   uint64_t *encode_msg_ns,
                                   uint64_t *add_noise_ns) {
  ANSA1_POLY_32 e;
  ANSA1_POLY_32 e_l[ANSA1_L + 1];
  ANSA1_POLY_32 em;
  unsigned char seeds[ANSA1_KEM_SEED_BYTES + 1U];
  struct timespec t0;
  struct timespec t1;
  uint64_t i;
  uint64_t p;

  *sample_ns = 0;
  *mul_dual_ns = 0;
  *encode_msg_ns = 0;
  *add_noise_ns = 0;

  memcpy(seeds, seed, ANSA1_KEM_SEED_BYTES);
  seeds[ANSA1_KEM_SEED_BYTES] = 0U;
  ansa1_fastrandombytes_setseed(seeds, sizeof(seeds));
  clock_gettime(CLOCK_MONOTONIC, &t0);
  ansa1_sample_e_nonnegative(&e);
  ansa1_ntt_nonneg(&e);
  clock_gettime(CLOCK_MONOTONIC, &t1);
  *sample_ns += elapsed_ns(&t0, &t1);
  ansa1_fastrandombytes_reset();

  for (i = 0; i < ANSA1_L + 1; i++) {
    memcpy(seeds, seed, ANSA1_KEM_SEED_BYTES);
    seeds[ANSA1_KEM_SEED_BYTES] = (unsigned char)(i + 1U);
    ansa1_fastrandombytes_setseed(seeds, sizeof(seeds));
    clock_gettime(CLOCK_MONOTONIC, &t0);
    ansa1_sample_e(e_l + i);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    *sample_ns += elapsed_ns(&t0, &t1);
    ansa1_fastrandombytes_reset();
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  ansa1_ntt_mul_intt_dual(&c[0], h, &e, &c[1], a, &e);
  clock_gettime(CLOCK_MONOTONIC, &t1);
  *mul_dual_ns = elapsed_ns(&t0, &t1);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  ansa1_encode_msg_ecc(&em, m, ANSA1_MSG_BYTES);
  clock_gettime(CLOCK_MONOTONIC, &t1);
  *encode_msg_ns = elapsed_ns(&t0, &t1);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  for (p = 0; p < ANSA1_N; p++) {
    c[0].poly[p] = ansa1_con_sub(c[0].poly[p] + e_l[0].poly[p], ANSA1_Q);
    c[1].poly[p] = ansa1_con_sub(c[1].poly[p] + e_l[1].poly[p], ANSA1_Q);
    c[1].poly[p] = ansa1_con_sub(c[1].poly[p] + em.poly[p], ANSA1_Q);
  }
  clock_gettime(CLOCK_MONOTONIC, &t1);
  *add_noise_ns = elapsed_ns(&t0, &t1);
  ansa_clean(seeds, sizeof(seeds));
  return 0;
}

static int setup_ctx(phase_ctx *ctx) {
  uint32_t i;

  memset(ctx, 0, sizeof(*ctx));
  for (i = 0; i < KEM_PHASE_ID_VARIANTS; i++) {
    fill_bytes(ctx->ids[i], sizeof(ctx->ids[i]), 0xA11CE001ULL + i);
  }
  for (i = 0; i < PROFILE_VARIANTS; i++) {
    fill_bytes(ctx->msg[i], sizeof(ctx->msg[i]), 0xBEE00000ULL + i);
    ansa1_kem_g(ctx->seed[i], ctx->msg[i], ANSA1_MSG_BYTES, ctx->ids[0],
                sizeof(ctx->ids[0]), ctx->pkh);
  }

  if (ansa1_keygen(ctx->basis_bytes, ctx->h_bytes, ANSA1_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "setup: keygen failed\n");
    return 1;
  }
  ansa1_load_master_key(&ctx->basis, &ctx->h, ctx->basis_bytes, ctx->h_bytes);
  if (ansa1_public_key_hash(ctx->pkh, &ctx->h) != 0) {
    fprintf(stderr, "setup: public_key_hash failed\n");
    return 1;
  }
  for (i = 0; i < PROFILE_VARIANTS; i++) {
    ansa1_kem_g(ctx->seed[i], ctx->msg[i], ANSA1_MSG_BYTES,
                ctx->ids[i % KEM_PHASE_ID_VARIANTS],
                sizeof(ctx->ids[0]), ctx->pkh);
  }
  for (i = 0; i < KEM_PHASE_ID_VARIANTS; i++) {
    if (ansa1_id2poly(&ctx->a[i], &ctx->h, ctx->pkh, ctx->ids[i],
                      sizeof(ctx->ids[i])) != 0) {
      fprintf(stderr, "setup: id2poly failed for id %u\n", i);
      return 1;
    }
  }
  for (i = 0; i < PROFILE_VARIANTS; i++) {
    unsigned char seeds[ANSA1_KEM_SEED_BYTES + 1U];

    fill_bytes(seeds, ANSA1_KEM_SEED_BYTES, 0xD00D0000ULL + i);
    seeds[ANSA1_KEM_SEED_BYTES] = 0U;
    ansa1_fastrandombytes_setseed(seeds, sizeof(seeds));
    ansa1_sample_e_nonnegative(&ctx->e_ntt[i]);
    ansa1_ntt_nonneg(&ctx->e_ntt[i]);
    ansa1_fastrandombytes_reset();
  }
  if (ansa1_load_master_key_prec(&ctx->master_ctx, &ctx->h, ctx->basis_bytes,
                                 ctx->h_bytes, ANSA1_TRAPDOOR_IMPL) != 0 ||
      ansa1_extract_by_id_prec(ctx->t_bytes, ctx->master_ctx, ctx->ids[0],
                               sizeof(ctx->ids[0])) != 0 ||
      ansa1_load_user_key_prec(&ctx->user_ctx, ctx->t_bytes,
                               (unsigned int)sizeof(ctx->t_bytes), &ctx->h,
                               ctx->pkh, ctx->ids[0],
                               (unsigned int)sizeof(ctx->ids[0])) != 0) {
    fprintf(stderr, "setup: key context failed\n");
    return 1;
  }
  ansa1_encode_poly_vec_nm(ctx->t, ctx->t_bytes, ANSA1_L);

  if (ansa1_encrypt(ctx->ct_raw, ctx->msg[0], ANSA1_MSG_BYTES, &ctx->a[0],
                    &ctx->h, ctx->seed[0], ANSA1_KEM_SEED_BYTES, 0) !=
          (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L) ||
      ansa1_encrypt(ctx->ct_comp, ctx->msg[1], ANSA1_MSG_BYTES, &ctx->a[1],
                    &ctx->h, ctx->seed[1], ANSA1_KEM_SEED_BYTES, 1) !=
          (int)ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)) {
    fprintf(stderr, "setup: encrypt failed\n");
    return 1;
  }
  ansa1_ciphertext_body_decode_ansa_raw(
      ctx->c_raw, ctx->ct_raw + ANSA1_CIPHERTEXT_CONFIG_BYTES);
  ansa1_ciphertext_body_decode_ansa(
      ctx->c_comp, ctx->ct_comp + ANSA1_CIPHERTEXT_CONFIG_BYTES, 1);
  return 0;
}

static void cleanup_ctx(phase_ctx *ctx) {
  ansa1_free_user_key(ctx->user_ctx);
  ansa1_free_master_key(ctx->master_ctx);
}

static int op_id2poly(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 a;
  const unsigned char *id = ctx->ids[iter % KEM_PHASE_ID_VARIANTS];

  if (ansa1_id2poly(&a, &ctx->h, ctx->pkh, id, PROFILE_ID_BYTES) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_id2poly_coeff(phase_ctx *ctx, uint32_t iter,
                            uint64_t *checksum) {
  ANSA1_POLY_32 a;
  const unsigned char *id = ctx->ids[iter % KEM_PHASE_ID_VARIANTS];

  if (ansa1_id2poly_ex(&a, &ctx->h, ctx->pkh, id, PROFILE_ID_BYTES,
                       ID_USAGE_KEM, 0) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&a));
  return 0;
}

static int op_sample_e_ntt(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 e;
  unsigned char seeds[ANSA1_KEM_SEED_BYTES + 1U];

  (void)ctx;
  fill_bytes(seeds, ANSA1_KEM_SEED_BYTES, 0x51500000ULL + iter);
  seeds[ANSA1_KEM_SEED_BYTES] = 0U;
  ansa1_fastrandombytes_setseed(seeds, sizeof(seeds));
  ansa1_sample_e_nonnegative(&e);
  ansa1_ntt_nonneg(&e);
  ansa1_fastrandombytes_reset();
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&e));
  return 0;
}

static int op_mul_intt_dual(phase_ctx *ctx, uint32_t iter,
                            uint64_t *checksum) {
  ANSA1_POLY_32 out0;
  ANSA1_POLY_32 out1;
  const ANSA1_POLY_32 *e = &ctx->e_ntt[iter % PROFILE_VARIANTS];
  const ANSA1_POLY_32 *a = &ctx->a[iter % KEM_PHASE_ID_VARIANTS];

  ansa1_ntt_mul_intt_dual(&out0, &ctx->h, e, &out1, a, e);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out0));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&out1));
  return 0;
}

static int op_encode_raw(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  unsigned char out[ANSA1_CIPHERTEXT_BODY_BYTES_UNCOMPRESSED(ANSA1_L)];

  (void)iter;
  ansa1_ciphertext_body_encode_ansa(out, ctx->c_raw, 0);
  *checksum = mix_checksum_u64(*checksum, out[0] ^ out[sizeof(out) - 1U]);
  return 0;
}

static int op_encode_comp(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  unsigned char out[ANSA1_CIPHERTEXT_BODY_BYTES_COMPRESSED(ANSA1_L)];

  (void)iter;
  ansa1_ciphertext_body_encode_ansa(out, ctx->c_raw, 1);
  *checksum = mix_checksum_u64(*checksum, out[0] ^ out[sizeof(out) - 1U]);
  return 0;
}

static int op_decode_raw(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 c[ANSA1_L + 1];

  (void)iter;
  ansa1_ciphertext_body_decode_ansa_raw(
      c, ctx->ct_raw + ANSA1_CIPHERTEXT_CONFIG_BYTES);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[0]));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[1]));
  return 0;
}

static int op_decode_comp(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  ANSA1_POLY_32 c[ANSA1_L + 1];

  (void)iter;
  ansa1_ciphertext_body_decode_ansa(
      c, ctx->ct_comp + ANSA1_CIPHERTEXT_CONFIG_BYTES, 1);
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[0]));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[1]));
  return 0;
}

static int op_decrypt_raw(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  unsigned char m[ANSA1_MSG_BYTES];

  (void)iter;
  if (ansa1_decrypt(m, sizeof(m), ctx->c_raw, ctx->t) == 0) {
    *checksum = mix_checksum_u64(*checksum, m[0] ^ m[sizeof(m) - 1U]);
  }
  return 0;
}

static int op_decrypt_comp(phase_ctx *ctx, uint32_t iter, uint64_t *checksum) {
  unsigned char m[ANSA1_MSG_BYTES];

  (void)iter;
  if (ansa1_decrypt(m, sizeof(m), ctx->c_comp, ctx->t) == 0) {
    *checksum = mix_checksum_u64(*checksum, m[0] ^ m[sizeof(m) - 1U]);
  }
  return 0;
}

static int op_reencrypt_match_raw(phase_ctx *ctx, uint32_t iter,
                                  uint64_t *checksum) {
  ANSA1_POLY_32 c[ANSA1_L + 1];
  uint64_t s0;
  uint64_t s1;
  uint64_t s2;
  uint64_t s3;
  const uint32_t idx = iter % PROFILE_VARIANTS;
  const uint32_t id_idx = iter % KEM_PHASE_ID_VARIANTS;

  if (encrypt_to_poly_profile(c, ctx->msg[idx], ctx->seed[idx], &ctx->a[id_idx],
                              &ctx->h, &s0, &s1, &s2, &s3) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(
      *checksum,
      (uint64_t)ansa1_ciphertext_body_matches_ansa(
          ctx->ct_raw + ANSA1_CIPHERTEXT_CONFIG_BYTES, c, 0));
  return 0;
}

static int op_reencrypt_match_comp(phase_ctx *ctx, uint32_t iter,
                                   uint64_t *checksum) {
  ANSA1_POLY_32 c[ANSA1_L + 1];
  uint64_t s0;
  uint64_t s1;
  uint64_t s2;
  uint64_t s3;
  const uint32_t idx = iter % PROFILE_VARIANTS;
  const uint32_t id_idx = iter % KEM_PHASE_ID_VARIANTS;

  if (encrypt_to_poly_profile(c, ctx->msg[idx], ctx->seed[idx], &ctx->a[id_idx],
                              &ctx->h, &s0, &s1, &s2, &s3) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(
      *checksum,
      (uint64_t)ansa1_ciphertext_body_matches_ansa(
          ctx->ct_comp + ANSA1_CIPHERTEXT_CONFIG_BYTES, c, 1));
  return 0;
}

static int op_encrypt_breakdown(phase_ctx *ctx, uint32_t iter,
                                uint64_t *checksum) {
  ANSA1_POLY_32 c[ANSA1_L + 1];
  uint64_t sample_ns;
  uint64_t mul_dual_ns;
  uint64_t encode_msg_ns;
  uint64_t add_noise_ns;
  const uint32_t idx = iter % PROFILE_VARIANTS;
  const uint32_t id_idx = iter % KEM_PHASE_ID_VARIANTS;

  if (encrypt_to_poly_profile(c, ctx->msg[idx], ctx->seed[idx], &ctx->a[id_idx],
                              &ctx->h, &sample_ns, &mul_dual_ns,
                              &encode_msg_ns, &add_noise_ns) != 0) {
    return 1;
  }
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[0]));
  *checksum = mix_checksum_u64(*checksum, checksum_poly(&c[1]));
  return 0;
}

static int run_phase(phase_ctx *ctx, const char *name, phase_op op,
                     phase_result *result) {
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  uint32_t i;
  uint64_t checksum = 0xC6BC279692B5C323ULL;

  memset(result, 0, sizeof(*result));
  result->name = name;

  for (i = 0; i < KEM_PHASE_WARMUP; i++) {
    if (op(ctx, i, &checksum) != 0) {
      fprintf(stderr, "%s warmup failed at iter=%u\n", name, i);
      return 1;
    }
  }

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < KEM_PHASE_ROUNDS; i++) {
    if (op(ctx, i, &checksum) != 0) {
      fprintf(stderr, "%s failed at iter=%u\n", name, i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);

  {
    volatile uint64_t measured_ns = elapsed_ns(&t0, &t1);
    volatile unsigned long long measured_cycles =
        (unsigned long long)(c1 - c0);
    result->total_ns = measured_ns;
    result->total_cycles = measured_cycles;
  }
  result->checksum = checksum;
  return 0;
}

static void print_phase(const phase_result *r) {
  const double ns_op = (double)r->total_ns / (double)KEM_PHASE_ROUNDS;
  const double cycles_op =
      (double)r->total_cycles / (double)KEM_PHASE_ROUNDS;
  const double ops_s = 1000000000.0 / ns_op;

  printf("%-28s ns/op=%10.2f ops/s=%10.2f cycles/op=%10.2f checksum=%016llx\n",
         r->name, ns_op, ops_s, cycles_op, (unsigned long long)r->checksum);
}

int main(void) {
  phase_ctx ctx;
  phase_result results[] = {
      {"id2poly", 0, 0, 0},
      {"id2poly_coeff", 0, 0, 0},
      {"sample_e_ntt", 0, 0, 0},
      {"mul_intt_dual", 0, 0, 0},
      {"encrypt_to_poly", 0, 0, 0},
      {"encode_raw", 0, 0, 0},
      {"encode_comp", 0, 0, 0},
      {"decode_raw", 0, 0, 0},
      {"decode_comp", 0, 0, 0},
      {"decrypt_raw", 0, 0, 0},
      {"decrypt_comp", 0, 0, 0},
      {"reencrypt_match_raw", 0, 0, 0},
      {"reencrypt_match_comp", 0, 0, 0},
  };
  phase_op ops[] = {
      op_id2poly,
      op_id2poly_coeff,
      op_sample_e_ntt,
      op_mul_intt_dual,
      op_encrypt_breakdown,
      op_encode_raw,
      op_encode_comp,
      op_decode_raw,
      op_decode_comp,
      op_decrypt_raw,
      op_decrypt_comp,
      op_reencrypt_match_raw,
      op_reencrypt_match_comp,
  };
  uint32_t i;

  printf("ANSA1 KEM phase profile\n");
  printf("  warmup rounds   : %u\n", KEM_PHASE_WARMUP);
  printf("  measured rounds : %u\n\n", KEM_PHASE_ROUNDS);
  printf("  ID variants     : %u\n\n", KEM_PHASE_ID_VARIANTS);

  if (setup_ctx(&ctx) != 0) {
    return 1;
  }
  for (i = 0; i < (uint32_t)(sizeof(results) / sizeof(results[0])); i++) {
    if (run_phase(&ctx, results[i].name, ops[i], &results[i]) != 0) {
      cleanup_ctx(&ctx);
      return 1;
    }
    print_phase(&results[i]);
  }
  cleanup_ctx(&ctx);
  return 0;
}
