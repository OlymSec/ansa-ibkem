#include "cpucycles.h"
#include "ansa_kem.h"
#include "ansa_hash.h"
#include "encode.h"
#include "ansa1_ibe_section4.h"
#include "id2poly.h"
#include "kgc.h"
#include "ntt.h"
#include "poly.h"
#include "randombytes.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

#ifndef ANSA_CORR_ROUNDS
#define ANSA_CORR_ROUNDS 128U
#endif
#ifndef ANSA_BENCH_ROUNDS
#define ANSA_BENCH_ROUNDS 100000U
#endif
#define ANSA_ID_BYTES 32U
#define ANSA_MSG_BYTES ANSA1_MSG_BYTES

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

static uint64_t elapsed_ns(const struct timespec *start,
                           const struct timespec *end) {
  return (uint64_t)(end->tv_sec - start->tv_sec) * 1000000000ULL +
         (uint64_t)(end->tv_nsec - start->tv_nsec);
}

static void print_bench_result(const char *name, uint32_t rounds,
                               uint64_t total_ns,
                               unsigned long long total_cycles) {
  double total_ms = (double)total_ns / 1000000.0;
  double avg_us = (double)total_ns / (double)rounds / 1000.0;
  double avg_cycles = (double)total_cycles / (double)rounds;
  double tps = ((double)rounds * 1000000000.0) / (double)total_ns;

  printf("%-24s rounds=%u total=%.3f ms avg=%.3f us tps=%.2f ops/s "
         "total_cycles=%llu avg_cycles=%.2f\n",
         name, rounds, total_ms, avg_us, tps, total_cycles, avg_cycles);
}

static void compute_ansa_z(unsigned char z[ANSA1_UKH_BYTES],
                           const ANSA1_POLY_32 *t) {
  unsigned char tcode[ANSA1_POLY_32_BYTES + 1];
  uint32_t len;

  tcode[0] = 'Z';
  len = ansa1_decode_poly(tcode + 1, t);
  SHAKE256(z, ANSA1_UKH_BYTES, tcode, len + 1);
  ansa_clean(tcode, sizeof(tcode));
}

static void compute_ansa_bad(
    unsigned char bad[ANSA1_KEM_DERIV_BYTES],
    const unsigned char z[ANSA1_UKH_BYTES],
                             const unsigned char *ct, const uint32_t ct_len) {
  unsigned char buf[ANSA1_UKH_BYTES +
                    ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L) + 1U];

  buf[0] = 'J';
  memcpy(buf + 1U, z, ANSA1_UKH_BYTES);
  memcpy(buf + 1U + ANSA1_UKH_BYTES, ct, ct_len);
  SHAKE256(bad, ANSA1_KEM_DERIV_BYTES, buf,
           ANSA1_UKH_BYTES + ct_len + 1);
  ansa_clean(buf, sizeof(buf));
}

static int run_ansa_correctness(const ANSA1_MAT_32 *basis,
                                const ANSA1_POLY_32 *h,
                                const ANSA1_POLY_32 *t,
                                const ANSA1_POLY_32 *a,
                                const unsigned char *id,
                                const unsigned int id_len) {
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char user_key[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char z[ANSA1_UKH_BYTES];
  void *user_ctx = NULL;
  uint32_t ok = 1;
  uint32_t rounds;
  uint32_t direct_success_fail = 0;
  uint32_t direct_success_returns_m = 0;
  uint32_t direct_failure_fail = 0;
  uint32_t api_comp_fail = 0;
  uint32_t api_uncomp_fail = 0;

  (void)basis;
  if (ansa1_public_key_hash(pkh, h) != 0) {
    fprintf(stderr, "ansa test: public_key_hash failed\n");
    return 1;
  }
  ansa1_decode_poly_vec(user_key, t, ANSA1_L);
  if (ansa1_load_user_key_prec(&user_ctx, user_key, (unsigned int)sizeof(user_key),
                               h, pkh, id, id_len) != 0) {
    fprintf(stderr, "ansa test: load_user_key_prec failed\n");
    return 1;
  }
  compute_ansa_z(z, t);
  for (rounds = 0; rounds < ANSA_CORR_ROUNDS; rounds++) {
    unsigned char m[ANSA_MSG_BYTES];
    unsigned char seed_kdf[ANSA1_KEM_DERIV_BYTES];
    unsigned char k_dec[ANSA1_SHAREDKEY_BYTES];
    unsigned char ct_comp[ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)];
    unsigned char ct_uncomp[ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
    unsigned char bad[ANSA1_KEM_SEED_BYTES + ANSA1_SHAREDKEY_BYTES];
    unsigned char k_api[ANSA1_SHAREDKEY_BYTES];
    unsigned char k_api_dec[ANSA1_SHAREDKEY_BYTES];
    unsigned char ct_api_comp[ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)];
    unsigned char ct_api_uncomp[ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
    int ct_api_comp_len;
    int ct_api_uncomp_len;

    if (ansa1_randombytes(m, sizeof(m)) != 0) {
      fprintf(stderr, "ansa test: randombytes(m) failed\n");
      return 1;
    }

    ansa1_kem_g(seed_kdf, m, ANSA_MSG_BYTES, id, (int)id_len, pkh);
    if (ansa1_encrypt(ct_comp, m, ANSA_MSG_BYTES, a, h, seed_kdf,
                      ANSA1_KEM_SEED_BYTES, 1) != (int)sizeof(ct_comp)) {
      fprintf(stderr, "ansa test: direct compressed encrypt failed\n");
      return 1;
    }

    if (ansa1_decap(k_dec, ct_comp, (int)sizeof(ct_comp), id, id_len, a, h,
                    pkh, t, z) != 0) {
      fprintf(stderr, "ansa test: direct compressed decap failed\n");
      return 1;
    }
    if (memcmp(k_dec, seed_kdf + ANSA1_KEM_SEED_BYTES, ANSA1_SHAREDKEY_BYTES) != 0) {
      direct_success_fail++;
      if (memcmp(k_dec, m, ANSA1_SHAREDKEY_BYTES) == 0) {
        direct_success_returns_m++;
      }
    }

    ct_comp[ANSA1_CIPHERTEXT_CONFIG_BYTES] ^= 0x01;
    compute_ansa_bad(bad, z, ct_comp, sizeof(ct_comp));
    if (ansa1_decap(k_dec, ct_comp, (int)sizeof(ct_comp), id, id_len, a, h,
                    pkh, t, z) != 0) {
      fprintf(stderr, "ansa test: tampered compressed decap failed\n");
      return 1;
    }
    if (memcmp(k_dec, bad + ANSA1_KEM_SEED_BYTES, ANSA1_SHAREDKEY_BYTES) != 0) {
      direct_failure_fail++;
    }

    if (ansa1_encrypt(ct_uncomp, m, ANSA_MSG_BYTES, a, h, seed_kdf,
                      ANSA1_KEM_SEED_BYTES, 0) !=
        (int)sizeof(ct_uncomp)) {
      fprintf(stderr, "ansa test: direct uncompressed encrypt failed\n");
      return 1;
    }
    if (ansa1_decap(k_dec, ct_uncomp, (int)sizeof(ct_uncomp), id, id_len, a, h,
                    pkh, t, z) != 0) {
      fprintf(stderr, "ansa test: direct uncompressed decap failed\n");
      return 1;
    }
    if (memcmp(k_dec, seed_kdf + ANSA1_KEM_SEED_BYTES, ANSA1_SHAREDKEY_BYTES) != 0) {
      direct_success_fail++;
      if (memcmp(k_dec, m, ANSA1_SHAREDKEY_BYTES) == 0) {
        direct_success_returns_m++;
      }
    }

    ct_api_comp_len = ansa1_encap_by_id(ct_api_comp, k_api, id, id_len, h, pkh, 1);
    if (ct_api_comp_len != (int)sizeof(ct_api_comp)) {
      fprintf(stderr, "ansa test: unexpected compressed ct_len=%d\n",
              ct_api_comp_len);
      return 1;
    }
    if (ansa1_decap_by_prec(k_api_dec, ct_api_comp, ct_api_comp_len, h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa test: api compressed decap failed\n");
      ansa1_free_user_key(user_ctx);
      return 1;
    }
    if (memcmp(k_api_dec, k_api, ANSA1_SHAREDKEY_BYTES) != 0) {
      api_comp_fail++;
    }

    memset(ct_api_uncomp, 0xA5, sizeof(ct_api_uncomp));
    ct_api_uncomp_len =
        ansa1_encap_by_id(ct_api_uncomp, k_api, id, id_len, h, pkh, 0);
    if (ct_api_uncomp_len !=
        (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)) {
      fprintf(stderr, "ansa test: unexpected uncompressed ct_len=%d\n",
              ct_api_uncomp_len);
      return 1;
    }
    if (ansa1_decap_by_prec(k_api_dec, ct_api_uncomp, ct_api_uncomp_len, h,
                            pkh, user_ctx) != 0) {
      fprintf(stderr, "ansa test: api uncompressed decap failed\n");
      ansa1_free_user_key(user_ctx);
      return 1;
    }
    if (memcmp(k_api_dec, k_api, ANSA1_SHAREDKEY_BYTES) != 0) {
      api_uncomp_fail++;
    }
  }

  printf("ANSA correctness summary:\n");
  printf("  direct success mismatches : %u / %u\n", direct_success_fail,
         2U * ANSA_CORR_ROUNDS);
  printf("  direct success returned m : %u / %u\n", direct_success_returns_m,
         2U * ANSA_CORR_ROUNDS);
  printf("  direct failure mismatches : %u / %u\n", direct_failure_fail,
         ANSA_CORR_ROUNDS);
  printf("  api compressed mismatches : %u / %u\n", api_comp_fail,
         ANSA_CORR_ROUNDS);
  printf("  api uncompressed mismatches: %u / %u\n", api_uncomp_fail,
         ANSA_CORR_ROUNDS);

  if (direct_success_fail != 0 || direct_failure_fail != 0 ||
      api_comp_fail != 0 || api_uncomp_fail != 0) {
    ok = 0;
  }
  ansa1_free_user_key(user_ctx);
  return ok ? 0 : 1;
}

static int run_ansa_bench(const ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                          const ANSA1_POLY_32 *t, const unsigned char *id,
                          const unsigned int id_len) {
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char user_key[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char z[ANSA1_UKH_BYTES];
  void *user_ctx = NULL;
  struct timespec t0;
  struct timespec t1;
  long long c0;
  long long c1;
  unsigned char ct_comp[ANSA1_CIPHERTEXT_BYTES_COMPRESSED(ANSA1_L)];
  unsigned char ct_uncomp[ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
  unsigned char k[ANSA1_SHAREDKEY_BYTES];
  unsigned char k_ref[ANSA1_SHAREDKEY_BYTES];
  unsigned char m[ANSA_MSG_BYTES];
  unsigned char seed_kdf[ANSA1_KEM_DERIV_BYTES];
  uint32_t ct_len;
  uint64_t total_ns;
  unsigned long long total_cycles;
  uint32_t i;

  if (ansa1_randombytes(m, sizeof(m)) != 0) {
    fprintf(stderr, "ansa benchmark: randombytes(m) failed\n");
    return 1;
  }
  if (ansa1_public_key_hash(pkh, h) != 0) {
    fprintf(stderr, "ansa benchmark: public_key_hash failed\n");
    return 1;
  }
  ansa1_decode_poly_vec(user_key, t, ANSA1_L);
  if (ansa1_load_user_key_prec(&user_ctx, user_key, (unsigned int)sizeof(user_key),
                               h, pkh, id, id_len) != 0) {
    fprintf(stderr, "ansa benchmark: load_user_key_prec failed\n");
    return 1;
  }
  compute_ansa_z(z, t);
  ansa1_kem_g(seed_kdf, m, ANSA_MSG_BYTES, id, (int)id_len, pkh);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    ct_len = ansa1_encrypt(ct_comp, m, ANSA_MSG_BYTES, a, h, seed_kdf,
                           ANSA1_KEM_SEED_BYTES, 1);
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (ct_len != sizeof(ct_comp)) {
    fprintf(stderr, "ansa benchmark: compressed pack len=%u\n", ct_len);
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encrypt_comp_fixed", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    ct_len = ansa1_encrypt(ct_uncomp, m, ANSA_MSG_BYTES, a, h, seed_kdf,
                           ANSA1_KEM_SEED_BYTES, 0);
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (ct_len != ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)) {
    fprintf(stderr, "ansa benchmark: raw pack len=%u\n", ct_len);
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encrypt_raw_fixed", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    ct_len = ansa1_encap(ct_comp, k, id, id_len, a, h, pkh, 1);
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (ct_len != sizeof(ct_comp)) {
    fprintf(stderr, "ansa benchmark: compressed same-id encap len=%u\n", ct_len);
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encap_comp_sameid", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  if (ansa1_encap(ct_comp, k_ref, id, id_len, a, h, pkh, 1) !=
      (int)sizeof(ct_comp)) {
    fprintf(stderr, "ansa benchmark: compressed same-id decap prep failed\n");
    return 1;
  }
  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_decap(k, ct_comp, (int)sizeof(ct_comp), id, id_len, a, h, pkh,
                    t, z) != 0) {
      fprintf(stderr,
              "ansa benchmark: compressed same-id decap failed at %u\n", i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (memcmp(k, k_ref, sizeof(k)) != 0) {
    fprintf(stderr, "ansa benchmark: compressed same-id decap key mismatch\n");
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_decap_comp_sameid", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    ct_len = ansa1_encap(ct_uncomp, k, id, id_len, a, h, pkh, 0);
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (ct_len != ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)) {
    fprintf(stderr, "ansa benchmark: raw same-id encap len=%u\n", ct_len);
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encap_raw_sameid", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  if (ansa1_encap(ct_uncomp, k_ref, id, id_len, a, h, pkh, 0) !=
      (int)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)) {
    fprintf(stderr, "ansa benchmark: raw same-id decap prep failed\n");
    return 1;
  }
  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_decap(k, ct_uncomp, (int)sizeof(ct_uncomp), id, id_len, a, h,
                    pkh, t, z) != 0) {
      fprintf(stderr, "ansa benchmark: raw same-id decap failed at %u\n", i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  if (memcmp(k, k_ref, sizeof(k)) != 0) {
    fprintf(stderr, "ansa benchmark: raw same-id decap key mismatch\n");
    return 1;
  }
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_decap_raw_sameid", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  ansa_clean(seed_kdf, sizeof(seed_kdf));
  ansa_clean(m, sizeof(m));
  ansa_clean(ct_comp, sizeof(ct_comp));
  ansa_clean(ct_uncomp, sizeof(ct_uncomp));
  ansa_clean(z, sizeof(z));
  ansa_clean(k_ref, sizeof(k_ref));

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_encap_by_id(ct_comp, k, id, id_len, h, pkh, 1) <= 0) {
      fprintf(stderr, "ansa benchmark: compressed encaps failed at %u\n", i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encap_comp", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_decap_by_prec(k, ct_comp, (int)sizeof(ct_comp), h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa benchmark: compressed decap failed at %u\n", i);
      ansa1_free_user_key(user_ctx);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_decap_comp", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_encap_by_id(ct_uncomp, k, id, id_len, h, pkh, 0) <= 0) {
      fprintf(stderr, "ansa benchmark: uncompressed encaps failed at %u\n", i);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_encap_raw", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);

  clock_gettime(CLOCK_MONOTONIC, &t0);
  c0 = ansa1_cpucycles();
  for (i = 0; i < ANSA_BENCH_ROUNDS; i++) {
    if (ansa1_decap_by_prec(k, ct_uncomp, (int)sizeof(ct_uncomp), h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa benchmark: uncompressed decap failed at %u\n", i);
      ansa1_free_user_key(user_ctx);
      return 1;
    }
  }
  c1 = ansa1_cpucycles();
  clock_gettime(CLOCK_MONOTONIC, &t1);
  total_ns = elapsed_ns(&t0, &t1);
  total_cycles = (unsigned long long)(c1 - c0);
  print_bench_result("ansa1_decap_raw", ANSA_BENCH_ROUNDS, total_ns,
                     total_cycles);
  ansa1_free_user_key(user_ctx);
  return 0;
}

int main(void) {
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  ANSA1_POLY_32 t[ANSA1_L];
  ANSA1_POLY_32 a;
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes[ANSA1_POLY_32_BYTES];
  unsigned char t_bytes[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char id[ANSA_ID_BYTES];
  int correctness_ok;

  print_ansa_params();

  if (ansa1_ibe_section4_selfcheck() != 0) {
    return 1;
  }
  if (ansa1_randombytes(id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa test: randombytes(id) failed\n");
    return 1;
  }
  if (ansa1_keygen(basis_bytes, h_bytes, ANSA1_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "ansa test: keygen failed\n");
    return 1;
  }
  ansa1_load_master_key(&basis, &h, basis_bytes, h_bytes);
  if (ansa1_extract_by_id(t_bytes, &basis, &h, id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa test: extract_by_id failed\n");
    return 1;
  }
  ansa1_encode_poly_nm(t, t_bytes);
  if (ansa1_id2poly(&a, &h, NULL, id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa test: id2poly failed\n");
    return 1;
  }

  correctness_ok = (run_ansa_correctness(&basis, &h, t, &a, id, sizeof(id)) == 0);
  if (!correctness_ok) {
    fprintf(stderr,
            "ANSA correctness check failed; see summary above for mismatches.\n");
  } else {
    printf("ANSA correctness summary: PASS\n");
  }

  if (run_ansa_bench(&a, &h, t, id, sizeof(id)) != 0) {
    return 1;
  }
  return correctness_ok ? 0 : 1;
}
