#include "ansa_hash.h"
#include "ansa_antrag_bridge.h"
#include "ansa_kem.h"
#include "encode.h"
#include "id2poly.h"
#include "kgc.h"
#include "ntt.h"
#include "red.h"

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int check_u64(const char *name, const uint64_t got,
                     const uint64_t want) {
  if (got != want) {
    fprintf(stderr, "ansa1 conformance: %s got %llu, want %llu\n", name,
            (unsigned long long)got, (unsigned long long)want);
    return 1;
  }
  return 0;
}

static int check_double(const char *name, const double got,
                        const double want) {
  const double tol = fabs(want) * 1e-12 + 1e-9;

  if (fabs(got - want) > tol) {
    fprintf(stderr, "ansa1 conformance: %s got %.15g, want %.15g\n", name,
            got, want);
    return 1;
  }
  return 0;
}

static double expected_r(void) {
  return 1.29;
}

static double expected_sigma0(void) {
  return 74.8434330346237;
}

static double expected_norm0(void) {
  return 11471952.831299998;
}

static double expected_sigma1(void) {
  return 4369.265007591818;
}

static int check_parameters(void) {
  int fail = 0;

  fail |= check_u64("N", ANSA1_N, 1024U);
  fail |= check_u64("q", ANSA1_Q, 8380417U);
  fail |= check_u64("L", ANSA1_L, 1U);
  fail |= check_u64("trapdoor", ANSA1_TRAPDOOR_IMPL,
                    ANSA1_TRAPDOOR_IMPL_ANTRAG);
  fail |= check_u64("QS_LOG", ANSA_QS_LOG, 48U);
  fail |= check_u64("du", ANSA1_CT_DU, 21U);
  fail |= check_u64("dv", ANSA1_CT_DV, 4U);
  fail |= check_u64("poly bytes", ANSA1_POLY_32_BYTES, 2944U);
  fail |= check_u64("mat bytes", ANSA1_MAT_32_BYTES, 11776U);
  fail |= check_u64("id key bytes", ANSA1_IDKEY_BYTES(ANSA1_L), 2944U);
  fail |= check_u64("ciphertext bytes", ANSA1_CIPHERTEXT_BYTES(ANSA1_L),
                    3201U);
  fail |= check_u64("raw ciphertext bytes",
                    ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L), 5889U);
  fail |= check_double("R", (double)ANSA1_ANTRAG_R, expected_r());
  fail |= check_double("R^2", (double)ANSA1_ANTRAG_R_SQUARE,
                       expected_r() * expected_r());
  fail |= check_double("sigma0", ansa1_sigma_l[0], expected_sigma0());
  fail |= check_double("sigma1", ansa1_sigma_l[1], expected_sigma1());
  fail |= check_double("norm_l[0]", ansa1_norm_l[0], expected_norm0());
  fail |= check_double("alpha from norm",
                       sqrt(ansa1_norm_l[0] / (double)ANSA1_Q),
                       sqrt(expected_norm0() / (double)ANSA1_Q));

  return fail;
}

static void fill_seed(unsigned char seed[32], const uint32_t tag) {
  uint64_t state = 0x243F6A8885A308D3ULL ^ (uint64_t)tag;
  uint32_t i;
  uint32_t j;

  for (i = 0; i < 4; i++) {
    state += 0x9E3779B97F4A7C15ULL;
    state = (state ^ (state >> 30)) * 0xBF58476D1CE4E5B9ULL;
    state = (state ^ (state >> 27)) * 0x94D049BB133111EBULL;
    state ^= state >> 31;
    for (j = 0; j < 8; j++) {
      seed[8U * i + j] = (unsigned char)(state >> (8U * j));
    }
  }
}

static void fill_bytes(unsigned char *out, const size_t len,
                       const uint32_t tag) {
  size_t i;

  for (i = 0; i < len; i++) {
    out[i] = (unsigned char)((17U * (unsigned)i + 29U * tag + 3U) & 0xffU);
  }
}

static int verify_ntru_equation(const ANSA1_MAT_32 *basis) {
  __int128 acc[ANSA1_N];
  uint32_t i;
  uint32_t j;

  memset(acc, 0, sizeof(acc));
  for (i = 0; i < ANSA1_N; i++) {
    const int64_t fi = -(int64_t)basis->mat[0][1].poly[i];
    const int64_t gi = (int64_t)basis->mat[0][0].poly[i];

    for (j = 0; j < ANSA1_N; j++) {
      const int64_t Fj = -(int64_t)basis->mat[1][1].poly[j];
      const int64_t Gj = (int64_t)basis->mat[1][0].poly[j];
      const __int128 term =
          (__int128)fi * (__int128)Gj - (__int128)gi * (__int128)Fj;
      const uint32_t k = i + j;

      if (k >= ANSA1_N) {
        acc[k - ANSA1_N] -= term;
      } else {
        acc[k] += term;
      }
    }
  }

  if (acc[0] != (__int128)ANSA1_Q) {
    return 1;
  }
  for (i = 1; i < ANSA1_N; i++) {
    if (acc[i] != 0) {
      return 1;
    }
  }
  return 0;
}

static int derive_public_key(ANSA1_POLY_32 *derived_h,
                             const ANSA1_MAT_32 *basis) {
  ANSA1_POLY_32 f_ntt;
  ANSA1_POLY_32 g_ntt;
  uint32_t i;

  for (i = 0; i < ANSA1_N; i++) {
    g_ntt.poly[i] = basis->mat[0][0].poly[i];
    f_ntt.poly[i] = -basis->mat[0][1].poly[i];
  }
  ansa1_ntt(&g_ntt);
  ansa1_ntt(&f_ntt);
  for (i = 0; i < ANSA1_N; i++) {
    if (f_ntt.poly[i] == 0) {
      return 1;
    }
    derived_h->poly[i] = ansa1_ntt_domain_div_coeff(g_ntt.poly[i],
                                                     f_ntt.poly[i]);
  }
  return 0;
}

static void user_key_hash(unsigned char out[ANSA1_UKH_BYTES],
                          const ANSA1_POLY_32 *t) {
  unsigned char tcode[ANSA1_POLY_32_BYTES + 1U];
  uint32_t len;

  tcode[0] = (unsigned char)'Z';
  len = ansa1_decode_poly(tcode + 1U, t);
  SHAKE256(out, ANSA1_UKH_BYTES, tcode, len + 1U);
  ansa_clean(tcode, sizeof(tcode));
}

static void j_fail_hash(unsigned char out[ANSA1_KEM_DERIV_BYTES],
                        const unsigned char z[ANSA1_UKH_BYTES],
                        const unsigned char *ct, const uint32_t ct_len) {
  unsigned char buf[ANSA1_UKH_BYTES + ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L) +
                    1U];

  buf[0] = (unsigned char)'J';
  memcpy(buf + 1U, z, ANSA1_UKH_BYTES);
  memcpy(buf + 1U + ANSA1_UKH_BYTES, ct, ct_len);
  SHAKE256(out, ANSA1_KEM_DERIV_BYTES, buf, ANSA1_UKH_BYTES + ct_len + 1U);
  ansa_clean(buf, sizeof(buf));
}

int main(void) {
  ANSA1_MAT_32 basis;
  ANSA1_MAT_32 basis_loaded;
  ANSA1_MAT_32 basis_roundtrip;
  ANSA1_POLY_32 h;
  ANSA1_POLY_32 h_loaded;
  ANSA1_POLY_32 h_prec;
  ANSA1_POLY_32 h_roundtrip;
  ANSA1_POLY_32 h_derived;
  ANSA1_POLY_32 a;
  ANSA1_POLY_32 t_poly[ANSA1_L];
  unsigned char basis_bytes[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes[ANSA1_POLY_32_BYTES];
  unsigned char basis_bytes2[ANSA1_MAT_32_BYTES];
  unsigned char h_bytes2[ANSA1_POLY_32_BYTES];
  unsigned char id[32];
  unsigned char msg[ANSA1_MSG_BYTES];
  unsigned char seed[32];
  unsigned char seed_kdf[ANSA1_KEM_DERIV_BYTES];
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char z[ANSA1_UKH_BYTES];
  unsigned char bad[ANSA1_KEM_DERIV_BYTES];
  unsigned char t_direct[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char t_prec[ANSA1_IDKEY_BYTES(ANSA1_L)];
  unsigned char ct_comp[ANSA1_CIPHERTEXT_BYTES(ANSA1_L)];
  unsigned char ct_raw[ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L)];
  unsigned char k_dec[ANSA1_SHAREDKEY_BYTES];
  void *master_ctx = NULL;
  void *user_ctx = NULL;
  uint64_t attempts = 0;
  int status = 1;

  if (check_parameters() != 0) {
    goto cleanup;
  }
  if (ansa1_antrag_sampler_selfcheck() != 0) {
    fprintf(stderr, "ansa1 conformance: sampler CDT self-check failed\n");
    goto cleanup;
  }

  fill_seed(seed, 1U);
  if (ansa1_antrag_keygen(&basis, &h, seed, &attempts) != 0) {
    fprintf(stderr, "ansa1 conformance: deterministic keygen failed\n");
    goto cleanup;
  }
  if (attempts == 0U) {
    fprintf(stderr, "ansa1 conformance: invalid keygen attempt count\n");
    goto cleanup;
  }
  if (verify_ntru_equation(&basis) != 0) {
    fprintf(stderr, "ansa1 conformance: NTRU equation check failed\n");
    goto cleanup;
  }
  if (derive_public_key(&h_derived, &basis) != 0 ||
      memcmp(&h_derived, &h, sizeof(h)) != 0) {
    fprintf(stderr, "ansa1 conformance: public key derivation mismatch\n");
    goto cleanup;
  }

  if (ansa1_decode_mat64(basis_bytes, &basis) != ANSA1_MAT_32_BYTES ||
      ansa1_decode_poly(h_bytes, &h) != ANSA1_POLY_32_BYTES) {
    fprintf(stderr, "ansa1 conformance: master key serialization length mismatch\n");
    goto cleanup;
  }
  ansa1_encode_mat64(&basis_roundtrip, basis_bytes);
  ansa1_encode_poly_nm(&h_roundtrip, h_bytes);
  if (memcmp(&basis_roundtrip, &basis, sizeof(basis)) != 0 ||
      memcmp(&h_roundtrip, &h, sizeof(h)) != 0) {
    fprintf(stderr, "ansa1 conformance: master key serialization roundtrip failed\n");
    goto cleanup;
  }
  if (ansa1_decode_mat64(basis_bytes2, &basis_roundtrip) !=
          ANSA1_MAT_32_BYTES ||
      ansa1_decode_poly(h_bytes2, &h_roundtrip) != ANSA1_POLY_32_BYTES ||
      memcmp(basis_bytes2, basis_bytes, sizeof(basis_bytes)) != 0 ||
      memcmp(h_bytes2, h_bytes, sizeof(h_bytes)) != 0) {
    fprintf(stderr, "ansa1 conformance: master key serialization is not canonical\n");
    goto cleanup;
  }

  ansa1_load_master_key(&basis_loaded, &h_loaded, basis_bytes, h_bytes);
  if (memcmp(&basis_loaded, &basis, sizeof(basis)) != 0 ||
      memcmp(&h_loaded, &h, sizeof(h)) != 0) {
    fprintf(stderr, "ansa1 conformance: load_master_key mismatch\n");
    goto cleanup;
  }
  if (ansa1_load_master_key_prec(&master_ctx, &h_prec, basis_bytes, h_bytes,
                                 ANSA1_TRAPDOOR_IMPL) != 0 ||
      memcmp(&h_prec, &h, sizeof(h)) != 0) {
    fprintf(stderr, "ansa1 conformance: load_master_key_prec failed\n");
    goto cleanup;
  }

  fill_bytes(id, sizeof(id), 2U);
  if (ansa1_extract_by_id(t_direct, &basis_loaded, &h_loaded, id,
                          (unsigned int)sizeof(id)) != 0 ||
      ansa1_extract_by_id_prec(t_prec, master_ctx, id,
                               (unsigned int)sizeof(id)) != 0) {
    fprintf(stderr, "ansa1 conformance: KGC extraction failed\n");
    goto cleanup;
  }
  if (memcmp(t_direct, t_prec, sizeof(t_direct)) != 0) {
    fprintf(stderr, "ansa1 conformance: direct/precomputed extraction mismatch\n");
    goto cleanup;
  }

  if (ansa1_public_key_hash(pkh, &h_loaded) != 0 ||
      ansa1_id2poly(&a, &h_loaded, pkh, id, (unsigned int)sizeof(id)) != 0) {
    fprintf(stderr, "ansa1 conformance: id2poly/public key hash failed\n");
    goto cleanup;
  }
  if (ansa1_load_user_key_prec(&user_ctx, t_direct, (unsigned int)sizeof(t_direct),
                               &h_loaded, pkh, id,
                               (unsigned int)sizeof(id)) != 0) {
    fprintf(stderr, "ansa1 conformance: load_user_key_prec failed\n");
    goto cleanup;
  }

  fill_bytes(msg, sizeof(msg), 3U);
  ansa1_kem_g(seed_kdf, msg, ANSA1_MSG_BYTES, id, (unsigned int)sizeof(id),
              pkh);
  if (ansa1_encrypt(ct_comp, msg, ANSA1_MSG_BYTES, &a, &h_loaded, seed_kdf,
                    ANSA1_KEM_SEED_BYTES, 1) != (int)sizeof(ct_comp) ||
      ansa1_decap_by_prec(k_dec, ct_comp, (int)sizeof(ct_comp), &h_loaded, pkh,
                          user_ctx) != 0 ||
      memcmp(k_dec, seed_kdf + ANSA1_KEM_SEED_BYTES,
             ANSA1_SHAREDKEY_BYTES) != 0) {
    fprintf(stderr, "ansa1 conformance: compressed KEM roundtrip failed\n");
    goto cleanup;
  }
  if (ansa1_encrypt(ct_raw, msg, ANSA1_MSG_BYTES, &a, &h_loaded, seed_kdf,
                    ANSA1_KEM_SEED_BYTES, 0) != (int)sizeof(ct_raw) ||
      ansa1_decap_by_prec(k_dec, ct_raw, (int)sizeof(ct_raw), &h_loaded, pkh,
                          user_ctx) != 0 ||
      memcmp(k_dec, seed_kdf + ANSA1_KEM_SEED_BYTES,
             ANSA1_SHAREDKEY_BYTES) != 0) {
    fprintf(stderr, "ansa1 conformance: raw KEM roundtrip failed\n");
    goto cleanup;
  }

  ansa1_encode_poly_vec_nm(t_poly, t_direct, ANSA1_L);
  user_key_hash(z, &t_poly[0]);
  ct_comp[ANSA1_CIPHERTEXT_CONFIG_BYTES] ^= 1U;
  j_fail_hash(bad, z, ct_comp, (uint32_t)sizeof(ct_comp));
  if (ansa1_decap_by_prec(k_dec, ct_comp, (int)sizeof(ct_comp), &h_loaded, pkh,
                          user_ctx) != 0 ||
      memcmp(k_dec, bad + ANSA1_KEM_SEED_BYTES,
             ANSA1_SHAREDKEY_BYTES) != 0) {
    fprintf(stderr, "ansa1 conformance: J-fail path mismatch\n");
    goto cleanup;
  }

  status = 0;

cleanup:
  if (user_ctx != NULL) {
    ansa1_free_user_key(user_ctx);
  }
  if (master_ctx != NULL) {
    ansa1_free_master_key(master_ctx);
  }
  if (status == 0) {
    printf("ANSA1 conformance: PASS (Qs=2^%d, R=%.2f, sigma1=%.12f, ct=%u/%u bytes, keygen_attempts=%llu)\n",
           ANSA_QS_LOG, (double)ANSA1_ANTRAG_R,
           (double)ANSA1_ANTRAG_SIGMA1,
           (unsigned)ANSA1_CIPHERTEXT_BYTES(ANSA1_L),
           (unsigned)ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA1_L),
           (unsigned long long)attempts);
  }
  return status;
}
