#include "ansa_hash.h"
#include "ansa_kem.h"
#include "encode.h"
#include "ibe_section4.h"
#include "id2poly.h"
#include "kgc.h"
#include "ntt.h"
#include "poly.h"
#include "randombytes.h"
#include "red.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

#define ANSA_SPEC_ROUNDS 64U
#define ANSA_SPEC_ID_BYTES 32U
#define ANSA_SPEC_MSG_BYTES ANSA2_MSG_BYTES

static int parse_ansa_ct(ANSA2_POLY_32 c[2], const unsigned char *ct,
                         const int ct_len, const int comp) {
  const unsigned char *body;

  if (comp) {
    if (ct_len != (int)ANSA2_CIPHERTEXT_BYTES_COMPRESSED(ANSA2_L)) {
      return 0;
    }
  } else {
    if (ct_len != (int)ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L)) {
      return 0;
    }
  }
  if (ct[0] != ANSA2_CIPHERTEXT_CONFIG_DEFAULT) {
    return 0;
  }
  body = ct + ANSA2_CIPHERTEXT_CONFIG_BYTES;
  if (comp) {
    ansa2_encode_poly_du_nm(c + 0, body);
    ansa2_encode_poly_dv_nm(c + 1, body + ANSA2_POLY_DU_BYTES);
  } else {
    ansa2_encode_poly_vec_plain_nm(c, body, 2);
  }
  return 1;
}

static void spec_g_kem(unsigned char out[ANSA2_KEM_DERIV_BYTES],
                       const unsigned char m[ANSA_SPEC_MSG_BYTES],
                       const unsigned char *id, const unsigned int id_len,
                       const ANSA2_POLY_32 *h) {
  unsigned char pkh[ANSA2_PKH_BYTES];
  KeccakWidth1600_SpongeInstance shake256_state;
  unsigned char tag = (unsigned char)'K';

  if (ansa2_public_key_hash(pkh, h) != 0) {
    memset(out, 0, ANSA2_KEM_DERIV_BYTES);
    return;
  }
  KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, &tag, 1U);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, pkh, sizeof(pkh));
  KeccakWidth1600_SpongeAbsorb(&shake256_state, id, id_len);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, m, ANSA_SPEC_MSG_BYTES);
  KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);
  KeccakWidth1600_SpongeSqueeze(&shake256_state, out, ANSA2_KEM_DERIV_BYTES);
  ansa_clean(&shake256_state, sizeof(shake256_state));
}

static void spec_z_t(unsigned char out[ANSA2_UKH_BYTES],
                     const ANSA2_POLY_32 *t) {
  unsigned char tcode[ANSA2_POLY_32_BYTES + 1];
  uint32_t len;

  tcode[0] = 'Z';
  len = ansa2_decode_poly(tcode + 1, t);
  SHAKE256(out, ANSA2_UKH_BYTES, tcode, len + 1);
  ansa_clean(tcode, sizeof(tcode));
}

static void spec_j_fail(unsigned char out[ANSA2_KEM_DERIV_BYTES],
                        const unsigned char z[ANSA2_UKH_BYTES],
                        const unsigned char *ct, const uint32_t ct_len) {
  unsigned char buf[ANSA2_UKH_BYTES +
                    ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L) + 1U];

  buf[0] = 'J';
  memcpy(buf + 1U, z, ANSA2_UKH_BYTES);
  memcpy(buf + 1U + ANSA2_UKH_BYTES, ct, ct_len);
  SHAKE256(out, ANSA2_KEM_DERIV_BYTES, buf,
           ANSA2_UKH_BYTES + ct_len + 1);
  ansa_clean(buf, sizeof(buf));
}

static int spec_ansa_decrypt_msg(unsigned char m[ANSA_SPEC_MSG_BYTES], const ANSA2_POLY_32 c[2],
                                 const ANSA2_POLY_32 *t) {
  ANSA2_POLY_32 c0_ntt;
  ANSA2_POLY_32 v;
  uint32_t p;

  memcpy(&c0_ntt, c + 0, sizeof(c0_ntt));
  ansa2_ntt(&c0_ntt);
  ansa2_ntt_mul_intt(&v, &c0_ntt, &t[0]);
  for (p = 0; p < ANSA2_N; p++) {
    v.poly[p] = ansa2_con_add(c[1].poly[p] - v.poly[p], ANSA2_Q);
  }
  return ansa2_decode_msg_ecc(m, &v, ANSA_SPEC_MSG_BYTES);
}

static int spec_reencrypt_matches(const unsigned char *ct, const int ct_len,
                                  const int comp, const ANSA2_POLY_32 *a,
                                  const unsigned char *id,
                                  const unsigned int id_len,
                                  const ANSA2_POLY_32 *h,
                                  const ANSA2_POLY_32 *t,
                                  unsigned char good_key[ANSA2_SHAREDKEY_BYTES],
                                  int *decode_ok, int *match_ok) {
  ANSA2_POLY_32 c[2];
  unsigned char m[ANSA_SPEC_MSG_BYTES];
  unsigned char seed_kdf[ANSA2_KEM_DERIV_BYTES];
  unsigned char re_ct[ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L)];
  int re_ct_len;

  if (!parse_ansa_ct(c, ct, ct_len, comp)) {
    return 0;
  }

  *decode_ok = spec_ansa_decrypt_msg(m, c, t);
  if (!*decode_ok) {
    memset(good_key, 0, ANSA2_SHAREDKEY_BYTES);
    *match_ok = 0;
    return 1;
  }

  spec_g_kem(seed_kdf, m, id, id_len, h);
  memcpy(good_key, seed_kdf + ANSA2_KEM_SEED_BYTES, ANSA2_SHAREDKEY_BYTES);
  re_ct_len =
      ansa2_encrypt(re_ct, m, ANSA_SPEC_MSG_BYTES, a, h, seed_kdf,
                    ANSA2_KEM_SEED_BYTES, comp);
  *match_ok = (re_ct_len == ct_len && memcmp(re_ct, ct, (size_t)re_ct_len) == 0);
  ansa_clean(re_ct, sizeof(re_ct));
  ansa_clean(seed_kdf, sizeof(seed_kdf));
  ansa_clean(m, sizeof(m));
  return 1;
}

int main(void) {
  ANSA2_MAT_32 basis;
  ANSA2_POLY_32 h;
  ANSA2_POLY_32 t[ANSA2_L];
  ANSA2_POLY_32 a;
  unsigned char basis_bytes[ANSA2_MAT_32_BYTES];
  unsigned char h_bytes[ANSA2_POLY_32_BYTES];
  unsigned char t_bytes[ANSA2_IDKEY_BYTES(ANSA2_L)];
  unsigned char id[ANSA_SPEC_ID_BYTES];
  void *user_ctx = NULL;
  uint32_t i;
  uint32_t gkem_fail = 0;
  uint32_t jfail_fail = 0;
  uint32_t reencryption_fail = 0;

  if (ansa2_ibe_section4_selfcheck() != 0) {
    return 1;
  }
  if (ansa2_randombytes(id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa spec: randombytes(id) failed\n");
    return 1;
  }
  if (ansa2_keygen(basis_bytes, h_bytes, ANSA2_TRAPDOOR_IMPL) != 0) {
    fprintf(stderr, "ansa spec: keygen failed\n");
    return 1;
  }
  ansa2_load_master_key(&basis, &h, basis_bytes, h_bytes);
  if (ansa2_extract_by_id(t_bytes, &basis, &h, id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa spec: extract_by_id failed\n");
    return 1;
  }
  ansa2_encode_poly_nm(t, t_bytes);
  if (ansa2_id2poly(&a, &h, NULL, id, sizeof(id)) != 0) {
    fprintf(stderr, "ansa spec: id2poly failed\n");
    return 1;
  }
  if (ansa2_load_user_key_prec(&user_ctx, t_bytes, (unsigned int)sizeof(t_bytes),
                               &h, NULL, id, (unsigned int)sizeof(id)) != 0) {
    fprintf(stderr, "ansa spec: load_user_key_prec failed\n");
    return 1;
  }

  for (i = 0; i < ANSA_SPEC_ROUNDS; i++) {
    unsigned char m[ANSA_SPEC_MSG_BYTES];
    unsigned char spec_g[ANSA2_KEM_DERIV_BYTES];
    unsigned char impl_g[ANSA2_KEM_DERIV_BYTES];
    unsigned char z[ANSA2_UKH_BYTES];
    unsigned char bad[ANSA2_KEM_DERIV_BYTES];
    unsigned char k_good[ANSA2_SHAREDKEY_BYTES];
    unsigned char k_dec[ANSA2_SHAREDKEY_BYTES];
    unsigned char ct_comp[ANSA2_CIPHERTEXT_BYTES_COMPRESSED(ANSA2_L)];
    unsigned char ct_raw[ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L)];
    int decode_ok;
    int match_ok;

    if (ansa2_randombytes(m, sizeof(m)) != 0) {
      fprintf(stderr, "ansa spec: randombytes(m) failed\n");
      return 1;
    }

    unsigned char pkh[ANSA2_PKH_BYTES];

    spec_g_kem(spec_g, m, id, sizeof(id), &h);
    if (ansa2_public_key_hash(pkh, &h) != 0) {
      fprintf(stderr, "ansa spec: public_key_hash failed\n");
      return 1;
    }
    ansa2_kem_g(impl_g, m, ANSA_SPEC_MSG_BYTES, id, (int)sizeof(id), pkh);
    if (memcmp(spec_g, impl_g, sizeof(spec_g)) != 0) {
      gkem_fail++;
    }

    if (ansa2_encrypt(ct_comp, m, ANSA_SPEC_MSG_BYTES, &a, &h, spec_g,
                      ANSA2_KEM_SEED_BYTES, 1) != (int)sizeof(ct_comp)) {
      fprintf(stderr, "ansa spec: compressed encrypt failed\n");
      return 1;
    }
    if (ansa2_encrypt(ct_raw, m, ANSA_SPEC_MSG_BYTES, &a, &h, spec_g,
                      ANSA2_KEM_SEED_BYTES, 0) != (int)sizeof(ct_raw)) {
      fprintf(stderr, "ansa spec: raw encrypt failed\n");
      return 1;
    }

    spec_z_t(z, &t[0]);
    spec_j_fail(bad, z, ct_comp, sizeof(ct_comp));
    if (ansa2_decap_by_prec(k_dec, ct_comp, (int)sizeof(ct_comp), &h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa spec: compressed decap failed\n");
      ansa2_free_user_key(user_ctx);
      return 1;
    }
    if (!spec_reencrypt_matches(ct_comp, sizeof(ct_comp), 1, &a, id, sizeof(id),
                                &h, t,
                                k_good, &decode_ok, &match_ok) ||
        !decode_ok || !match_ok || memcmp(k_dec, k_good, ANSA2_SHAREDKEY_BYTES) != 0) {
      reencryption_fail++;
    }

    ct_comp[ANSA2_CIPHERTEXT_CONFIG_BYTES] ^= 0x01;
    spec_j_fail(bad, z, ct_comp, sizeof(ct_comp));
    if (ansa2_decap_by_prec(k_dec, ct_comp, (int)sizeof(ct_comp), &h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa spec: tampered compressed decap failed\n");
      ansa2_free_user_key(user_ctx);
      return 1;
    }
    if (memcmp(k_dec, bad + ANSA2_KEM_SEED_BYTES, ANSA2_SHAREDKEY_BYTES) != 0) {
      jfail_fail++;
    }
    if (!spec_reencrypt_matches(ct_comp, sizeof(ct_comp), 1, &a, id, sizeof(id),
                                &h, t,
                                k_good, &decode_ok, &match_ok) ||
        (decode_ok && match_ok)) {
      reencryption_fail++;
    }

    if (ansa2_decap_by_prec(k_dec, ct_raw, (int)sizeof(ct_raw), &h, pkh,
                            user_ctx) != 0) {
      fprintf(stderr, "ansa spec: raw decap failed\n");
      ansa2_free_user_key(user_ctx);
      return 1;
    }
    if (!spec_reencrypt_matches(ct_raw, sizeof(ct_raw), 0, &a, id, sizeof(id),
                                &h, t,
                                k_good, &decode_ok, &match_ok) ||
        !decode_ok || !match_ok || memcmp(k_dec, k_good, ANSA2_SHAREDKEY_BYTES) != 0) {
      reencryption_fail++;
    }
  }

  printf("ANSA spec assertions:\n");
  printf("  G_kem(K,pkh,id,m) : %s (%u/%u failures)\n",
         gkem_fail ? "FAIL" : "PASS", gkem_fail, ANSA_SPEC_ROUNDS);
  printf("  J_fail        : %s (%u/%u failures)\n",
         jfail_fail ? "FAIL" : "PASS", jfail_fail, ANSA_SPEC_ROUNDS);
  printf("  reencryption  : %s (%u/%u failures)\n",
         reencryption_fail ? "FAIL" : "PASS", reencryption_fail,
         3U * ANSA_SPEC_ROUNDS);

  ansa2_free_user_key(user_ctx);
  return (gkem_fail | jfail_fail | reencryption_fail) ? 1 : 0;
}
