/* ****************************** *
 * ANSA-KEM                      *
 * ****************************** */

#include "ansa_kem.h"
#include "ansa_hash.h"
#include "id2poly.h"
#include "ciphertext_codec_internal.h"
#include "encode.h"
#include "fastrandombytes.h"
#include "ntt.h"
#include "param.h"
#include "poly.h"
#include "randombytes.h"
#include "red.h"
#include "sample_z.h"

#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static int ansa2_normalize_pkh(unsigned char out[ANSA2_PKH_BYTES],
                               const ANSA2_POLY_32 *h,
                               const unsigned char *pkh) {
  if (out == NULL) {
    return 1;
  }
  if (pkh != NULL) {
    memcpy(out, pkh, ANSA2_PKH_BYTES);
    return 0;
  }
  return ansa2_public_key_hash(out, h);
}

typedef struct {
  uint32_t magic;
  uint32_t id_len;
  ANSA2_POLY_32 a;
  ANSA2_POLY_32 t[ANSA2_L];
  unsigned char z[ANSA2_UKH_BYTES];
  unsigned char pkh[ANSA2_PKH_BYTES];
  unsigned char id[];
} ansa2_user_key_prec_st;

#define ANSA2_USER_KEY_PREC_MAGIC 0x41555031U

void ansa2_kem_g(unsigned char *out, const unsigned char *m, const unsigned int m_len,
                 const unsigned char *id, const unsigned int id_len,
                 const unsigned char *pkh) {
  KeccakWidth1600_SpongeInstance shake256_state;
  unsigned char tag = (unsigned char)'K';

  if (out == NULL || m == NULL || id == NULL || pkh == NULL) {
    return;
  }
  
#if 1
  KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, &tag, 1U);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, pkh, ANSA2_PKH_BYTES);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, id, id_len);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, m, m_len);
  KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);
  KeccakWidth1600_SpongeSqueeze(&shake256_state, out, ANSA2_KEM_DERIV_BYTES);

  ansa_clean(&shake256_state, sizeof(shake256_state));
#else
  unsigned char kem_seed[ANSA2_MSG_BYTES + ANSA2_PKH_BYTES + 1 + 256];
  unsigned char *ptr = kem_seed;
  unsigned int off = 0;
  
  if(id_len > 256){
	ptr = malloc(ANSA2_MSG_BYTES + ANSA2_PKH_BYTES + 1 + id_len);
	if(!ptr)
		return;
  }
  ptr[off] = tag;
  off++;
  memcpy(ptr + off, pkh, ANSA2_PKH_BYTES);
  off += ANSA2_PKH_BYTES;
  memcpy(ptr + off, id, id_len);
  off += id_len;
  memcpy(ptr + off, m, ANSA2_MSG_BYTES);
  off += ANSA2_MSG_BYTES;
  SHAKE256(out, ANSA2_KEM_DERIV_BYTES, ptr, off);
  ansa_clean(ptr, ANSA2_MSG_BYTES);
  if(ptr != kem_seed)
  	free(ptr);
#endif
}

static int ansa2_encrypt_to_poly(ANSA2_POLY_32 c[ANSA2_L + 1],
                                  const unsigned char *m,
                                  const unsigned int m_len,
                                  const ANSA2_POLY_32 *a,
                                  const ANSA2_POLY_32 *h,
                                  const unsigned char *seed,
                                  const unsigned int seed_len) {
  ANSA2_POLY_32 e;
  ANSA2_POLY_32 e_l[ANSA2_L + 1];
  ANSA2_POLY_32 em;
  unsigned char seeds[ANSA2_KEM_SEED_BYTES + 1U];
  uint64_t i;
  uint64_t p;

  if(ANSA2_KEM_SEED_BYTES != seed_len || ANSA2_MSG_BYTES != m_len)
  	return -1;
  
  memcpy(seeds, seed, seed_len);
  seeds[seed_len] = 0U;
  ansa2_fastrandombytes_setseed(seeds, (int)sizeof(seeds));

  ansa2_sample_e(&e);
  ansa2_ntt(&e);
  ansa2_fastrandombytes_reset();

  for (i = 0; i < ANSA2_L + 1; i++) {
    memcpy(seeds, seed, seed_len);
    seeds[ANSA2_KEM_SEED_BYTES] = (unsigned char)(i + 1U);
    ansa2_fastrandombytes_setseed(seeds, (int)sizeof(seeds));
    ansa2_sample_e(e_l + i);
    ansa2_fastrandombytes_reset();
  }

  ansa2_ntt_mul_intt_dual(&c[0], h, &e, &c[1], a, &e);
  for (p = 0; p < ANSA2_N; p++) {
    c[0].poly[p] = ansa2_con_sub(c[0].poly[p] + e_l[0].poly[p], ANSA2_Q);
  }

  ansa2_encode_msg_ecc(&em, m, m_len);
  for (p = 0; p < ANSA2_N; p++) {
    c[1].poly[p] = ansa2_con_sub(c[1].poly[p] + e_l[1].poly[p], ANSA2_Q);
    c[1].poly[p] = ansa2_con_sub(c[1].poly[p] + em.poly[p], ANSA2_Q);
  }

  ansa_clean(seeds, sizeof(seeds));
  return 0;
}

int ansa2_encrypt(unsigned char *ct, const unsigned char *m, const unsigned int m_len,
                  const ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
                  const unsigned char *seed, const unsigned int seed_len, const int comp) {
  ANSA2_POLY_32 c[ANSA2_L + 1];
  uint64_t offset = 0;
  int ret;
  
  ret = ansa2_encrypt_to_poly(c, m, m_len, a, h, seed, seed_len);
  if(ret != 0)
  	return -1;
  ct[offset++] = (unsigned char)ANSA2_CIPHERTEXT_CONFIG_DEFAULT;
  offset += ansa2_ciphertext_body_encode_ansa(ct + offset, c, comp);
  return (int)offset;
}

static int ansa2_encrypt_matches_ct(const unsigned char *ct, const int ct_len,
                                    const int comp, const unsigned char *m,
                                    const unsigned int m_len,
                                    const ANSA2_POLY_32 *a,
                                    const ANSA2_POLY_32 *h,
                                    const unsigned char *seed,
                                    const unsigned int seed_len) {
  ANSA2_POLY_32 c[ANSA2_L + 1];
  const int expected_len =
      comp ? (int)ANSA2_CIPHERTEXT_BYTES_COMPRESSED(ANSA2_L)
           : (int)ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L);
  int match;

  if (ct_len != expected_len || ct[0] != ANSA2_CIPHERTEXT_CONFIG_DEFAULT) {
    return 0;
  }
  if (ansa2_encrypt_to_poly(c, m, m_len, a, h, seed, seed_len) != 0) {
    return 0;
  }
  match = ansa2_ciphertext_body_matches_ansa(
      ct + ANSA2_CIPHERTEXT_CONFIG_BYTES, c, comp);
  ansa_clean(c, sizeof(c));
  return match;
}

int ansa2_decrypt(unsigned char *m, const unsigned int m_len, const ANSA2_POLY_32 *c,
                  const ANSA2_POLY_32 *t) {
  ANSA2_POLY_32 v;
  uint64_t p;
  int ret;

  ansa2_ntt_mul_intt(&v, &c[0], &t[0]);

  for (p = 0; p < ANSA2_N; p++) {
    v.poly[p] = ansa2_con_add(c[1].poly[p] - v.poly[p], ANSA2_Q);
  }

  ret = ansa2_decode_msg_ecc(m, &v, m_len);
  ansa2_clean_poly(&v);
  return ret;
}

int ansa2_encap(unsigned char *ct, unsigned char *k,
                       const unsigned char *id, const unsigned int id_len,
                       const ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
                       const unsigned char *pkh, const int comp) {
  unsigned char m[ANSA2_MSG_BYTES];
  unsigned char seed_kdf[ANSA2_KEM_DERIV_BYTES];
  int offset;

  if (ansa2_randombytes(m, sizeof(m)) != 0) {
    return -1;
  }
  ansa2_kem_g(seed_kdf, m, ANSA2_MSG_BYTES, id, id_len, pkh);
  offset = ansa2_encrypt(ct, m, ANSA2_MSG_BYTES, a, h, seed_kdf, ANSA2_KEM_SEED_BYTES, comp);
  memcpy(k, seed_kdf + ANSA2_KEM_SEED_BYTES, ANSA2_SHAREDKEY_BYTES);

  ansa_clean(seed_kdf, sizeof(seed_kdf));
  ansa_clean(m, sizeof(m));
  ansa2_fastrandombytes_reset();
  return offset;
}

int ansa2_encap_by_id(unsigned char *ct, unsigned char *k,
                      const unsigned char *id, const unsigned int id_len,
                      const ANSA2_POLY_32 *h, const unsigned char *pkh,
                      const int comp) {
  ANSA2_POLY_32 a;
  unsigned char pkh_buf[ANSA2_PKH_BYTES];

  if (ansa2_normalize_pkh(pkh_buf, h, pkh) != 0) {
    return -1;
  }
  if (ansa2_id2poly(&a, h, pkh_buf, id, id_len) != 0) {
    return -1;
  }

  return ansa2_encap(ct, k, id, id_len, &a, h, pkh_buf, comp);
}

static void ansa2_user_key_hash(unsigned char out [ANSA2_UKH_BYTES ], const ANSA2_POLY_32 * t) {
	unsigned char tcode[ANSA2_POLY_32_BYTES + 1];
    int i;

	tcode[0] = 'Z';
	i = (int)ansa2_decode_poly(tcode + 1, t);
	SHAKE256(out, ANSA2_UKH_BYTES, tcode, i + 1);
	ansa_clean(tcode, sizeof(tcode));
	return;
}

static void ansa2_j_fail_hash(unsigned char out[ANSA2_KEM_DERIV_BYTES],
                              const unsigned char z[ANSA2_UKH_BYTES],
                              const unsigned char *ct, const int ct_len) {
  KeccakWidth1600_SpongeInstance shake256_state;
  unsigned char tag = (unsigned char)'J';

  if (out == NULL || z == NULL || ct == NULL || ct_len < 0) {
    return;
  }

  KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, &tag, 1U);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, z, ANSA2_UKH_BYTES);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, ct, (size_t)ct_len);
  KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);
  KeccakWidth1600_SpongeSqueeze(&shake256_state, out, ANSA2_KEM_DERIV_BYTES);
  ansa_clean(&shake256_state, sizeof(shake256_state));
}

static inline unsigned char ansa2_ct_mask_eq_int(int x, int y) {
  uint32_t q = (uint32_t)(x ^ y);

  q = (q | (uint32_t)(-(int32_t)q)) >> 31;
  return (unsigned char)(q - 1U);
}

static void ansa2_ct_select_bytes(unsigned char *dst, const unsigned char *a,
                                  const unsigned char *b, size_t len,
                                  unsigned char mask_a) {
  size_t i;
  unsigned char mask_b = (unsigned char)~mask_a;

  for (i = 0; i < len; i++) {
    dst[i] = (unsigned char)((a[i] & mask_a) | (b[i] & mask_b));
  }
}

int ansa2_load_user_key_prec(void **ctx, const unsigned char *user_key,
                             const unsigned int key_len,
                             const ANSA2_POLY_32 *h,
                             const unsigned char *pkh,
                             const unsigned char *id,
                             const unsigned int id_len) {
  ansa2_user_key_prec_st *st;
  size_t alloc_len;

  if (ctx == NULL || user_key == NULL || h == NULL || id == NULL ||
      key_len != (unsigned int)ANSA2_IDKEY_BYTES(ANSA2_L)) {
    return -1;
  }
  if (*ctx != NULL) {
    return -1;
  }

  alloc_len = sizeof(*st) + (size_t)id_len;
  st = (ansa2_user_key_prec_st *)malloc(alloc_len);
  if (st == NULL) {
    return -1;
  }
  memset(st, 0, alloc_len);

  if (ansa2_normalize_pkh(st->pkh, h, pkh) != 0 ||
      ansa2_id2poly(&st->a, h, st->pkh, id, id_len) != 0) {
    ansa_clean(st, alloc_len);
    free(st);
    return -1;
  }

  ansa2_encode_poly_vec_nm(st->t, user_key, ANSA2_L);
  ansa2_user_key_hash(st->z, &st->t[0]);
  st->magic = ANSA2_USER_KEY_PREC_MAGIC;
  st->id_len = id_len;
  memcpy(st->id, id, id_len);
  *ctx = st;
  return 0;
}

int ansa2_free_user_key(void *ctx) {
  ansa2_user_key_prec_st *st = (ansa2_user_key_prec_st *)ctx;
  size_t alloc_len;

  if (st == NULL) {
    return 0;
  }
  if (st->magic != ANSA2_USER_KEY_PREC_MAGIC) {
    return -1;
  }
  alloc_len = sizeof(*st) + (size_t)st->id_len;
  ansa_clean(st, alloc_len);
  free(st);
  return 0;
}

int ansa2_decap(unsigned char *k, const unsigned char *ct,
                       const int ct_len, const unsigned char *id,
                       const unsigned int id_len, const ANSA2_POLY_32 *a,
                       const ANSA2_POLY_32 *h, const unsigned char *pkh,
                       const ANSA2_POLY_32 *t, const unsigned char *z) {
  ANSA2_POLY_32 c[ANSA2_L + 1];
  unsigned char barm[ANSA2_MSG_BYTES];
  unsigned char m[ANSA2_MSG_BYTES];
  unsigned char tz[ANSA2_UKH_BYTES];
  unsigned char kdf_value[ANSA2_KEM_DERIV_BYTES];
  unsigned char bad[ANSA2_KEM_DERIV_BYTES];
  unsigned char good_mask;
  int ret;
  int comp = 0;
  int match;
  unsigned char pkh_buf[ANSA2_PKH_BYTES];
  ANSA2_POLY_32 id_a;

  if ((ct_len != ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(ANSA2_L)) &&
      ct_len != (int)ANSA2_CIPHERTEXT_BYTES_COMPRESSED(ANSA2_L)) {
    return -1;
  }
  if (ct[0] != ANSA2_CIPHERTEXT_CONFIG_DEFAULT) {
    return -1;
  }
	  
  if (ansa2_normalize_pkh(pkh_buf, h, pkh) != 0) {
	return -1;
  }

  if(a == NULL){
    if (ansa2_id2poly(&id_a, h, pkh_buf, id, id_len) != 0) {
      return -2;
    }
    a = &id_a;
  }

  if(z == NULL){
  	ansa2_user_key_hash(tz, t);
	z = tz;
  }

  if (ct_len == (int)ANSA2_CIPHERTEXT_BYTES_COMPRESSED(ANSA2_L)) {
    comp = 1;
  }
  if (comp) {
    ansa2_ciphertext_body_decode_ansa(
        c, ct + ANSA2_CIPHERTEXT_CONFIG_BYTES, 1);
  } else {
    ansa2_ciphertext_body_decode_ansa_raw(
        c, ct + ANSA2_CIPHERTEXT_CONFIG_BYTES);
  }

  ret = ansa2_decrypt(m, ANSA2_MSG_BYTES, c, t);
  ansa2_j_fail_hash(bad, z, ct, ct_len);
  if(z == tz)
	  ansa_clean(tz, sizeof(tz));

  ansa2_ct_select_bytes(barm, m, bad, sizeof(barm),
                        ansa2_ct_mask_eq_int(ret, 1));

  ansa2_kem_g(kdf_value, barm, ANSA2_MSG_BYTES, id, id_len, pkh_buf);
  match = ansa2_encrypt_matches_ct(ct, ct_len, comp, barm, ANSA2_MSG_BYTES, a,
                                   h, kdf_value, ANSA2_KEM_SEED_BYTES);

  good_mask = (unsigned char)(ansa2_ct_mask_eq_int(ret, 1) &
                              ansa2_ct_mask_eq_int(match, 1));
  ansa2_ct_select_bytes(k,
                        kdf_value + ANSA2_KEM_SEED_BYTES,
                        bad + ANSA2_KEM_SEED_BYTES,
                        ANSA2_SHAREDKEY_BYTES,
                        good_mask);

  ansa_clean(kdf_value, sizeof(kdf_value));
  ansa_clean(barm, sizeof(barm));
  ansa_clean(m, sizeof(m));
  ansa_clean(bad, sizeof(bad));
  return 0;
}

int ansa2_decap_by_prec(unsigned char *k, const unsigned char *ct,
                        const int ct_len, const ANSA2_POLY_32 *h,
                        const unsigned char *pkh, const void *ctx) {
  const ansa2_user_key_prec_st *st = (const ansa2_user_key_prec_st *)ctx;

  if (st == NULL || h == NULL || st->magic != ANSA2_USER_KEY_PREC_MAGIC) {
    return -1;
  }
  if (pkh != NULL && memcmp(pkh, st->pkh, ANSA2_PKH_BYTES) != 0) {
    return -1;
  }

  return ansa2_decap(k, ct, ct_len, st->id, st->id_len, &st->a, h, st->pkh,
                     st->t, st->z);
}
					
