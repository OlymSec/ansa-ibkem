/* ****************************** *
 * ANSA-KEM                      *
 * ****************************** */

#ifndef ANSA2_KEM_H
#define ANSA2_KEM_H

#include "poly.h"
#include "id2poly.h"

#include <stdint.h>

#define ANSA2_KEM_SEED_BYTES ANSA2_MSG_BYTES
#define ANSA2_SHAREDKEY_BYTES 32U
#define ANSA2_KEM_DERIV_BYTES (ANSA2_KEM_SEED_BYTES + ANSA2_SHAREDKEY_BYTES)

void ansa2_kem_g(unsigned char *out, const unsigned char *m, const unsigned int m_len,
                 const unsigned char *id, const unsigned int id_len,
                 const unsigned char *pkh);

#define ANSA2_UKH_BYTES 48U

int ansa2_encrypt(unsigned char *ct, const unsigned char *m, const unsigned int m_len,
                  const ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
                  const unsigned char *seed, const unsigned int seed_len,
                  const int comp);

int ansa2_decrypt(unsigned char *m, const unsigned int m_len, const ANSA2_POLY_32 *c,
                  const ANSA2_POLY_32 *t);

int ansa2_encap(unsigned char *ct, unsigned char *k,
				   const unsigned char *id, const unsigned int id_len,
				   const ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
				   const unsigned char *pkh, const int comp);

int ansa2_decap(unsigned char *k, const unsigned char *ct,
				  const int ct_len, const unsigned char *id,
				  const unsigned int id_len, const ANSA2_POLY_32 *a,
				  const ANSA2_POLY_32 *h, const unsigned char *pkh,
				  const ANSA2_POLY_32 *t, const unsigned char *z);

int ansa2_encap_by_id(unsigned char *ct, unsigned char *k,
                  const unsigned char *id, const unsigned int id_len,
                  const ANSA2_POLY_32 *h, const unsigned char *pkh,
                  const int comp);

int ansa2_load_user_key_prec(void **ctx, const unsigned char *user_key,
                             const unsigned int key_len,
                             const ANSA2_POLY_32 *h,
                             const unsigned char *pkh,
                             const unsigned char *id,
                             const unsigned int id_len);

int ansa2_free_user_key(void *ctx);

int ansa2_decap_by_prec(unsigned char *k, const unsigned char *ct,
                        const int ct_len, const ANSA2_POLY_32 *h,
                        const unsigned char *pkh, const void *ctx);

#endif
