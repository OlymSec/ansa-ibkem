/* ****************************** *
 * ANSA-KEM                      *
 * ****************************** */

#ifndef ANSA1_KEM_H
#define ANSA1_KEM_H

#include "poly.h"
#include "id2poly.h"

#include <stdint.h>

#define ANSA1_KEM_SEED_BYTES ANSA1_MSG_BYTES
#define ANSA1_SHAREDKEY_BYTES 32U
#define ANSA1_KEM_DERIV_BYTES (ANSA1_KEM_SEED_BYTES + ANSA1_SHAREDKEY_BYTES)

void ansa1_kem_g(unsigned char *out, const unsigned char *m,
                 const unsigned int m_len,
                 const unsigned char *id, const unsigned int id_len,
                 const unsigned char *pkh);

#define ANSA1_UKH_BYTES 48U

int ansa1_encrypt(unsigned char *ct, const unsigned char *m,
                  const unsigned int m_len,
                  const ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                  const unsigned char *seed, const unsigned int seed_len,
                  const int comp);

int ansa1_decrypt(unsigned char *m, const unsigned int m_len,
                  const ANSA1_POLY_32 *c,
                  const ANSA1_POLY_32 *t);

int ansa1_encap(unsigned char *ct, unsigned char *k,
				   const unsigned char *id, const unsigned int id_len,
				   const ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
				   const unsigned char *pkh, const int comp);

int ansa1_decap(unsigned char *k, const unsigned char *ct,
				  const int ct_len, const unsigned char *id,
				  const unsigned int id_len, const ANSA1_POLY_32 *a,
				  const ANSA1_POLY_32 *h, const unsigned char *pkh,
				  const ANSA1_POLY_32 *t, const unsigned char *z);

int ansa1_encap_by_id(unsigned char *ct, unsigned char *k,
                  const unsigned char *id, const unsigned int id_len,
                  const ANSA1_POLY_32 *h, const unsigned char *pkh,
                  const int comp);

int ansa1_load_user_key_prec(void **ctx, const unsigned char *user_key,
                             const unsigned int key_len,
                             const ANSA1_POLY_32 *h,
                             const unsigned char *pkh,
                             const unsigned char *id,
                             const unsigned int id_len);

int ansa1_free_user_key(void *ctx);

int ansa1_decap_by_prec(unsigned char *k, const unsigned char *ct,
                        const int ct_len, const ANSA1_POLY_32 *h,
                        const unsigned char *pkh, const void *ctx);

#endif
