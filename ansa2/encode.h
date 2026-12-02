/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Encode/Decode                  *
 * ****************************** */

#ifndef ANSA2_ENCODE_H
#define ANSA2_ENCODE_H

#include "mat.h"
#include "poly.h"
#include <stdint.h>

#define ANSA2_ECC_OUTER_CODE_BYTES 64U
#define ANSA2_ECC_REP_FACTOR 4U
#define ANSA2_ECC_PACKED_CODE_BITS (ANSA2_ECC_OUTER_CODE_BYTES * 8U)

#define ANSA2_COEFF_BITS 23
/* For odd ANSA2_Q, centered range [-((ANSA2_Q-1)/2), (ANSA2_Q-1)/2] maps to [0, ANSA2_Q-1]. */
#define ANSA2_COEFF_BIAS ((ANSA2_Q - 1) / 2)

#ifndef ANSA2_CT_DU
#define ANSA2_CT_DU 23
#endif

#ifndef ANSA2_CT_DV
#define ANSA2_CT_DV 5
#endif

#if (ANSA2_COEFF_BITS <= 0) || (ANSA2_COEFF_BITS > 62)
#error "ANSA2_COEFF_BITS must be in the range 1..62"
#endif
#if (ANSA2_Q % 2) == 0
#error "ANSA2_Q must be odd for centered coefficient encoding"
#endif
#if ((1ULL << ANSA2_COEFF_BITS) <= (ANSA2_Q - 1))
#error "ANSA2_COEFF_BITS too small to encode coefficients modulo ANSA2_Q"
#endif

#define ANSA2_POLY_32_BYTES ((ANSA2_N * ANSA2_COEFF_BITS + 7) / 8)
#define ANSA2_POLY_32_BYTES_FULL (ANSA2_N * sizeof(int32_t))
#define ANSA2_POLY_COMPRESSED_BYTES(bits) ((ANSA2_N * (bits) + 7) / 8)
#define ANSA2_POLY_DU_BYTES ANSA2_POLY_COMPRESSED_BYTES(ANSA2_CT_DU)
#define ANSA2_POLY_DV_BYTES ANSA2_POLY_COMPRESSED_BYTES(ANSA2_CT_DV)
#define ANSA2_MAT_32_BYTES ((ANSA2_L + 1) * (ANSA2_L + 1) * ANSA2_POLY_32_BYTES)
#define ANSA2_IDKEY_BYTES(l) ((l) * ANSA2_POLY_32_BYTES)
#define ANSA2_CIPHERTEXT_CONFIG_BYTES 1U
#define ANSA2_CIPHERTEXT_CONFIG_DEFAULT 0U
#define ANSA2_CIPHERTEXT_BODY_BYTES_UNCOMPRESSED(l) (((l) + 1) * ANSA2_POLY_32_BYTES)
#define ANSA2_CIPHERTEXT_BODY_BYTES_COMPRESSED(l) ((l) * ANSA2_POLY_DU_BYTES + ANSA2_POLY_DV_BYTES)
#define ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(l) \
  (ANSA2_CIPHERTEXT_CONFIG_BYTES + ANSA2_CIPHERTEXT_BODY_BYTES_UNCOMPRESSED(l))
#define ANSA2_CIPHERTEXT_BYTES_COMPRESSED(l) \
  (ANSA2_CIPHERTEXT_CONFIG_BYTES + ANSA2_CIPHERTEXT_BODY_BYTES_COMPRESSED(l))
#define ANSA2_MPK_HASH_BYTES	32U

#ifndef CTX_COMPRESS
#define CTX_COMPRESS 1
#endif
#ifdef CTX_COMPRESS
#define ANSA2_CIPHERTEXT_BYTES(l) ANSA2_CIPHERTEXT_BYTES_COMPRESSED(l)
#else
#define ANSA2_CIPHERTEXT_BYTES(l) ANSA2_CIPHERTEXT_BYTES_UNCOMPRESSED(l)
#endif
#define ANSA2_CIPHERTEXT_BYTES_DEFAULT ANSA2_CIPHERTEXT_BYTES(ANSA2_L)

#if ANSA2_N != (ANSA2_ECC_REP_FACTOR * ANSA2_ECC_PACKED_CODE_BITS)
#error "Current ANSA2 ECC embedding expects a packed BCH codeword carried by explicit D4."
#endif

void ansa2_encode_32B(ANSA2_POLY_32 *m, const unsigned char *mu);
void ansa2_decode_32B(unsigned char *mu, const ANSA2_POLY_32 *m);
void ansa2_encode_64B(ANSA2_POLY_32 *m, const unsigned char *mu);
void ansa2_decode_64B(unsigned char *mu, const ANSA2_POLY_32 *m);
void ansa2_encode_bch_d4(ANSA2_POLY_32 *m,
                         const uint8_t codeword[ANSA2_ECC_OUTER_CODE_BYTES]);
void ansa2_decode_bch_d4(uint8_t codeword[ANSA2_ECC_OUTER_CODE_BYTES],
                         const ANSA2_POLY_32 *m);
void ansa2_encode_msg_ecc(ANSA2_POLY_32 *m, const unsigned char *mu,
                          const unsigned int mu_len
#ifdef WHITENING_MASK
                          , const unsigned char *z
#endif
);
int ansa2_decode_msg_ecc(unsigned char *mu, const ANSA2_POLY_32 *m,
                         const unsigned int mu_len
#ifdef WHITENING_MASK
                         , const unsigned char *z
#endif
);
#ifdef WHITENING_MASK
void ansa2_encode_ecc(ANSA2_POLY_32 *m, const unsigned char *mu, const unsigned char *z);
int ansa2_decode_ecc(unsigned char *mu, const ANSA2_POLY_32 *m, const unsigned char *z);
#else
void ansa2_encode_ecc(ANSA2_POLY_32 *m, const unsigned char *mu);
int ansa2_decode_ecc(unsigned char *mu, const ANSA2_POLY_32 *m);
#endif


void ansa2_encode_poly(ANSA2_POLY_32 *a, const unsigned char *in);
void ansa2_encode_poly_nm(ANSA2_POLY_32 *a, const unsigned char *in);
void ansa2_encode_poly_plain_nm(ANSA2_POLY_32 *a, const unsigned char *in);
uint32_t ansa2_decode_poly(unsigned char *out, const ANSA2_POLY_32 *a);
uint32_t ansa2_decode_poly_plain(unsigned char *out, const ANSA2_POLY_32 *a);
void ansa2_encode_poly_du_nm(ANSA2_POLY_32 *a, const unsigned char *in);
void ansa2_encode_poly_dv_nm(ANSA2_POLY_32 *a, const unsigned char *in);
void ansa2_encode_poly_vec(ANSA2_POLY_32 *a, const unsigned char *in, const uint64_t count);
void ansa2_encode_poly_vec_nm(ANSA2_POLY_32 *a, const unsigned char *in, const uint64_t count);
void ansa2_encode_poly_vec_plain_nm(ANSA2_POLY_32 *a, const unsigned char *in, const uint64_t count);
uint32_t ansa2_decode_poly_vec(unsigned char *out, const ANSA2_POLY_32 *a, const uint64_t count);
uint32_t ansa2_decode_poly_vec_plain(unsigned char *out, const ANSA2_POLY_32 *a,
                                      const uint64_t count);
void ansa2_encode_mat64(ANSA2_MAT_32 *a, const unsigned char *in);
uint32_t ansa2_decode_mat64(unsigned char *out, const ANSA2_MAT_32 *a);
uint32_t ansa2_decode_poly_du(unsigned char *out, const ANSA2_POLY_32 *a);
uint32_t ansa2_decode_poly_dv(unsigned char *out, const ANSA2_POLY_32 *a);

#define ansa2_clean_poly(a)	memset(a, 0, sizeof(ANSA2_POLY_32))
#endif
