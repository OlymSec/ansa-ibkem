/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Encode/Decode                  *
 * ****************************** */

#ifndef ANSA1_ENCODE_H
#define ANSA1_ENCODE_H

#include "mat.h"
#include "poly.h"
#include <stdint.h>

#define ANSA1_ECC_OUTER_CODE_BYTES 64U
#define ANSA1_ECC_REP_FACTOR 2U
#define ANSA1_ECC_PACKED_CODE_BITS (ANSA1_ECC_OUTER_CODE_BYTES * 8U)

#define ANSA1_COEFF_BITS 23
/* For odd ANSA1_Q, centered range [-((ANSA1_Q-1)/2), (ANSA1_Q-1)/2] maps to [0, ANSA1_Q-1]. */
#define ANSA1_COEFF_BIAS ((ANSA1_Q - 1) / 2)

#ifndef ANSA1_CT_DU
#define ANSA1_CT_DU 21
#endif

#ifndef ANSA1_CT_DV
#define ANSA1_CT_DV 4
#endif

#if (ANSA1_COEFF_BITS <= 0) || (ANSA1_COEFF_BITS > 62)
#error "ANSA1_COEFF_BITS must be in the range 1..62"
#endif
#if (ANSA1_Q % 2) == 0
#error "ANSA1_Q must be odd for centered coefficient encoding"
#endif
#if ((1ULL << ANSA1_COEFF_BITS) <= (ANSA1_Q - 1))
#error "ANSA1_COEFF_BITS too small to encode coefficients modulo ANSA1_Q"
#endif

#define ANSA1_POLY_32_BYTES ((ANSA1_N * ANSA1_COEFF_BITS + 7) / 8)
#define ANSA1_POLY_32_BYTES_FULL (ANSA1_N * sizeof(int32_t))
#define ANSA1_POLY_COMPRESSED_BYTES(bits) ((ANSA1_N * (bits) + 7) / 8)
#define ANSA1_POLY_DU_BYTES ANSA1_POLY_COMPRESSED_BYTES(ANSA1_CT_DU)
#define ANSA1_POLY_DV_BYTES ANSA1_POLY_COMPRESSED_BYTES(ANSA1_CT_DV)
#define ANSA1_MAT_32_BYTES ((ANSA1_L + 1) * (ANSA1_L + 1) * ANSA1_POLY_32_BYTES)
#define ANSA1_IDKEY_BYTES(l) ((l) * ANSA1_POLY_32_BYTES)
#define ANSA1_CIPHERTEXT_CONFIG_BYTES 1U
#define ANSA1_CIPHERTEXT_CONFIG_DEFAULT 0U
#define ANSA1_CIPHERTEXT_BODY_BYTES_UNCOMPRESSED(l) (((l) + 1) * ANSA1_POLY_32_BYTES)
#define ANSA1_CIPHERTEXT_BODY_BYTES_COMPRESSED(l) ((l) * ANSA1_POLY_DU_BYTES + ANSA1_POLY_DV_BYTES)
#define ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(l) \
  (ANSA1_CIPHERTEXT_CONFIG_BYTES + ANSA1_CIPHERTEXT_BODY_BYTES_UNCOMPRESSED(l))
#define ANSA1_CIPHERTEXT_BYTES_COMPRESSED(l) \
  (ANSA1_CIPHERTEXT_CONFIG_BYTES + ANSA1_CIPHERTEXT_BODY_BYTES_COMPRESSED(l))
#define ANSA1_MPK_HASH_BYTES	32U

#ifndef CTX_COMPRESS
#define CTX_COMPRESS 1
#endif
#ifdef CTX_COMPRESS
#define ANSA1_CIPHERTEXT_BYTES(l) ANSA1_CIPHERTEXT_BYTES_COMPRESSED(l)
#else
#define ANSA1_CIPHERTEXT_BYTES(l) ANSA1_CIPHERTEXT_BYTES_UNCOMPRESSED(l)
#endif
#define ANSA1_CIPHERTEXT_BYTES_DEFAULT ANSA1_CIPHERTEXT_BYTES(ANSA1_L)

#if ANSA1_N != (ANSA1_ECC_REP_FACTOR * ANSA1_ECC_PACKED_CODE_BITS)
#error "Current ANSA1 ECC embedding expects a packed BCH codeword carried by explicit D2."
#endif

void ansa1_encode_32B(ANSA1_POLY_32 *m, const unsigned char *mu);
void ansa1_decode_32B(unsigned char *mu, const ANSA1_POLY_32 *m);
void ansa1_encode_64B(ANSA1_POLY_32 *m, const unsigned char *mu);
void ansa1_decode_64B(unsigned char *mu, const ANSA1_POLY_32 *m);
void ansa1_encode_bch_d2(ANSA1_POLY_32 *m,
                         const uint8_t codeword[ANSA1_ECC_OUTER_CODE_BYTES]);
void ansa1_decode_bch_d2(uint8_t codeword[ANSA1_ECC_OUTER_CODE_BYTES],
                         const ANSA1_POLY_32 *m);
void ansa1_encode_msg_ecc(ANSA1_POLY_32 *m, const unsigned char *mu,
                          const unsigned int mu_len
#ifdef WHITENING_MASK
                          , const unsigned char *z
#endif
);
int ansa1_decode_msg_ecc(unsigned char *mu, const ANSA1_POLY_32 *m,
                         const unsigned int mu_len
#ifdef WHITENING_MASK
                         , const unsigned char *z
#endif
);
#ifdef WHITENING_MASK
void ansa1_encode_ecc(ANSA1_POLY_32 *m, const unsigned char *mu, const unsigned char *z);
int ansa1_decode_ecc(unsigned char *mu, const ANSA1_POLY_32 *m, const unsigned char *z);
#else
void ansa1_encode_ecc(ANSA1_POLY_32 *m, const unsigned char *mu);
int ansa1_decode_ecc(unsigned char *mu, const ANSA1_POLY_32 *m);
#endif


void ansa1_encode_poly(ANSA1_POLY_32 *a, const unsigned char *in);
void ansa1_encode_poly_nm(ANSA1_POLY_32 *a, const unsigned char *in);
void ansa1_encode_poly_plain_nm(ANSA1_POLY_32 *a, const unsigned char *in);
uint32_t ansa1_decode_poly(unsigned char *out, const ANSA1_POLY_32 *a);
uint32_t ansa1_decode_poly_plain(unsigned char *out, const ANSA1_POLY_32 *a);
void ansa1_encode_poly_du_nm(ANSA1_POLY_32 *a, const unsigned char *in);
void ansa1_encode_poly_dv_nm(ANSA1_POLY_32 *a, const unsigned char *in);
void ansa1_encode_poly_vec(ANSA1_POLY_32 *a, const unsigned char *in, const uint64_t count);
void ansa1_encode_poly_vec_nm(ANSA1_POLY_32 *a, const unsigned char *in, const uint64_t count);
void ansa1_encode_poly_vec_plain_nm(ANSA1_POLY_32 *a, const unsigned char *in, const uint64_t count);
uint32_t ansa1_decode_poly_vec(unsigned char *out, const ANSA1_POLY_32 *a, const uint64_t count);
uint32_t ansa1_decode_poly_vec_plain(unsigned char *out, const ANSA1_POLY_32 *a,
                                      const uint64_t count);
void ansa1_encode_mat64(ANSA1_MAT_32 *a, const unsigned char *in);
uint32_t ansa1_decode_mat64(unsigned char *out, const ANSA1_MAT_32 *a);
uint32_t ansa1_decode_poly_du(unsigned char *out, const ANSA1_POLY_32 *a);
uint32_t ansa1_decode_poly_dv(unsigned char *out, const ANSA1_POLY_32 *a);

#define ansa1_clean_poly(a)	memset(a, 0, sizeof(ANSA1_POLY_32))
#endif
