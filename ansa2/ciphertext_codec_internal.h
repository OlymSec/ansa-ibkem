/* ****************************** *
 * Internal Ciphertext Codecs     *
 * ****************************** */

#ifndef ANSA2_CIPHERTEXT_CODEC_INTERNAL_H
#define ANSA2_CIPHERTEXT_CODEC_INTERNAL_H

#include "encode.h"
#include "ntt.h"

#include <string.h>

static inline uint32_t ansa2_ciphertext_compress_coeff(uint32_t x,
                                                       const uint32_t bits) {
  uint64_t scale = ((uint64_t)x << bits) + ((uint64_t)ANSA2_Q >> 1);
  uint64_t mask = (1ULL << bits) - 1ULL;
#if defined(__SIZEOF_INT128__)
  /* Exact reciprocal for floor((((x << bits) + q/2) / q)) on the ANSA2
   * ciphertext-compression domain for compression widths up to 23 bits. */
  const __uint128_t recip = (__uint128_t)0x200801c06015ULL;
  uint64_t q = (uint64_t)(((__uint128_t)scale * recip) >> 68);

  return (uint32_t)(q & mask);
#else
  return (uint32_t)((scale / (uint64_t)ANSA2_Q) & mask);
#endif
}

static inline uint32_t ansa2_ciphertext_decompress_coeff(uint32_t y,
                                                         const uint32_t bits) {
  return (uint32_t)(((uint64_t)y * (uint64_t)ANSA2_Q +
                     (1ULL << (bits - 1U))) >>
                    bits);
}

static inline uint32_t ansa2_ciphertext_normalize_coeff(const int32_t x) {
  if ((uint32_t)x < (uint32_t)ANSA2_Q) {
    return (uint32_t)x;
  }

  int64_t r = (int64_t)x % (int64_t)ANSA2_Q;
  if (r < 0) {
    r += (int64_t)ANSA2_Q;
  }
  return (uint32_t)r;
}

static inline void ansa2_decode_poly_compressed_nm_generic(ANSA2_POLY_32 *a,
                                                           const unsigned char *in,
                                                           const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t mask = (1ULL << bits) - 1ULL;

  for (i = 0; i < ANSA2_N; i++) {
    while (acc_bits < bits) {
      acc |= ((uint64_t)in[in_pos++]) << acc_bits;
      acc_bits += 8U;
    }

    a->poly[i] =
        (int32_t)ansa2_ciphertext_decompress_coeff((uint32_t)(acc & mask), bits);
    acc >>= bits;
    acc_bits -= bits;
  }
}

static inline void ansa2_decode_poly_du_nm_fast(ANSA2_POLY_32 *a,
                                                const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;

  for (i = 0; i < ANSA2_N; i += 2U) {
    uint64_t word = (uint64_t)in[in_pos + 0U] |
                    ((uint64_t)in[in_pos + 1U] << 8) |
                    ((uint64_t)in[in_pos + 2U] << 16) |
                    ((uint64_t)in[in_pos + 3U] << 24) |
                    ((uint64_t)in[in_pos + 4U] << 32);
    uint32_t y0 = (uint32_t)(word & ((1ULL << ANSA2_CT_DU) - 1ULL));
    uint32_t y1 = (uint32_t)((word >> ANSA2_CT_DU) &
                             ((1ULL << ANSA2_CT_DU) - 1ULL));

    a->poly[i + 0U] = (int32_t)ansa2_ciphertext_decompress_coeff(y0, ANSA2_CT_DU);
    a->poly[i + 1U] = (int32_t)ansa2_ciphertext_decompress_coeff(y1, ANSA2_CT_DU);
    in_pos += 5U;
  }
}

static inline void ansa2_decode_poly_dv_nm_fast(ANSA2_POLY_32 *a,
                                                const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;

  for (i = 0; i < ANSA2_N; i += 8U) {
    uint32_t word = (uint32_t)in[in_pos + 0U] |
                    ((uint32_t)in[in_pos + 1U] << 8) |
                    ((uint32_t)in[in_pos + 2U] << 16);
    uint32_t j;

    for (j = 0; j < 8U; j++) {
      uint32_t y = (word >> (j * ANSA2_CT_DV)) & ((1U << ANSA2_CT_DV) - 1U);
      a->poly[i + j] =
          (int32_t)ansa2_ciphertext_decompress_coeff(y, ANSA2_CT_DV);
    }
    in_pos += 3U;
  }
}

static inline void ansa2_decode_poly_du_nm(ANSA2_POLY_32 *a,
                                           const unsigned char *in) {
#if ANSA2_CT_DU == 20
  ansa2_decode_poly_du_nm_fast(a, in);
#else
  ansa2_decode_poly_compressed_nm_generic(a, in, ANSA2_CT_DU);
#endif
}

static inline void ansa2_decode_poly_dv_nm(ANSA2_POLY_32 *a,
                                           const unsigned char *in) {
#if ANSA2_CT_DV == 3
  ansa2_decode_poly_dv_nm_fast(a, in);
#else
  ansa2_decode_poly_compressed_nm_generic(a, in, ANSA2_CT_DV);
#endif
}

static inline int ansa2_compare_poly_plain_nm(const unsigned char *in,
                                              const ANSA2_POLY_32 *a) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA2_N; i++) {
    uint64_t u = (uint64_t)ansa2_ciphertext_normalize_coeff(a->poly[i]);

    acc |= u << acc_bits;
    acc_bits += ANSA2_COEFF_BITS;

    while (acc_bits >= 8) {
      diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits != 0U) {
    diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
  }
  diff |= (uint32_t)(in_pos ^ ANSA2_POLY_32_BYTES);
  return diff == 0U;
}

static inline int ansa2_compare_poly_compressed_bits(const unsigned char *in,
                                                     const ANSA2_POLY_32 *a,
                                                     const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t expect_len = ANSA2_POLY_COMPRESSED_BYTES(bits);
  uint32_t diff = 0;

  for (i = 0; i < ANSA2_N; i++) {
    uint64_t y = ansa2_ciphertext_compress_coeff(
        ansa2_ciphertext_normalize_coeff(a->poly[i]), bits);

    acc |= y << acc_bits;
    acc_bits += bits;

    while (acc_bits >= 8) {
      diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits != 0U) {
    diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
  }
  diff |= (uint32_t)(in_pos ^ expect_len);
  return diff == 0U;
}

static inline int ansa2_compare_poly_du_nm_fast(const unsigned char *in,
                                                const ANSA2_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA2_N; i += 2U) {
    uint64_t word =
        (uint64_t)ansa2_ciphertext_compress_coeff(
            ansa2_ciphertext_normalize_coeff(a->poly[i + 0U]), ANSA2_CT_DU) |
        ((uint64_t)ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 1U]), ANSA2_CT_DU)
         << ANSA2_CT_DU);

    diff |= (uint32_t)(in[in_pos + 0U] ^ (unsigned char)(word & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 1U] ^ (unsigned char)((word >> 8) & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 2U] ^ (unsigned char)((word >> 16) & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 3U] ^ (unsigned char)((word >> 24) & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 4U] ^ (unsigned char)((word >> 32) & 0xffU));
    in_pos += 5U;
  }
  diff |= (uint32_t)(in_pos ^ ANSA2_POLY_DU_BYTES);
  return diff == 0U;
}

static inline int ansa2_compare_poly_dv_nm_fast(const unsigned char *in,
                                                const ANSA2_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA2_N; i += 8U) {
    uint32_t word =
        ansa2_ciphertext_compress_coeff(
            ansa2_ciphertext_normalize_coeff(a->poly[i + 0U]), ANSA2_CT_DV) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 1U]), ANSA2_CT_DV)
         << 3) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 2U]), ANSA2_CT_DV)
         << 6) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 3U]), ANSA2_CT_DV)
         << 9) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 4U]), ANSA2_CT_DV)
         << 12) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 5U]), ANSA2_CT_DV)
         << 15) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 6U]), ANSA2_CT_DV)
         << 18) |
        (ansa2_ciphertext_compress_coeff(
             ansa2_ciphertext_normalize_coeff(a->poly[i + 7U]), ANSA2_CT_DV)
         << 21);

    diff |= (uint32_t)(in[in_pos + 0U] ^ (unsigned char)(word & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 1U] ^ (unsigned char)((word >> 8) & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 2U] ^ (unsigned char)((word >> 16) & 0xffU));
    in_pos += 3U;
  }
  diff |= (uint32_t)(in_pos ^ ANSA2_POLY_DV_BYTES);
  return diff == 0U;
}

static inline int ansa2_compare_poly_du_nm(const unsigned char *in,
                                           const ANSA2_POLY_32 *a) {
#if ANSA2_CT_DU == 20
  return ansa2_compare_poly_du_nm_fast(in, a);
#else
  return ansa2_compare_poly_compressed_bits(in, a, ANSA2_CT_DU);
#endif
}

static inline int ansa2_compare_poly_dv_nm(const unsigned char *in,
                                           const ANSA2_POLY_32 *a) {
#if ANSA2_CT_DV == 3
  return ansa2_compare_poly_dv_nm_fast(in, a);
#else
  return ansa2_compare_poly_compressed_bits(in, a, ANSA2_CT_DV);
#endif
}

static inline uint64_t ansa2_ciphertext_body_encode_kem(
    unsigned char *out, const ANSA2_POLY_32 c[ANSA2_L + 1],
    const int compressed) {
  if (!compressed) {
    return ansa2_decode_poly_vec_plain(out, c, ANSA2_L + 1);
  }

  ANSA2_POLY_32 c_time[ANSA2_L + 1];
  uint64_t offset = 0;
  uint64_t i;

  for (i = 0; i < ANSA2_L + 1; i++) {
    memcpy(c_time + i, c + i, sizeof(ANSA2_POLY_32));
    ansa2_intt(c_time + i);
  }
  offset += ansa2_decode_poly_du(out + offset, c_time + 0);
  offset += ansa2_decode_poly_dv(out + offset, c_time + 1);
  return offset;
}

static inline void ansa2_ciphertext_body_decode_kem(
    ANSA2_POLY_32 c[ANSA2_L + 1], const unsigned char *ct_body,
    const int compressed) {
  uint64_t i;

  if (compressed) {
    ansa2_decode_poly_du_nm(c + 0, ct_body);
    ansa2_decode_poly_dv_nm(c + 1, ct_body + ANSA2_POLY_DU_BYTES);
    for (i = 0; i < ANSA2_L + 1; i++) {
      ansa2_ntt_nonneg(c + i);
    }
    return;
  }
  ansa2_encode_poly_vec_plain_nm(c, ct_body, ANSA2_L + 1);
}

static inline uint64_t ansa2_ciphertext_body_encode_ansa(
    unsigned char *out, const ANSA2_POLY_32 c[ANSA2_L + 1],
    const int compressed) {
  uint64_t offset = 0;

  if (compressed) {
    offset += ansa2_decode_poly_du(out + offset, c + 0);
    offset += ansa2_decode_poly_dv(out + offset, c + 1);
  } else {
    offset += ansa2_decode_poly_vec_plain(out, c, ANSA2_L + 1);
  }
  return offset;
}

static inline void ansa2_ciphertext_body_decode_ansa(
    ANSA2_POLY_32 c[ANSA2_L + 1], const unsigned char *ct_body,
    const int compressed) {
  if (compressed) {
    ansa2_decode_poly_du_nm(c + 0, ct_body);
    ansa2_decode_poly_dv_nm(c + 1, ct_body + ANSA2_POLY_DU_BYTES);
  } else {
    ansa2_encode_poly_vec_plain_nm(c, ct_body, ANSA2_L + 1);
  }
  ansa2_ntt_nonneg(&c[0]);
}

static inline void ansa2_ciphertext_body_decode_ansa_raw(
    ANSA2_POLY_32 c[ANSA2_L + 1], const unsigned char *ct_body) {
  ansa2_encode_poly_plain_nm(c + 0, ct_body);
  ansa2_ntt_nonneg(c + 0);
  ansa2_encode_poly_plain_nm(c + 1, ct_body + ANSA2_POLY_32_BYTES);
}

static inline int ansa2_ciphertext_body_matches_ansa(
    const unsigned char *ct_body, const ANSA2_POLY_32 c[ANSA2_L + 1],
    const int compressed) {
  int match0;
  int match1;

  if (compressed) {
    match0 = ansa2_compare_poly_du_nm(ct_body, c + 0);
    match1 = ansa2_compare_poly_dv_nm(ct_body + ANSA2_POLY_DU_BYTES, c + 1);
    return match0 & match1;
  }

  match0 = ansa2_compare_poly_plain_nm(ct_body, c + 0);
  match1 = ansa2_compare_poly_plain_nm(ct_body + ANSA2_POLY_32_BYTES, c + 1);
  return match0 & match1;
}

#endif
