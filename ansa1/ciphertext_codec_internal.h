/* ****************************** *
 * Internal Ciphertext Codecs     *
 * ****************************** */

#ifndef ANSA1_CIPHERTEXT_CODEC_INTERNAL_H
#define ANSA1_CIPHERTEXT_CODEC_INTERNAL_H

#include "encode.h"
#include "ntt.h"

#include <string.h>

static inline uint32_t ansa1_ciphertext_compress_coeff(uint32_t x,
                                                       const uint32_t bits) {
  uint64_t scale = ((uint64_t)x << bits) + ((uint64_t)ANSA1_Q >> 1);
  uint64_t mask = (1ULL << bits) - 1ULL;
#if defined(__SIZEOF_INT128__)
  /* Exact reciprocal for floor((((x << bits) + q/2) / q)) on the ANSA1
   * ciphertext-compression domain for compression widths up to 23 bits. */
  const __uint128_t recip = (__uint128_t)0x200801c06015ULL;
  uint64_t q = (uint64_t)(((__uint128_t)scale * recip) >> 68);

  return (uint32_t)(q & mask);
#else
  return (uint32_t)((scale / (uint64_t)ANSA1_Q) & mask);
#endif
}

static inline uint32_t ansa1_ciphertext_decompress_coeff(uint32_t y,
                                                         const uint32_t bits) {
  return (uint32_t)(((uint64_t)y * (uint64_t)ANSA1_Q +
                     (1ULL << (bits - 1U))) >>
                    bits);
}

static inline uint32_t ansa1_ciphertext_mod_q_i32(int32_t x) {
  int64_t v = x;

  if (v < 0) {
    v += ANSA1_Q;
  } else if (v >= ANSA1_Q) {
    v -= ANSA1_Q;
  }
  return (uint32_t)v;
}

static inline uint64_t ansa1_load_le40(const unsigned char *in) {
  return (uint64_t)in[0] | ((uint64_t)in[1] << 8) |
         ((uint64_t)in[2] << 16) | ((uint64_t)in[3] << 24) |
         ((uint64_t)in[4] << 32);
}

static inline uint64_t ansa1_load_le64(const unsigned char *in) {
  return (uint64_t)in[0] | ((uint64_t)in[1] << 8) |
         ((uint64_t)in[2] << 16) | ((uint64_t)in[3] << 24) |
         ((uint64_t)in[4] << 32) | ((uint64_t)in[5] << 40) |
         ((uint64_t)in[6] << 48) | ((uint64_t)in[7] << 56);
}

static inline void ansa1_decode_poly_compressed_nm_generic(ANSA1_POLY_32 *a,
                                                           const unsigned char *in,
                                                           const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t mask = (1ULL << bits) - 1ULL;

  for (i = 0; i < ANSA1_N; i++) {
    while (acc_bits < bits) {
      acc |= ((uint64_t)in[in_pos++]) << acc_bits;
      acc_bits += 8U;
    }

    a->poly[i] =
        (int32_t)ansa1_ciphertext_decompress_coeff((uint32_t)(acc & mask), bits);
    acc >>= bits;
    acc_bits -= bits;
  }
}

static inline void ansa1_decode_poly_du20_nm_fast(ANSA1_POLY_32 *a,
                                                  const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;

  for (i = 0; i < ANSA1_N; i += 2U) {
    uint64_t word = ansa1_load_le40(in + in_pos);
    uint32_t y0 = (uint32_t)(word & ((1ULL << ANSA1_CT_DU) - 1ULL));
    uint32_t y1 = (uint32_t)((word >> ANSA1_CT_DU) &
                             ((1ULL << ANSA1_CT_DU) - 1ULL));

    a->poly[i + 0U] = (int32_t)ansa1_ciphertext_decompress_coeff(y0, ANSA1_CT_DU);
    a->poly[i + 1U] = (int32_t)ansa1_ciphertext_decompress_coeff(y1, ANSA1_CT_DU);
    in_pos += 5U;
  }
}

static inline void ansa1_decode_poly_du21_nm_fast(ANSA1_POLY_32 *a,
                                                  const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;
  const uint64_t mask = (1ULL << 21) - 1ULL;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint64_t w0 = ansa1_load_le64(in + in_pos);
    uint64_t w1 = ansa1_load_le64(in + in_pos + 8U);
    uint64_t w2 = ansa1_load_le40(in + in_pos + 16U);

    a->poly[i + 0U] =
        (int32_t)ansa1_ciphertext_decompress_coeff((uint32_t)(w0 & mask), 21);
    a->poly[i + 1U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)((w0 >> 21) & mask), 21);
    a->poly[i + 2U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)((w0 >> 42) & mask), 21);
    a->poly[i + 3U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)(((w0 >> 63) | (w1 << 1)) & mask), 21);
    a->poly[i + 4U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)((w1 >> 20) & mask), 21);
    a->poly[i + 5U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)((w1 >> 41) & mask), 21);
    a->poly[i + 6U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)(((w1 >> 62) | (w2 << 2)) & mask), 21);
    a->poly[i + 7U] = (int32_t)ansa1_ciphertext_decompress_coeff(
        (uint32_t)((w2 >> 19) & mask), 21);
    in_pos += 21U;
  }
}

static inline void ansa1_decode_poly_dv3_nm_fast(ANSA1_POLY_32 *a,
                                                 const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint32_t word = (uint32_t)in[in_pos + 0U] |
                    ((uint32_t)in[in_pos + 1U] << 8) |
                    ((uint32_t)in[in_pos + 2U] << 16);
    uint32_t j;

    for (j = 0; j < 8U; j++) {
      uint32_t y = (word >> (j * ANSA1_CT_DV)) & ((1U << ANSA1_CT_DV) - 1U);
      a->poly[i + j] =
          (int32_t)ansa1_ciphertext_decompress_coeff(y, ANSA1_CT_DV);
    }
    in_pos += 3U;
  }
}

static inline void ansa1_decode_poly_dv5_nm_fast(ANSA1_POLY_32 *a,
                                                 const unsigned char *in) {
  uint64_t i;
  uint64_t in_pos = 0;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint64_t word = ansa1_load_le40(in + in_pos);
    uint32_t j;

    for (j = 0; j < 8U; j++) {
      uint32_t y = (uint32_t)((word >> (j * 5U)) & 31U);
      a->poly[i + j] = (int32_t)ansa1_ciphertext_decompress_coeff(y, 5);
    }
    in_pos += 5U;
  }
}

static inline void ansa1_decode_poly_du_nm(ANSA1_POLY_32 *a,
                                           const unsigned char *in) {
#if ANSA1_CT_DU == 20
  ansa1_decode_poly_du20_nm_fast(a, in);
#elif ANSA1_CT_DU == 21
  ansa1_decode_poly_du21_nm_fast(a, in);
#else
  ansa1_decode_poly_compressed_nm_generic(a, in, ANSA1_CT_DU);
#endif
}

static inline void ansa1_decode_poly_dv_nm(ANSA1_POLY_32 *a,
                                           const unsigned char *in) {
#if ANSA1_CT_DV == 3
  ansa1_decode_poly_dv3_nm_fast(a, in);
#elif ANSA1_CT_DV == 5
  ansa1_decode_poly_dv5_nm_fast(a, in);
#else
  ansa1_decode_poly_compressed_nm_generic(a, in, ANSA1_CT_DV);
#endif
}

static inline int ansa1_compare_poly_plain_nm(const unsigned char *in,
                                              const ANSA1_POLY_32 *a) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i++) {
    uint64_t u = (uint64_t)ansa1_ciphertext_mod_q_i32(a->poly[i]);

    acc |= u << acc_bits;
    acc_bits += ANSA1_COEFF_BITS;

    while (acc_bits >= 8) {
      diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits != 0U) {
    diff |= (uint32_t)(in[in_pos++] ^ (unsigned char)(acc & 0xffU));
  }
  diff |= (uint32_t)(in_pos ^ ANSA1_POLY_32_BYTES);
  return diff == 0U;
}

static inline int ansa1_compare_poly_compressed_bits(const unsigned char *in,
                                                     const ANSA1_POLY_32 *a,
                                                     const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t expect_len = ANSA1_POLY_COMPRESSED_BYTES(bits);
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i++) {
    uint64_t y = ansa1_ciphertext_compress_coeff(
        ansa1_ciphertext_mod_q_i32(a->poly[i]), bits);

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

static inline uint32_t ansa1_diff_word_bytes(const unsigned char *in,
                                             uint64_t word,
                                             const uint32_t bytes) {
  uint32_t diff = 0;
  uint32_t i;

  for (i = 0; i < bytes; i++) {
    diff |= (uint32_t)(in[i] ^ (unsigned char)((word >> (8U * i)) & 0xffU));
  }
  return diff;
}

static inline int ansa1_compare_poly_du20_nm_fast(const unsigned char *in,
                                                  const ANSA1_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i += 2U) {
    uint64_t word =
        (uint64_t)ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 0U]), ANSA1_CT_DU) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 1U]), ANSA1_CT_DU)
         << ANSA1_CT_DU);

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
  diff |= (uint32_t)(in_pos ^ ANSA1_POLY_DU_BYTES);
  return diff == 0U;
}

static inline int ansa1_compare_poly_du21_nm_fast(const unsigned char *in,
                                                  const ANSA1_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint64_t y0 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 0U]), 21);
    uint64_t y1 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 1U]), 21);
    uint64_t y2 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 2U]), 21);
    uint64_t y3 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 3U]), 21);
    uint64_t y4 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 4U]), 21);
    uint64_t y5 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 5U]), 21);
    uint64_t y6 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 6U]), 21);
    uint64_t y7 =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 7U]), 21);
    uint64_t w0 = y0 | (y1 << 21) | (y2 << 42) | ((y3 & 1ULL) << 63);
    uint64_t w1 =
        (y3 >> 1) | (y4 << 20) | (y5 << 41) | ((y6 & 3ULL) << 62);
    uint64_t w2 = (y6 >> 2) | (y7 << 19);

    diff |= ansa1_diff_word_bytes(in + in_pos, w0, 8U);
    diff |= ansa1_diff_word_bytes(in + in_pos + 8U, w1, 8U);
    diff |= ansa1_diff_word_bytes(in + in_pos + 16U, w2, 5U);
    in_pos += 21U;
  }
  diff |= (uint32_t)(in_pos ^ ANSA1_POLY_DU_BYTES);
  return diff == 0U;
}

static inline int ansa1_compare_poly_dv3_nm_fast(const unsigned char *in,
                                                 const ANSA1_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint32_t word =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 0U]), ANSA1_CT_DV) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 1U]), ANSA1_CT_DV)
         << 3) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 2U]), ANSA1_CT_DV)
         << 6) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 3U]), ANSA1_CT_DV)
         << 9) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 4U]), ANSA1_CT_DV)
         << 12) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 5U]), ANSA1_CT_DV)
         << 15) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 6U]), ANSA1_CT_DV)
         << 18) |
        (ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 7U]), ANSA1_CT_DV)
         << 21);

    diff |= (uint32_t)(in[in_pos + 0U] ^ (unsigned char)(word & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 1U] ^ (unsigned char)((word >> 8) & 0xffU));
    diff |=
        (uint32_t)(in[in_pos + 2U] ^ (unsigned char)((word >> 16) & 0xffU));
    in_pos += 3U;
  }
  diff |= (uint32_t)(in_pos ^ ANSA1_POLY_DV_BYTES);
  return diff == 0U;
}

static inline int ansa1_compare_poly_dv5_nm_fast(const unsigned char *in,
                                                 const ANSA1_POLY_32 *a) {
  uint64_t i;
  uint64_t in_pos = 0;
  uint32_t diff = 0;

  for (i = 0; i < ANSA1_N; i += 8U) {
    uint64_t word =
        ansa1_ciphertext_compress_coeff(
            ansa1_ciphertext_mod_q_i32(a->poly[i + 0U]), 5) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 1U]), 5)
         << 5) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 2U]), 5)
         << 10) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 3U]), 5)
         << 15) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 4U]), 5)
         << 20) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 5U]), 5)
         << 25) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 6U]), 5)
         << 30) |
        ((uint64_t)ansa1_ciphertext_compress_coeff(
             ansa1_ciphertext_mod_q_i32(a->poly[i + 7U]), 5)
         << 35);

    diff |= ansa1_diff_word_bytes(in + in_pos, word, 5U);
    in_pos += 5U;
  }
  diff |= (uint32_t)(in_pos ^ ANSA1_POLY_DV_BYTES);
  return diff == 0U;
}

static inline int ansa1_compare_poly_du_nm(const unsigned char *in,
                                           const ANSA1_POLY_32 *a) {
#if ANSA1_CT_DU == 20
  return ansa1_compare_poly_du20_nm_fast(in, a);
#elif ANSA1_CT_DU == 21
  return ansa1_compare_poly_du21_nm_fast(in, a);
#else
  return ansa1_compare_poly_compressed_bits(in, a, ANSA1_CT_DU);
#endif
}

static inline int ansa1_compare_poly_dv_nm(const unsigned char *in,
                                           const ANSA1_POLY_32 *a) {
#if ANSA1_CT_DV == 3
  return ansa1_compare_poly_dv3_nm_fast(in, a);
#elif ANSA1_CT_DV == 5
  return ansa1_compare_poly_dv5_nm_fast(in, a);
#else
  return ansa1_compare_poly_compressed_bits(in, a, ANSA1_CT_DV);
#endif
}

static inline uint64_t ansa1_ciphertext_body_encode_kem(
    unsigned char *out, const ANSA1_POLY_32 c[ANSA1_L + 1],
    const int compressed) {
  if (!compressed) {
    return ansa1_decode_poly_vec_plain(out, c, ANSA1_L + 1);
  }

  ANSA1_POLY_32 c_time[ANSA1_L + 1];
  uint64_t offset = 0;
  uint64_t i;

  for (i = 0; i < ANSA1_L + 1; i++) {
    memcpy(c_time + i, c + i, sizeof(ANSA1_POLY_32));
    ansa1_intt(c_time + i);
  }
  offset += ansa1_decode_poly_du(out + offset, c_time + 0);
  offset += ansa1_decode_poly_dv(out + offset, c_time + 1);
  return offset;
}

static inline void ansa1_ciphertext_body_decode_kem(
    ANSA1_POLY_32 c[ANSA1_L + 1], const unsigned char *ct_body,
    const int compressed) {
  uint64_t i;

  if (compressed) {
    ansa1_decode_poly_du_nm(c + 0, ct_body);
    ansa1_decode_poly_dv_nm(c + 1, ct_body + ANSA1_POLY_DU_BYTES);
    for (i = 0; i < ANSA1_L + 1; i++) {
      ansa1_ntt_nonneg(c + i);
    }
    return;
  }
  ansa1_encode_poly_vec_plain_nm(c, ct_body, ANSA1_L + 1);
}

static inline uint64_t ansa1_ciphertext_body_encode_ansa(
    unsigned char *out, const ANSA1_POLY_32 c[ANSA1_L + 1],
    const int compressed) {
  uint64_t offset = 0;

  if (compressed) {
    offset += ansa1_decode_poly_du(out + offset, c + 0);
    offset += ansa1_decode_poly_dv(out + offset, c + 1);
  } else {
    offset += ansa1_decode_poly_vec_plain(out, c, ANSA1_L + 1);
  }
  return offset;
}

static inline void ansa1_ciphertext_body_decode_ansa(
    ANSA1_POLY_32 c[ANSA1_L + 1], const unsigned char *ct_body,
    const int compressed) {
  if (compressed) {
    ansa1_decode_poly_du_nm(c + 0, ct_body);
    ansa1_decode_poly_dv_nm(c + 1, ct_body + ANSA1_POLY_DU_BYTES);
  } else {
    ansa1_encode_poly_vec_plain_nm(c, ct_body, ANSA1_L + 1);
  }
  ansa1_ntt_nonneg(&c[0]);
}

static inline void ansa1_ciphertext_body_decode_ansa_raw(
    ANSA1_POLY_32 c[ANSA1_L + 1], const unsigned char *ct_body) {
  ansa1_encode_poly_plain_nm(c + 0, ct_body);
  ansa1_ntt_nonneg(c + 0);
  ansa1_encode_poly_plain_nm(c + 1, ct_body + ANSA1_POLY_32_BYTES);
}

static inline int ansa1_ciphertext_body_matches_ansa(
    const unsigned char *ct_body, const ANSA1_POLY_32 c[ANSA1_L + 1],
    const int compressed) {
  int match0;
  int match1;

  if (compressed) {
    match0 = ansa1_compare_poly_du_nm(ct_body, c + 0);
    match1 = ansa1_compare_poly_dv_nm(ct_body + ANSA1_POLY_DU_BYTES, c + 1);
    return match0 & match1;
  }

  match0 = ansa1_compare_poly_plain_nm(ct_body, c + 0);
  match1 = ansa1_compare_poly_plain_nm(ct_body + ANSA1_POLY_32_BYTES, c + 1);
  return match0 & match1;
}

#endif
