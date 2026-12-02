/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Encode/Decode                  *
 * ****************************** */

#include "encode.h"
#include "ansa_hash.h"
#include "ansa_bch.h"
#include "param.h"
#include "poly.h"
#include <stdint.h>
#include <string.h>

#if defined(__aarch64__)
#include <arm_neon.h>
#endif

#define ANSA2_ECC_MASK_LABEL "E8-mask"
#define ANSA2_ECC_MASK_LABEL_LEN 7U

static inline uint64_t ansa2_ct_lt_u64(uint64_t x, uint64_t y) {
  return (x - y) >> 63;
}

static inline uint64_t ansa2_ct_mask_u64(uint64_t bit) {
  return 0ULL - (bit & 1ULL);
}

static inline uint64_t ansa2_ct_select_u64(uint64_t a, uint64_t b, uint64_t bit) {
  uint64_t mask = ansa2_ct_mask_u64(bit);
  return a ^ (mask & (a ^ b));
}

#ifdef WHITENING_MASK
static void ansa2_ecc_mask(uint8_t out[ANSA2_ECC_OUTER_CODE_BYTES],
                            const uint8_t in[ANSA2_ECC_OUTER_CODE_BYTES],
                            const unsigned char *z) {
  unsigned char shake_in[32 + ANSA2_ECC_MASK_LABEL_LEN];
  unsigned char mask[ANSA2_ECC_OUTER_CODE_BYTES];
  uint32_t i;

  memcpy(shake_in, z, 32);
  memcpy(shake_in + 32, ANSA2_ECC_MASK_LABEL, ANSA2_ECC_MASK_LABEL_LEN);
  SHAKE256(mask, ANSA2_ECC_OUTER_CODE_BYTES, shake_in, sizeof(shake_in));

  for (i = 0; i < ANSA2_ECC_OUTER_CODE_BYTES; i++) {
    out[i] = in[i] ^ mask[i];
  }

  ansa_clean(shake_in, sizeof(shake_in));
  ansa_clean(mask, sizeof(mask));
}
#endif

static void ansa2_clear_bch_pad_bit(
    uint8_t codeword[ANSA2_ECC_OUTER_CODE_BYTES]) {
  codeword[ANSA2_ECC_OUTER_CODE_BYTES - 1U] &= 0xfeU;
}

static void ansa2_encode_fixed_bytes(ANSA2_POLY_32 *m, const unsigned char *mu,
                                      const uint64_t byte_count) {
  const uint64_t block_size = ANSA2_N / (byte_count << 3);
  const uint32_t one_level = (uint32_t)((ANSA2_Q - 1) >> 1);
  uint64_t i, j, p;

  for (i = 0; i < byte_count; i++) {
    for (j = 0; j < 8; j++) {
      uint8_t bit = (uint8_t)((mu[i] >> j) & 0x1U);
      uint32_t val = ((uint32_t)(-(int32_t)bit)) & one_level;

      for (p = 0; p < block_size; p++) {
        m->poly[block_size * (i * 8 + j) + p] = (int32_t)val;
      }
    }
  }
}

static void ansa2_decode_fixed_bytes(unsigned char *mu, const ANSA2_POLY_32 *m,
                                      const uint64_t byte_count) {
  const uint64_t block_size = ANSA2_N / (byte_count << 3);
  const uint64_t threshold = (block_size * ANSA2_Q) >> 2;
  const uint64_t half_q = (uint64_t)((ANSA2_Q - 1) >> 1);
  uint64_t i, j, p;
  uint64_t tmp, sum;

  for (i = 0; i < byte_count; i++) {
    mu[i] = 0;

    for (j = 0; j < 8; j++) {
      sum = 0;
      for (p = 0; p < block_size; p++) {
        tmp = m->poly[block_size * (i * 8 + j) + p];
        sum += ansa2_ct_select_u64(tmp, (uint64_t)ANSA2_Q - tmp,
                                   ansa2_ct_lt_u64(half_q, tmp));
      }

      mu[i] |= (unsigned char)(((uint64_t)1U << j) &
                               ansa2_ct_mask_u64(
                                   ansa2_ct_lt_u64(threshold - 1U, sum)));
    }
  }
}

/* Encode 256 message bits into a polynomial with ANSA2_N coefficients.
 * This matches the Encode/Decode described in the Latte spec [13] and used
 * in Alg. 4/5 of ePrint 2021/222 to embed the seed. */
void ansa2_encode_32B(ANSA2_POLY_32 *m, const unsigned char *mu) {
  ansa2_encode_fixed_bytes(m, mu, 32);
}

/* Decode by energy thresholding per block (ansa2_inverse of Encode). */
void ansa2_decode_32B(unsigned char *mu, const ANSA2_POLY_32 *m) {
  ansa2_decode_fixed_bytes(mu, m, 32);
}

void ansa2_encode_64B(ANSA2_POLY_32 *m, const unsigned char *mu) {
  ansa2_encode_fixed_bytes(m, mu, 64);
}

void ansa2_decode_64B(unsigned char *mu, const ANSA2_POLY_32 *m) {
  ansa2_decode_fixed_bytes(mu, m, 64);
}

/*
 * The deployed ECC path is:
 *
 *   message -> BCH(511,384,29) packed into 64 bytes -> explicit D4 over the
 *   packed codeword bits -> polynomial coefficients.
 *
 * The packed BCH object occupies 512 serialized bits: 511 live BCH bits plus
 * one pad bit. Mapping the packed representation coefficientwise keeps the wire
 * format unchanged while making the implicit D4 layer explicit in the code.
 */
void ansa2_encode_bch_d4(ANSA2_POLY_32 *m,
                         const uint8_t codeword[ANSA2_ECC_OUTER_CODE_BYTES]) {
  ansa2_encode_fixed_bytes(m, codeword, ANSA2_ECC_OUTER_CODE_BYTES);
}

void ansa2_decode_bch_d4(uint8_t codeword[ANSA2_ECC_OUTER_CODE_BYTES],
                         const ANSA2_POLY_32 *m) {
  ansa2_decode_fixed_bytes(codeword, m, ANSA2_ECC_OUTER_CODE_BYTES);
}

#ifdef WHITENING_MASK
void ansa2_encode_msg_ecc(ANSA2_POLY_32 *m, const unsigned char *mu, const unsigned int mu_len, const unsigned char *z)
#else
void ansa2_encode_msg_ecc(ANSA2_POLY_32 *m, const unsigned char *mu, const unsigned int mu_len)
#endif
{
#ifdef WHITENING_MASK
  uint8_t code[ANSA2_ECC_OUTER_CODE_BYTES];
#endif
  uint8_t code_masked[ANSA2_ECC_OUTER_CODE_BYTES];

#ifdef WHITENING_MASK
  if (ansa2_bch38429_encode(code, mu,  mu_len) != 0) {
    memset(code, 0, sizeof(code));
  }
  ansa2_ecc_mask(code_masked, code, z);
#else
  if (ansa2_bch38429_encode(code_masked, mu, mu_len) != 0) {
    memset(code_masked, 0, sizeof(code_masked));
  }
#endif

  ansa2_encode_bch_d4(m, code_masked);
#ifdef WHITENING_MASK
  ansa_clean(code, sizeof(code));
#endif
  ansa_clean(code_masked, sizeof(code_masked));
}

#ifdef WHITENING_MASK
int ansa2_decode_msg_ecc(unsigned char *mu, const ANSA2_POLY_32 *m, const unsigned int m_len, const unsigned char *z)
#else
int ansa2_decode_msg_ecc(unsigned char *mu, const ANSA2_POLY_32 *m, const unsigned int m_len)
#endif
{
  uint8_t code_masked[ANSA2_ECC_OUTER_CODE_BYTES];
#ifdef WHITENING_MASK  
  uint8_t code[ANSA2_ECC_OUTER_CODE_BYTES];
#endif
  uint8_t ok_mask;
  uint32_t i;
  int dec_ret;
  int ret = 1;

  ansa2_decode_bch_d4(code_masked, m);
#ifdef WHITENING_MASK
  ansa2_ecc_mask(code, code_masked, z);
  ansa2_clear_bch_pad_bit(code);
  dec_ret = ansa2_bch38429_decode(mu, m_len, code);
#else
  ansa2_clear_bch_pad_bit(code_masked);
  dec_ret = ansa2_bch38429_decode(mu, m_len, code_masked);
#endif
  ret = (int)((((uint32_t)dec_ret) >> 31) ^ 1U);
  ok_mask = (uint8_t)(0U - (uint32_t)ret);
  for (i = 0; i < m_len; i++) {
    mu[i] &= ok_mask;
  }
#ifdef WHITENING_MASK
  ansa_clean(code, sizeof(code));
#endif
  ansa_clean(code_masked, sizeof(code_masked));
  return ret;
}

#ifdef WHITENING_MASK
void ansa2_encode_ecc(ANSA2_POLY_32 *m, const unsigned char *mu,
                      const unsigned char *z) {
  ansa2_encode_msg_ecc(m, mu, ANSA2_MSG_BYTES, z);
}

int ansa2_decode_ecc(unsigned char *mu, const ANSA2_POLY_32 *m,
                     const unsigned char *z) {
  return ansa2_decode_msg_ecc(mu, m, ANSA2_MSG_BYTES, z);
}
#else
void ansa2_encode_ecc(ANSA2_POLY_32 *m, const unsigned char *mu) {
  ansa2_encode_msg_ecc(m, mu, ANSA2_MSG_BYTES);
}

int ansa2_decode_ecc(unsigned char *mu, const ANSA2_POLY_32 *m) {
  return ansa2_decode_msg_ecc(mu, m, ANSA2_MSG_BYTES);
}
#endif

static inline uint32_t ansa2_mod_q(int64_t x) {
  int64_t r = x % ANSA2_Q;

  if (r < 0) {
    r += ANSA2_Q;
  }
  return (uint32_t)r;
}

static inline uint32_t ansa2_compress_coeff(uint32_t x, const uint32_t bits) {
  uint64_t scale = ((uint64_t)x << bits) + ((uint64_t)ANSA2_Q >> 1);
  uint64_t mask = (1ULL << bits) - 1ULL;

  return (uint32_t)((scale / (uint64_t)ANSA2_Q) & mask);
}

static inline uint32_t ansa2_decompress_coeff(uint32_t y, const uint32_t bits) {
  return (uint32_t)(((uint64_t)y * (uint64_t)ANSA2_Q + (1ULL << (bits - 1))) >> bits);
}

static void ansa2_encode_poly_compressed_nm_bits(ANSA2_POLY_32 *a, const unsigned char *in,
                                                  const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t mask = (1ULL << bits) - 1ULL;

  for (i = 0; i < ANSA2_N; i++) {
    while (acc_bits < bits) {
      acc |= ((uint64_t)in[in_pos++]) << acc_bits;
      acc_bits += 8;
    }

    a->poly[i] = (int32_t)ansa2_decompress_coeff((uint32_t)(acc & mask), bits);
    acc >>= bits;
    acc_bits -= bits;
  }
}

static uint32_t ansa2_decode_poly_compressed_bits(unsigned char *out, const ANSA2_POLY_32 *a,
                                                   const uint32_t bits) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t out_pos = 0;
  uint32_t out_len = ANSA2_POLY_COMPRESSED_BYTES(bits);

  memset(out, 0, out_len);

  for (i = 0; i < ANSA2_N; i++) {
    uint64_t y = ansa2_compress_coeff(ansa2_mod_q(a->poly[i]), bits);

    acc |= y << acc_bits;
    acc_bits += bits;

    while (acc_bits >= 8) {
      out[out_pos++] = (unsigned char)(acc & 0xff);
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits) {
    out[out_pos++] = (unsigned char)(acc & 0xff);
  }

  return (uint32_t)out_pos;
}

/* Deserialize coefficients from ANSA2_COEFF_BITS per entry into centered form. */
void ansa2_encode_poly(ANSA2_POLY_32 *a, const unsigned char *in) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t u;
  uint64_t mask = (1ULL << ANSA2_COEFF_BITS) - 1;

  for (i = 0; i < ANSA2_N; i++) {
    while (acc_bits < ANSA2_COEFF_BITS) {
      acc |= ((uint64_t)in[in_pos++]) << acc_bits;
      acc_bits += 8;
    }

    u = acc & mask;
    acc >>= ANSA2_COEFF_BITS;
    acc_bits -= ANSA2_COEFF_BITS;

    a->poly[i] = (int64_t)u - (int64_t)ANSA2_COEFF_BIAS;
  }
}

/* Serialize coefficients with ANSA2_COEFF_BITS per entry, using a centered map:
 *   v in [-ANSA2_COEFF_BIAS, ANSA2_COEFF_BIAS] -> u = v + ANSA2_COEFF_BIAS in [0, ANSA2_Q-1].
 * If input is in [0, ANSA2_Q-1], we first center by subtracting/adding ANSA2_Q. */
uint32_t ansa2_decode_poly(unsigned char *out, const ANSA2_POLY_32 *a) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t out_pos = 0;
  int64_t v;
  uint64_t u;

  for (i = 0; i < ANSA2_N; i++) {
    v = a->poly[i];
    if (v > (int64_t)ANSA2_COEFF_BIAS) {
      v -= ANSA2_Q;
    } else if (v < -(int64_t)ANSA2_COEFF_BIAS) {
      v += ANSA2_Q;
    }

    u = (uint64_t)(v + ANSA2_COEFF_BIAS);
    acc |= u << acc_bits;
    acc_bits += ANSA2_COEFF_BITS;

    while (acc_bits >= 8) {
      out[out_pos++] = (unsigned char)(acc & 0xff);
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits) {
    out[out_pos++] = (unsigned char)(acc & 0xff);
  }

  return out_pos;
}



void ansa2_encode_poly_nm(ANSA2_POLY_32 *a, const unsigned char *in) {
  uint32_t p;

  ansa2_encode_poly(a, in);
  for (p = 0; p < ANSA2_N; p++) {
    if (a->poly[p] < 0) {
	  a->poly[p] += ANSA2_Q;
    }
  }
}

/* Raw ciphertexts use canonical [0, q) representatives directly. */
void ansa2_encode_poly_plain_nm(ANSA2_POLY_32 *a, const unsigned char *in) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t in_pos = 0;
  uint64_t mask = (1ULL << ANSA2_COEFF_BITS) - 1ULL;

  for (i = 0; i < ANSA2_N; i++) {
    uint64_t u;

    while (acc_bits < ANSA2_COEFF_BITS) {
      acc |= ((uint64_t)in[in_pos++]) << acc_bits;
      acc_bits += 8;
    }

    u = acc & mask;
    acc >>= ANSA2_COEFF_BITS;
    acc_bits -= ANSA2_COEFF_BITS;
    if (u >= ANSA2_Q) {
      u -= ANSA2_Q;
    }

    a->poly[i] = (int32_t)u;
  }
}

void ansa2_encode_poly_du_nm(ANSA2_POLY_32 *a, const unsigned char *in) {
  ansa2_encode_poly_compressed_nm_bits(a, in, ANSA2_CT_DU);
}

void ansa2_encode_poly_dv_nm(ANSA2_POLY_32 *a, const unsigned char *in) {
  ansa2_encode_poly_compressed_nm_bits(a, in, ANSA2_CT_DV);
}

uint32_t ansa2_decode_poly_du(unsigned char *out, const ANSA2_POLY_32 *a) {
  return ansa2_decode_poly_compressed_bits(out, a, ANSA2_CT_DU);
}

uint32_t ansa2_decode_poly_dv(unsigned char *out, const ANSA2_POLY_32 *a) {
  return ansa2_decode_poly_compressed_bits(out, a, ANSA2_CT_DV);
}

uint32_t ansa2_decode_poly_plain(unsigned char *out, const ANSA2_POLY_32 *a) {
  uint64_t i;
  uint64_t acc = 0;
  uint32_t acc_bits = 0;
  uint64_t out_pos = 0;

  for (i = 0; i < ANSA2_N; i++) {
    int64_t v = a->poly[i];
    uint64_t u;

    if (v < 0) {
      v += ANSA2_Q;
    } else if (v >= ANSA2_Q) {
      v -= ANSA2_Q;
    }

    u = (uint64_t)v;
    acc |= u << acc_bits;
    acc_bits += ANSA2_COEFF_BITS;

    while (acc_bits >= 8) {
      out[out_pos++] = (unsigned char)(acc & 0xff);
      acc >>= 8;
      acc_bits -= 8;
    }
  }

  if (acc_bits) {
    out[out_pos++] = (unsigned char)(acc & 0xff);
  }

  return (uint32_t)out_pos;
}

/* Deserialize a byte array into an array of ANSA2_POLY_32 values. */
void ansa2_encode_poly_vec(ANSA2_POLY_32 *a, const unsigned char *in, const uint64_t count) {
  uint64_t i;

  for (i = 0; i < count; i++) {
    ansa2_encode_poly(a + i, in + (i * ANSA2_POLY_32_BYTES));
  }
}

void ansa2_encode_poly_vec_nm(ANSA2_POLY_32 *a, const unsigned char *in, const uint64_t count) {
  uint64_t i;

  for (i = 0; i < count; i++) {
    ansa2_encode_poly_nm(a + i, in + (i * ANSA2_POLY_32_BYTES));	
  }
}

void ansa2_encode_poly_vec_plain_nm(ANSA2_POLY_32 *a, const unsigned char *in,
                                    const uint64_t count) {
  uint64_t i;

  for (i = 0; i < count; i++) {
    ansa2_encode_poly_plain_nm(a + i, in + (i * ANSA2_POLY_32_BYTES));
  }
}

/* Serialize an array of ANSA2_POLY_32 values into a byte array. */
uint32_t ansa2_decode_poly_vec(unsigned char *out, const ANSA2_POLY_32 *a, const uint64_t count) {
  uint64_t i, offset = 0;

  for (i = 0; i < count; i++) {
    offset +=ansa2_decode_poly(out + (i * ANSA2_POLY_32_BYTES), a + i);
  }

  return (uint32_t)offset;
}

uint32_t ansa2_decode_poly_vec_plain(unsigned char *out, const ANSA2_POLY_32 *a,
                                     const uint64_t count) {
  uint64_t i, offset = 0;

  for (i = 0; i < count; i++) {
    offset += ansa2_decode_poly_plain(out + (i * ANSA2_POLY_32_BYTES), a + i);
  }

  return (uint32_t)offset;
}

/* Deserialize a compact byte array into a ANSA2_MAT_32 (row-major order). */
void ansa2_encode_mat64(ANSA2_MAT_32 *a, const unsigned char *in) {
  uint64_t i, j;
  const unsigned char *p = in;

  for (i = 0; i < ANSA2_L + 1; i++) {
    for (j = 0; j < ANSA2_L + 1; j++) {
      ansa2_encode_poly(&(a->mat[i][j]), p);
      p += ANSA2_POLY_32_BYTES;
    }
  }
}

/* Serialize a ANSA2_MAT_32 (row-major order) into a compact byte array. */
uint32_t ansa2_decode_mat64(unsigned char *out, const ANSA2_MAT_32 *a) {
  uint64_t i, j;
  unsigned char *p = out;

  for (i = 0; i < ANSA2_L + 1; i++) {
    for (j = 0; j < ANSA2_L + 1; j++) {
      ansa2_decode_poly(p, &(a->mat[i][j]));
      p += ANSA2_POLY_32_BYTES;
    }
  }
  return (uint32_t)(p-out);
}
