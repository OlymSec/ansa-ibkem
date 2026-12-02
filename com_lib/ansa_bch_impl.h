#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if !defined(ANSA_BCH_T) || !defined(ANSA_BCH_ECC_BITS) || \
    !defined(ANSA_BCH_ECC_BYTES) || !defined(ANSA_BCH_DATA_BITS) || \
    !defined(ANSA_BCH_DATA_BYTES) || !defined(ANSA_BCH_CODE_BYTES) || \
    !defined(ANSA_BCH_PAYLOAD_MAX_BYTES)
#error "ANSA BCH constants are not bound"
#endif

#if !defined(ANSA_BCH_TAB_A_POW) || !defined(ANSA_BCH_TAB_MOD8) || \
    !defined(ANSA_BCH_TAB_MOD8_BASIS)
#error "ANSA BCH table symbols are not bound"
#endif

#if !defined(ANSA_BCH_FUNC_INIT) || \
    !defined(ANSA_BCH_FUNC_38429_ENCODE) || \
    !defined(ANSA_BCH_FUNC_38429_DECODE) || \
    !defined(ANSA_BCH_FUNC_38429_DECODE_CHECKED) || \
    !defined(ANSA_BCH_FUNC_38429_HAS_ERROR_CT) || \
    !defined(ANSA_BCH_FUNC_38529_ENCODE) || \
    !defined(ANSA_BCH_FUNC_38529_DECODE) || \
    !defined(ANSA_BCH_FUNC_38529_HAS_ERROR_CT)
#error "ANSA BCH function symbols are not bound"
#endif

#define ANSA_BCH_M 9U
#define ANSA_BCH_FIELD_N ((1U << ANSA_BCH_M) - 1U)
#define ANSA_BCH_ECC_WORDS ((ANSA_BCH_ECC_BITS + 31U) / 32U)
#define ANSA_BCH_SYNDROMES (2U * ANSA_BCH_T)

static uint32_t ct_nonzero_u32(uint32_t x) {
  return (x | (0U - x)) >> 31;
}

static uint32_t ct_zero_u32(uint32_t x) {
  return ct_nonzero_u32(x) ^ 1U;
}

static uint32_t ct_eq_u32(uint32_t x, uint32_t y) {
  return ct_zero_u32(x ^ y);
}

static uint32_t ct_lt_u32(uint32_t x, uint32_t y) {
  return (x - y) >> 31;
}

static uint32_t ct_mask_u32(uint32_t bit) {
  return 0U - (bit & 1U);
}

static uint32_t ct_select_u32(uint32_t oldv, uint32_t newv, uint32_t bit) {
  const uint32_t mask = ct_mask_u32(bit);
  return oldv ^ (mask & (oldv ^ newv));
}

static uint32_t ct_reduce_mod_511(uint32_t x) {
  uint32_t ge;

  x = (x & ANSA_BCH_FIELD_N) + (x >> ANSA_BCH_M);
  x = (x & ANSA_BCH_FIELD_N) + (x >> ANSA_BCH_M);
  ge = ct_lt_u32(x, ANSA_BCH_FIELD_N) ^ 1U;
  x -= ANSA_BCH_FIELD_N & ct_mask_u32(ge);
  ge = ct_lt_u32(x, ANSA_BCH_FIELD_N) ^ 1U;
  x -= ANSA_BCH_FIELD_N & ct_mask_u32(ge);
  return x;
}

static uint16_t gf_mul(uint32_t a, uint32_t b) {
  uint32_t r = 0;
  unsigned int i;

  /* Tables use GF(2^9) with primitive polynomial x^9 + x^4 + 1. */
  a &= 0x1ffU;
  b &= 0x1ffU;
  for (i = 0; i < ANSA_BCH_M; i++) {
    r ^= a & ct_mask_u32(b & 1U);
    b >>= 1;
    a = (a << 1) ^ (0x211U & ct_mask_u32(a >> (ANSA_BCH_M - 1U)));
    a &= 0x1ffU;
  }
  return (uint16_t)(r & 0x1ffU);
}

static inline uint16_t gf_square(uint32_t a) {
  return gf_mul(a, a);
}

static inline uint16_t gf_mul_alpha(uint32_t a) {
  return (uint16_t)(((a << 1) & 0x1ffU) ^
                    (0x11U & ct_mask_u32(a >> (ANSA_BCH_M - 1U))));
}

static inline uint16_t gf_mul_alpha_pow(uint32_t a, unsigned int exponent) {
  unsigned int i;

  for (i = 0; i < exponent; i++) {
    a = gf_mul_alpha(a);
  }
  return (uint16_t)a;
}

static uint16_t gf_inv(uint32_t a) {
  uint16_t r = 1U;
  int bit;

  for (bit = 8; bit >= 0; bit--) {
    r = gf_mul(r, r);
    if (((ANSA_BCH_FIELD_N - 1U) >> bit) & 1U) {
      r = gf_mul(r, a);
    }
  }
  return r;
}

static uint32_t ct_load_u32(const uint32_t *arr, size_t len, uint32_t index) {
  size_t i;
  uint32_t acc = 0;

  for (i = 0; i < len; i++) {
    acc |= arr[i] & ct_mask_u32(ct_eq_u32((uint32_t)i, index));
  }
  return acc;
}

static void mod8_lookup(uint32_t out[ANSA_BCH_ECC_WORDS], uint32_t index) {
  unsigned int bit;
  unsigned int w;

  for (w = 0; w < ANSA_BCH_ECC_WORDS; w++) {
    out[w] = 0;
  }
  for (bit = 0; bit < 8U; bit++) {
    const uint32_t mask = ct_mask_u32((index >> bit) & 1U);
#ifndef ANSA_BCH_LIGHT_TABLES
    const uint32_t row = 1U << bit;
#endif
    for (w = 0; w < ANSA_BCH_ECC_WORDS; w++) {
#ifdef ANSA_BCH_LIGHT_TABLES
      out[w] ^= ANSA_BCH_TAB_MOD8_BASIS[bit][w] & mask;
#else
      out[w] ^= ANSA_BCH_TAB_MOD8[row * ANSA_BCH_ECC_WORDS + w] & mask;
#endif
    }
  }
}

static void encode_bch_words(uint32_t ecc[ANSA_BCH_ECC_WORDS],
                             const uint8_t data[ANSA_BCH_DATA_BYTES]) {
  unsigned int pos;

  memset(ecc, 0, ANSA_BCH_ECC_WORDS * sizeof(ecc[0]));
  for (pos = 0; pos < ANSA_BCH_DATA_BYTES; pos++) {
    uint32_t tab[ANSA_BCH_ECC_WORDS];
    const uint32_t index = ((ecc[0] >> 24) ^ data[pos]) & 0xffU;
    unsigned int i;

    mod8_lookup(tab, index);
    for (i = 0; i + 1U < ANSA_BCH_ECC_WORDS; i++) {
      ecc[i] = ((ecc[i] << 8) | (ecc[i + 1U] >> 24)) ^ tab[i];
    }
    ecc[ANSA_BCH_ECC_WORDS - 1U] =
        (ecc[ANSA_BCH_ECC_WORDS - 1U] << 8) ^
        tab[ANSA_BCH_ECC_WORDS - 1U];
  }
  ecc[ANSA_BCH_ECC_WORDS - 1U] &= ~1U;
}

static void store_ecc(uint8_t out[ANSA_BCH_ECC_BYTES],
                      const uint32_t ecc[ANSA_BCH_ECC_WORDS]) {
  unsigned int i;

  for (i = 0; i < ANSA_BCH_ECC_WORDS; i++) {
    out[4U * i + 0U] = (uint8_t)(ecc[i] >> 24);
    out[4U * i + 1U] = (uint8_t)(ecc[i] >> 16);
    out[4U * i + 2U] = (uint8_t)(ecc[i] >> 8);
    out[4U * i + 3U] = (uint8_t)ecc[i];
  }
  out[ANSA_BCH_ECC_BYTES - 1U] &= 0xfeU;
}

static void load_ecc(uint32_t out[ANSA_BCH_ECC_WORDS],
                     const uint8_t in[ANSA_BCH_ECC_BYTES]) {
  unsigned int i;

  for (i = 0; i < ANSA_BCH_ECC_WORDS; i++) {
    out[i] = ((uint32_t)in[4U * i + 0U] << 24) |
             ((uint32_t)in[4U * i + 1U] << 16) |
             ((uint32_t)in[4U * i + 2U] << 8) |
             ((uint32_t)in[4U * i + 3U]);
  }
  out[ANSA_BCH_ECC_WORDS - 1U] &= ~1U;
}

static void compute_syndromes(uint32_t ecc[ANSA_BCH_ECC_WORDS],
                              uint32_t syn[ANSA_BCH_SYNDROMES]) {
  int s = (int)ANSA_BCH_ECC_BITS;
  unsigned int word;

  memset(syn, 0, ANSA_BCH_SYNDROMES * sizeof(syn[0]));
  for (word = 0; word < ANSA_BCH_ECC_WORDS; word++) {
    const uint32_t poly = ecc[word];
    const unsigned int start_bit = (s > 32) ? 0U : (unsigned int)(32 - s);
    unsigned int bit;

    s -= 32;
    for (bit = start_bit; bit < 32U; bit++) {
      const uint32_t bit_set = (poly >> bit) & 1U;
      const uint32_t exponent = (uint32_t)(s + (int)bit);
      unsigned int j;

      for (j = 0; j < ANSA_BCH_SYNDROMES; j += 2U) {
        const uint32_t index =
            ct_reduce_mod_511((uint32_t)(j + 1U) * exponent);
        syn[j] ^= ((uint32_t)ANSA_BCH_TAB_A_POW[index]) * bit_set;
      }
    }
  }

  for (word = 0; word < ANSA_BCH_T; word++) {
    syn[2U * word + 1U] = (uint32_t)gf_square(syn[word]);
  }
}

static int compute_error_locator_polynomial(
    const uint32_t syn[ANSA_BCH_SYNDROMES],
    uint32_t elp_c[ANSA_BCH_T + 1U], uint32_t *deg) {
  uint32_t pelp_c[2U * ANSA_BCH_T + 1U] = {0};
  uint32_t elp_copy_c[2U * ANSA_BCH_T + 1U] = {0};
  uint32_t d = syn[0];
  uint32_t tmp = 0;
  uint32_t pd = 1;
  uint32_t factor = 0;
  uint32_t elp_deg = 0;
  uint32_t pelp_deg = 1;
  int pp = -1;
  unsigned int i;

  memset(elp_c, 0, (ANSA_BCH_T + 1U) * sizeof(elp_c[0]));
  pelp_c[0] = 1;
  elp_c[0] = 1;

  for (i = 0; i < ANSA_BCH_T; i++) {
    const uint32_t in_bounds = ct_lt_u32(elp_deg, ANSA_BCH_T + 1U);
    const uint32_t d_flag = ct_nonzero_u32(d) & in_bounds;
    const int k = ((int)(2U * i) - pp) * (int)d_flag;
    uint32_t update[ANSA_BCH_T + 1U];
    unsigned int j;
    uint32_t v;

    for (j = 0; j <= ANSA_BCH_T; j++) {
      const uint32_t bounds = ct_lt_u32(j, elp_deg + 1U);
      elp_copy_c[j] = ct_select_u32(elp_copy_c[j], elp_c[j],
                                    d_flag & bounds);
    }

    factor = ct_select_u32(factor, gf_mul(d, gf_inv(pd)), d_flag);

    for (j = 0; j <= ANSA_BCH_T; j++) {
      const uint32_t active = ct_lt_u32(j, pelp_deg + 1U) & d_flag;
      const uint32_t pelp_val = pelp_c[j];
      const uint32_t nonzero = ct_nonzero_u32(pelp_val) & active;

      update[j] = ((uint32_t)gf_mul(factor, pelp_val)) * nonzero;
    }
    for (j = 0; j <= ANSA_BCH_T; j++) {
      uint32_t newv = elp_c[j];
      unsigned int m;

      for (m = 0; m <= ANSA_BCH_T; m++) {
        const uint32_t index = (uint32_t)((int)m + k);
        newv ^= update[m] & ct_mask_u32(ct_eq_u32(j, index));
      }
      elp_c[j] = newv;
    }

    tmp = (pelp_deg - 1U + (uint32_t)k) * d_flag;
    v = ct_lt_u32(elp_deg, tmp) & d_flag;
    pelp_deg = ct_select_u32(pelp_deg, elp_deg + 1U, v);
    for (j = 0; j <= ANSA_BCH_T; j++) {
      const uint32_t bounds = ct_lt_u32(j, elp_deg + 1U);
      pelp_c[j] = ct_select_u32(pelp_c[j], elp_copy_c[j], v & bounds);
    }
    elp_deg = ct_select_u32(elp_deg, tmp, v);
    pd = ct_select_u32(pd, d, v);
    pp = (int)ct_select_u32((uint32_t)pp, 2U * i, v);

    v = ct_lt_u32(i, ANSA_BCH_T - 1U) & in_bounds;
    d = ct_select_u32(
        d, (i < ANSA_BCH_T - 1U) ? syn[2U * i + 2U] : 0U, v);
    elp_deg++;
    for (j = 1; j <= ANSA_BCH_T; j++) {
      const uint32_t active = ct_lt_u32(j, elp_deg) & v;
      const uint32_t syn_index =
          (j <= 2U * i + 2U) ? (2U * i + 2U - j) : 0U;
      const uint32_t syn_val = syn[syn_index];
      const uint32_t elp_val = elp_c[j];
      const uint32_t nonzero =
          ct_nonzero_u32(elp_val) & ct_nonzero_u32(syn_val) & active;

      d ^= ((uint32_t)gf_mul(elp_val, syn_val)) * nonzero;
    }
    elp_deg--;
  }

  *deg = elp_deg;
  return (int)ct_select_u32(elp_deg, (uint32_t)-1,
                            ct_lt_u32(ANSA_BCH_T, elp_deg));
}

static int chien_search_and_fix(const uint32_t p[ANSA_BCH_T + 1U],
                                uint8_t data[ANSA_BCH_DATA_BYTES], int d) {
  uint16_t terms[ANSA_BCH_T + 1U] = {0};
  const uint32_t d_as_u32 = (uint32_t)d;
  const uint32_t d_ok = (d_as_u32 >> 31) ^ 1U;
  const uint32_t d_u = d_as_u32 & ct_mask_u32(d_ok);
  const uint32_t p0 = p[0];
  const uint32_t pd = ct_load_u32(p, ANSA_BCH_T + 1U, d_u);
  const uint32_t inv_pd = gf_inv(pd);
  const uint32_t pd_nonzero = ct_nonzero_u32(pd);
  const uint32_t syn0 =
      ((uint32_t)gf_mul(p0, inv_pd)) * (ct_nonzero_u32(p0) & pd_nonzero);
  uint32_t count = 0;
  uint32_t stopped = 0;
  unsigned int i;

  for (i = 1; i <= ANSA_BCH_T; i++) {
    const uint32_t active = ct_lt_u32(i, d_u) & d_ok;
    const uint32_t leading = ct_eq_u32(i, d_u) & d_ok;
    const uint32_t pi = p[i];
    const uint32_t nonzero = ct_nonzero_u32(pi) & active;
    const uint32_t coeff =
        ((uint32_t)gf_mul(pi, inv_pd)) * (nonzero & pd_nonzero);
    const uint32_t coeff_term = gf_mul_alpha_pow(coeff, i);
    const uint32_t leading_term =
        ((uint32_t)ANSA_BCH_TAB_A_POW[i]) * leading;

    terms[i] = (uint16_t)(coeff_term ^ leading_term);
  }

  for (i = 1; i <= ANSA_BCH_FIELD_N; i++) {
    uint32_t syn = syn0;
    unsigned int j;
    uint32_t root;

    for (j = 1; j <= ANSA_BCH_T; j++) {
      syn ^= (uint32_t)terms[j];
    }

    root = ct_zero_u32(syn) & (stopped ^ 1U) & d_ok;
    if (i <= ANSA_BCH_DATA_BITS) {
      const uint32_t converted = i - 1U;
      const uint8_t bit = (uint8_t)(1U << (7U - (converted & 7U)));
      data[converted >> 3] ^= (uint8_t)(bit & ct_mask_u32(root));
    }
    count += root;
    stopped |= ct_eq_u32(count, d_u) & root;
    terms[1] = gf_mul_alpha_pow(terms[1], 1U);
    terms[2] = gf_mul_alpha_pow(terms[2], 2U);
    terms[3] = gf_mul_alpha_pow(terms[3], 3U);
    terms[4] = gf_mul_alpha_pow(terms[4], 4U);
    terms[5] = gf_mul_alpha_pow(terms[5], 5U);
    terms[6] = gf_mul_alpha_pow(terms[6], 6U);
    terms[7] = gf_mul_alpha_pow(terms[7], 7U);
    terms[8] = gf_mul_alpha_pow(terms[8], 8U);
    terms[9] = gf_mul_alpha_pow(terms[9], 9U);
    terms[10] = gf_mul_alpha_pow(terms[10], 10U);
    terms[11] = gf_mul_alpha_pow(terms[11], 11U);
    terms[12] = gf_mul_alpha_pow(terms[12], 12U);
    terms[13] = gf_mul_alpha_pow(terms[13], 13U);
    terms[14] = gf_mul_alpha_pow(terms[14], 14U);
  }

  return (int)(count * (ct_eq_u32(count, d_u) & d_ok));
}

static uint32_t decode_bch_const(uint8_t data[ANSA_BCH_DATA_BYTES],
                                 uint32_t ecc[ANSA_BCH_ECC_WORDS]) {
  uint32_t syn[ANSA_BCH_SYNDROMES];
  uint32_t elp_c[ANSA_BCH_T + 1U];
  uint32_t deg = 0;
  uint32_t err_ok;
  int err;
  int nroots;

  compute_syndromes(ecc, syn);
  err = compute_error_locator_polynomial(syn, elp_c, &deg);
  nroots = chien_search_and_fix(elp_c, data, err);

  err_ok = (((uint32_t)err) >> 31) ^ 1U;
  err_ok &= ct_eq_u32((uint32_t)nroots, (uint32_t)err);
  return err_ok;
}

int ANSA_BCH_FUNC_INIT(void) {
  return 0;
}

int ANSA_BCH_FUNC_38429_ENCODE(uint8_t codeword[ANSA_BCH_CODE_BYTES],
                               const uint8_t *msg, size_t msg_bytes) {
  uint8_t data[ANSA_BCH_DATA_BYTES];
  uint32_t ecc_words[ANSA_BCH_ECC_WORDS];

  if (codeword == NULL || msg == NULL || msg_bytes == 0U ||
      msg_bytes > ANSA_BCH_PAYLOAD_MAX_BYTES) {
    return -1;
  }

  memset(data, 0, sizeof(data));
  memcpy(data, msg, msg_bytes);
  encode_bch_words(ecc_words, data);

  memset(codeword, 0, ANSA_BCH_CODE_BYTES);
  memcpy(codeword, data, ANSA_BCH_DATA_BYTES);
  store_ecc(codeword + ANSA_BCH_DATA_BYTES, ecc_words);
  return 0;
}

int ANSA_BCH_FUNC_38429_DECODE_CHECKED(
    uint8_t *msg, size_t msg_bytes,
    const uint8_t codeword[ANSA_BCH_CODE_BYTES]) {
  uint8_t data[ANSA_BCH_DATA_BYTES];
  uint8_t recv_ecc[ANSA_BCH_ECC_BYTES];
  uint32_t calc_ecc[ANSA_BCH_ECC_WORDS];
  uint32_t recv_ecc_words[ANSA_BCH_ECC_WORDS];
  uint8_t bad = 0;
  uint32_t ok;
  size_t i;

#ifdef ANSA_BCH_ALLOW_NON_CT_CLEAN_FASTPATH
  uint32_t diff = 0;
#endif
  if (msg == NULL || codeword == NULL || msg_bytes == 0U ||
      msg_bytes > ANSA_BCH_PAYLOAD_MAX_BYTES) {
    return -1;
  }

  memcpy(data, codeword, ANSA_BCH_DATA_BYTES);
  memcpy(recv_ecc, codeword + ANSA_BCH_DATA_BYTES, ANSA_BCH_ECC_BYTES);
  bad = (uint8_t)(codeword[ANSA_BCH_CODE_BYTES - 1U] & 1U);
  recv_ecc[ANSA_BCH_ECC_BYTES - 1U] &= 0xfeU;

  encode_bch_words(calc_ecc, data);
  load_ecc(recv_ecc_words, recv_ecc);
  for (i = 0; i < ANSA_BCH_ECC_WORDS; i++) {
    calc_ecc[i] ^= recv_ecc_words[i];
#ifdef ANSA_BCH_ALLOW_NON_CT_CLEAN_FASTPATH
    diff |= calc_ecc[i];
#endif
  }

#ifdef ANSA_BCH_ALLOW_NON_CT_CLEAN_FASTPATH
  diff |= (uint32_t)(codeword[ANSA_BCH_CODE_BYTES - 1U] & 1U);
  if (!diff) {
    memcpy(msg, data, msg_bytes);
    return 0;
  }
#endif
  ok = decode_bch_const(data, calc_ecc);
  for (i = msg_bytes; i < ANSA_BCH_DATA_BYTES; i++) {
    bad |= data[i];
  }
  ok &= ct_zero_u32((uint32_t)bad);
  memcpy(msg, data, msg_bytes);
  return (int)ok - 1;
}

int ANSA_BCH_FUNC_38429_HAS_ERROR_CT(
    const uint8_t codeword[ANSA_BCH_CODE_BYTES]) {
  uint32_t calc_ecc[ANSA_BCH_ECC_WORDS];
  uint32_t recv_ecc_words[ANSA_BCH_ECC_WORDS];
  uint8_t recv_ecc[ANSA_BCH_ECC_BYTES];
  uint32_t diff = 0;
  size_t i;

  if (codeword == NULL) {
    return -1;
  }

  encode_bch_words(calc_ecc, codeword);
  memcpy(recv_ecc, codeword + ANSA_BCH_DATA_BYTES, ANSA_BCH_ECC_BYTES);
  recv_ecc[ANSA_BCH_ECC_BYTES - 1U] &= 0xfeU;
  load_ecc(recv_ecc_words, recv_ecc);
  for (i = 0; i < ANSA_BCH_ECC_WORDS; i++) {
    diff |= calc_ecc[i] ^ recv_ecc_words[i];
  }
  diff |= (uint32_t)(codeword[ANSA_BCH_CODE_BYTES - 1U] & 1U);
  return (int)ct_nonzero_u32(diff);
}

int ANSA_BCH_FUNC_38429_DECODE(uint8_t *msg, size_t msg_bytes,
                               const uint8_t codeword[ANSA_BCH_CODE_BYTES]) {
  return ANSA_BCH_FUNC_38429_DECODE_CHECKED(msg, msg_bytes, codeword);
}

int ANSA_BCH_FUNC_38529_ENCODE(uint8_t codeword[ANSA_BCH_CODE_BYTES],
                               const uint8_t *msg, size_t msg_bytes) {
  return ANSA_BCH_FUNC_38429_ENCODE(codeword, msg, msg_bytes);
}

int ANSA_BCH_FUNC_38529_DECODE(uint8_t *msg, size_t msg_bytes,
                               const uint8_t codeword[ANSA_BCH_CODE_BYTES]) {
  return ANSA_BCH_FUNC_38429_DECODE(msg, msg_bytes, codeword);
}

int ANSA_BCH_FUNC_38529_HAS_ERROR_CT(
    const uint8_t codeword[ANSA_BCH_CODE_BYTES]) {
  return ANSA_BCH_FUNC_38429_HAS_ERROR_CT(codeword);
}
