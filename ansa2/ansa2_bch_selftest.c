#include "ansa_bch.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static uint32_t rng_state = 0x12345678U;

static uint32_t xorshift32(void) {
  uint32_t x = rng_state;
  x ^= x << 13;
  x ^= x >> 17;
  x ^= x << 5;
  rng_state = x;
  return x;
}

static void flip_live_bit(uint8_t cw[ANSA2_BCH_CODE_BYTES], unsigned int pos) {
  cw[pos >> 3] ^= (uint8_t)(0x80U >> (pos & 7U));
}

static int decode_matches(const uint8_t cw[ANSA2_BCH_CODE_BYTES],
                          const uint8_t msg[ANSA2_BCH_DATA_BYTES]) {
  uint8_t out[ANSA2_BCH_DATA_BYTES];

  memset(out, 0xa5, sizeof(out));
  if (ansa2_bch38429_decode_checked(out, ANSA2_BCH_DATA_BYTES, cw) != 0) {
    return 0;
  }
  return memcmp(out, msg, ANSA2_BCH_DATA_BYTES) == 0;
}

int main(void) {
  uint8_t msg[ANSA2_BCH_DATA_BYTES];
  uint8_t cw[ANSA2_BCH_CODE_BYTES];
  uint8_t test[ANSA2_BCH_CODE_BYTES];
  unsigned int trial;
  unsigned int pos;

  if (ansa2_bch_init() != 0) {
    fprintf(stderr, "bch init failed\n");
    return 1;
  }

  for (trial = 0; trial < 256U; trial++) {
    unsigned int i;
    for (i = 0; i < sizeof(msg); i++) {
      msg[i] = (uint8_t)xorshift32();
    }

    if (ansa2_bch38429_encode(cw, msg, sizeof(msg)) != 0) {
      fprintf(stderr, "encode failed at trial %u\n", trial);
      return 1;
    }
    if ((cw[ANSA2_BCH_CODE_BYTES - 1U] & 1U) != 0U) {
      fprintf(stderr, "pad bit set at trial %u\n", trial);
      return 1;
    }
    if (ansa2_bch38429_has_error_ct(cw) != 0) {
      fprintf(stderr, "clean error check failed at trial %u\n", trial);
      return 1;
    }
    if (!decode_matches(cw, msg)) {
      fprintf(stderr, "clean decode failed at trial %u\n", trial);
      return 1;
    }

    for (pos = 0; pos < ANSA2_BCH_CODE_BITS; pos++) {
      memcpy(test, cw, sizeof(test));
      flip_live_bit(test, pos);
      if (ansa2_bch38429_has_error_ct(test) != 1) {
        fprintf(stderr, "single-bit error check failed at trial %u pos %u\n",
                trial, pos);
        return 1;
      }
      if (!decode_matches(test, msg)) {
        fprintf(stderr, "single-bit correction failed at trial %u pos %u\n",
                trial, pos);
        return 1;
      }
    }

    for (i = 0; i < 128U; i++) {
      uint8_t used[ANSA2_BCH_CODE_BITS] = {0};
      unsigned int weight = 1U + (xorshift32() % ANSA2_BCH_T);
      unsigned int j;

      memcpy(test, cw, sizeof(test));
      for (j = 0; j < weight; j++) {
        unsigned int p;
        do {
          p = xorshift32() % ANSA2_BCH_CODE_BITS;
        } while (used[p] != 0U);
        used[p] = 1U;
        flip_live_bit(test, p);
      }
      if (ansa2_bch38429_has_error_ct(test) != 1) {
        fprintf(stderr, "random error check failed at trial %u weight %u\n",
                trial, weight);
        return 1;
      }
      if (!decode_matches(test, msg)) {
        fprintf(stderr, "random correction failed at trial %u weight %u\n",
                trial, weight);
        return 1;
      }
    }

    memcpy(test, cw, sizeof(test));
    test[ANSA2_BCH_CODE_BYTES - 1U] ^= 1U;
    if (ansa2_bch38429_has_error_ct(test) != 1) {
      fprintf(stderr, "pad-bit error check failed at trial %u\n", trial);
      return 1;
    }
    if (decode_matches(test, msg)) {
      fprintf(stderr, "pad-bit decode accepted at trial %u\n", trial);
      return 1;
    }
  }

  printf("ANSA2 BCH self-test passed: error checks, clean decode, all single-bit positions, and random weight<=14 cases\n");
  return 0;
}
