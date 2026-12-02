#ifndef ANSA2_BCH_H
#define ANSA2_BCH_H

#include "param.h"

#include <stddef.h>
#include <stdint.h>

#define ANSA2_BCH_N 511U
#define ANSA2_BCH_T 14U
#define ANSA2_BCH_ECC_BITS 127U
#define ANSA2_BCH_ECC_BYTES 16U
#define ANSA2_BCH_DATA_BITS 384U
#define ANSA2_BCH_DATA_BYTES 48U
#define ANSA2_BCH_CODE_BITS 511U
#define ANSA2_BCH_CODE_BYTES 64U
#define ANSA2_BCH_PAYLOAD_MAX_BYTES 48U

#if ANSA2_MSG_BYTES > ANSA2_BCH_PAYLOAD_MAX_BYTES
#error "Current BCH(511,384,29) backend supports at most 48 message bytes"
#endif

int ansa2_bch_init(void);

int ansa2_bch38429_encode(uint8_t codeword[ANSA2_BCH_CODE_BYTES],
                          const uint8_t *msg, size_t msg_bytes);

int ansa2_bch38429_decode(uint8_t *msg, size_t msg_bytes,
                          const uint8_t codeword[ANSA2_BCH_CODE_BYTES]);

int ansa2_bch38429_decode_checked(
    uint8_t *msg, size_t msg_bytes,
    const uint8_t codeword[ANSA2_BCH_CODE_BYTES]);

int ansa2_bch38429_has_error_ct(
    const uint8_t codeword[ANSA2_BCH_CODE_BYTES]);

int ansa2_bch38529_encode(uint8_t codeword[ANSA2_BCH_CODE_BYTES],
                          const uint8_t *msg, size_t msg_bytes);

int ansa2_bch38529_decode(uint8_t *msg, size_t msg_bytes,
                          const uint8_t codeword[ANSA2_BCH_CODE_BYTES]);

int ansa2_bch38529_has_error_ct(
    const uint8_t codeword[ANSA2_BCH_CODE_BYTES]);

#endif
