#ifndef __ID_POLY_H__
#define __ID_POLY_H__

#include "encode.h"
#include "ntt.h"
#include "poly.h"

#include <stdint.h>
#ifndef ID_USAGE_KEM
#define ID_USAGE_KEM	0
#endif
#define ANSA2_ID2POLY_STACK_BYTES 256U
#define ANSA2_ID_HASH_BYTES 32U
#define ANSA2_PKH_BYTES 32U

int ansa2_public_key_hash(unsigned char out[ANSA2_PKH_BYTES],
                          const ANSA2_POLY_32 *h);
int ansa2_id2poly_ex(ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
                     const unsigned char *pkh, const unsigned char *id,
                     const unsigned int id_len, const int usage,
                     const int ntt);
int ansa2_id2poly(ANSA2_POLY_32 *a, const ANSA2_POLY_32 *h,
                  const unsigned char *pkh, const unsigned char *id,
                  const unsigned int id_len);
#endif
