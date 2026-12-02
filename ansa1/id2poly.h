#ifndef __ID_POLY_H__
#define __ID_POLY_H__

#include "encode.h"
#include "ntt.h"
#include "poly.h"

#include <stdint.h>
#ifndef ID_USAGE_KEM
#define ID_USAGE_KEM	0
#endif
#define ANSA1_ID2POLY_STACK_BYTES 256U
#define ANSA1_ID_HASH_BYTES 32U
#define ANSA1_PKH_BYTES 32U

int ansa1_public_key_hash(unsigned char out[ANSA1_PKH_BYTES],
                          const ANSA1_POLY_32 *h);
int ansa1_id2poly_ex(ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                     const unsigned char *pkh, const unsigned char *id,
                     const unsigned int id_len, const int usage,
                     const int ntt);
int ansa1_id2poly(ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                  const unsigned char *pkh, const unsigned char *id,
                  const unsigned int id_len);
#endif
