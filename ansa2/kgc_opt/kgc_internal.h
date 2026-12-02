#ifndef ANSA2_KGC_INTERNAL_H
#define ANSA2_KGC_INTERNAL_H

#include "kgc.h"
#include "id2poly.h"

#include <stdint.h>

#define ANSA2_BASIS_HASH_BYTES 64U

typedef struct {
  int alg;
  int valid;
  int status;
  int pad;
  ANSA2_MAT_32 basis;
  ANSA2_POLY_32 h;
  unsigned char pkh[ANSA2_PKH_BYTES];
  unsigned char basis_hash[ANSA2_BASIS_HASH_BYTES];
} ansa2_master_prvkey_st;

#define ANSA2_EXTRACT_SEED_BYTES 64U

int ansa2_hybs_extract(ANSA2_POLY_32 *t, const ANSA2_MAT_32 *basis,
                        const ANSA2_POLY_32 *a, const unsigned char *id,
                        const unsigned int id_len, uint64_t l);
int ansa2_hybs_extract_prec(ANSA2_POLY_32 *t, const void *master_prvkey,
                             const ANSA2_POLY_32 *a, const unsigned char *id,
                             const unsigned int id_len, uint64_t l);

int ansa2_keyload_antrag_prec(void **master_prvkey, ANSA2_POLY_32 *h,
                               const unsigned char *basis_bytes,
                               const unsigned char *h_bytes);
int ansa2_antrag_keygen(ANSA2_MAT_32 *basis, ANSA2_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out);
int ansa2_antrag_extract_ibe_poly(ANSA2_POLY_32 *t,
                                   const ANSA2_MAT_32 *basis,
                                   const ANSA2_POLY_32 *a,
                                   const unsigned char seed[ANSA2_EXTRACT_SEED_BYTES]);
int ansa2_antrag_extract_ibe_poly_prec(ANSA2_POLY_32 *t,
                                        const void *master_prvkey,
                                        const ANSA2_POLY_32 *a,
                                        const unsigned char seed[ANSA2_EXTRACT_SEED_BYTES]);
void ansa2_master_prvkey_free_antrag(void *master_prvkey);

#endif
