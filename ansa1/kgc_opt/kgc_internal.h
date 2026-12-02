#ifndef ANSA1_KGC_INTERNAL_H
#define ANSA1_KGC_INTERNAL_H

#include "kgc.h"
#include "id2poly.h"

#include <stdint.h>

#define ANSA1_BASIS_HASH_BYTES 64U

typedef struct {
  int alg;
  int valid;
  int status;
  int pad;
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  unsigned char pkh[ANSA1_PKH_BYTES];
  unsigned char basis_hash[ANSA1_BASIS_HASH_BYTES];
} ansa1_master_prvkey_st;

#define ANSA1_EXTRACT_SEED_BYTES 64U

int ansa1_hybs_extract(ANSA1_POLY_32 *t, const ANSA1_MAT_32 *basis,
                        const ANSA1_POLY_32 *a, const unsigned char *id,
                        const unsigned int id_len, uint64_t l);
int ansa1_hybs_extract_prec(ANSA1_POLY_32 *t, const void *master_prvkey,
                             const ANSA1_POLY_32 *a, const unsigned char *id,
                             const unsigned int id_len, uint64_t l);

int ansa1_keyload_antrag_prec(void **master_prvkey, ANSA1_POLY_32 *h,
                               const unsigned char *basis_bytes,
                               const unsigned char *h_bytes);
int ansa1_antrag_keygen(ANSA1_MAT_32 *basis, ANSA1_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out);
int ansa1_antrag_extract_ibe_poly(ANSA1_POLY_32 *t,
                                   const ANSA1_MAT_32 *basis,
                                   const ANSA1_POLY_32 *a,
                                   const unsigned char seed[ANSA1_EXTRACT_SEED_BYTES]);
int ansa1_antrag_extract_ibe_poly_prec(ANSA1_POLY_32 *t,
                                        const void *master_prvkey,
                                        const ANSA1_POLY_32 *a,
                                        const unsigned char seed[ANSA1_EXTRACT_SEED_BYTES]);
void ansa1_master_prvkey_free_antrag(void *master_prvkey);

#endif
