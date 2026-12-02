/* ****************************** *
 * KGC Upper-Layer APIs          *
 * ****************************** */

#ifndef ANSA1_KGC_H
#define ANSA1_KGC_H

#include "mat.h"
#include "poly.h"

#include <stdint.h>

int ansa1_keygen(unsigned char *basis_bytes, unsigned char *h_bytes,
                 const int alg);
void ansa1_load_master_key(ANSA1_MAT_32 *basis, ANSA1_POLY_32 *h,
                           const unsigned char *basis_bytes,
                           const unsigned char *h_bytes);
int ansa1_load_master_key_prec(void **ctx, ANSA1_POLY_32 *h,
                               const unsigned char *basis_bytes,
                               const unsigned char *h_bytes, int alg);
int ansa1_free_master_key(void *ctx);

int ansa1_extract_by_id(unsigned char *t_bytes, const ANSA1_MAT_32 *basis,
                        const ANSA1_POLY_32 *h, const unsigned char *id,
                        const unsigned int id_len);
int ansa1_extract_by_id_prec(unsigned char *t_bytes,
                             const void *ctx,
                             const unsigned char *id,
                             const unsigned int id_len);

#endif
