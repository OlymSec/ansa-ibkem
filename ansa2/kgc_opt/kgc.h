/* ****************************** *
 * KGC Upper-Layer APIs          *
 * ****************************** */

#ifndef ANSA2_KGC_H
#define ANSA2_KGC_H

#include "mat.h"
#include "poly.h"

#include <stdint.h>

int ansa2_keygen(unsigned char *basis_bytes, unsigned char *h_bytes,
                 const int alg);
void ansa2_load_master_key(ANSA2_MAT_32 *basis, ANSA2_POLY_32 *h,
                           const unsigned char *basis_bytes,
                           const unsigned char *h_bytes);
int ansa2_load_master_key_prec(void **ctx, ANSA2_POLY_32 *h,
                               const unsigned char *basis_bytes,
                               const unsigned char *h_bytes, int alg);
int ansa2_free_master_key(void *ctx);

int ansa2_extract_by_id(unsigned char *t_bytes, const ANSA2_MAT_32 *basis,
                        const ANSA2_POLY_32 *h, const unsigned char *id,
                        const unsigned int id_len);
int ansa2_extract_by_id_prec(unsigned char *t_bytes,
                             const void *ctx,
                             const unsigned char *id,
                             const unsigned int id_len);

#endif
