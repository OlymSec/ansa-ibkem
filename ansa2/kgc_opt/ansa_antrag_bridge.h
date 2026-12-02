#ifndef ANSA2_ANTRAG_BRIDGE_H
#define ANSA2_ANTRAG_BRIDGE_H

#include <stdint.h>

#include "mat.h"
#include "poly.h"

#define ANSA2_ANTRAG_EXTRACT_FALLBACK_TO_FALCON 2
#define ANSA2_ANTRAG_EXTRACT_SEED_BYTES 64U

int ansa2_antrag_keygen(ANSA2_MAT_32 *basis, ANSA2_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out);
int ansa2_antrag_extract_ibe_poly(ANSA2_POLY_32 *t, const ANSA2_MAT_32 *basis,
                                   const ANSA2_POLY_32 *a,
                                   const unsigned char seed[ANSA2_ANTRAG_EXTRACT_SEED_BYTES]);
int ansa2_antrag_sampler_selfcheck(void);

int ansa2_antrag_extract_ibe_poly_prec(ANSA2_POLY_32 *t,
								  const void *master_prvkey,
								  const ANSA2_POLY_32 *a,
								  const unsigned char seed[ANSA2_ANTRAG_EXTRACT_SEED_BYTES]);


#endif
