#ifndef ANSA1_ANTRAG_BRIDGE_H
#define ANSA1_ANTRAG_BRIDGE_H

#include <stdint.h>

#include "mat.h"
#include "poly.h"

#define ANSA1_ANTRAG_EXTRACT_FALLBACK_TO_FALCON 2
#define ANSA1_ANTRAG_EXTRACT_SEED_BYTES 64U

int ansa1_antrag_keygen(ANSA1_MAT_32 *basis, ANSA1_POLY_32 *h,
                         const unsigned char seed[32],
                         uint64_t *attempts_out);
int ansa1_antrag_extract_ibe_poly(ANSA1_POLY_32 *t, const ANSA1_MAT_32 *basis,
                                   const ANSA1_POLY_32 *a,
                                   const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]);
int ansa1_antrag_sampler_selfcheck(void);

int ansa1_antrag_extract_ibe_poly_prec(ANSA1_POLY_32 *t,
								  const void *master_prvkey,
								  const ANSA1_POLY_32 *a,
								  const unsigned char seed[ANSA1_ANTRAG_EXTRACT_SEED_BYTES]);


#endif
