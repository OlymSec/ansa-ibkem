/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * NTT                            *
 * ****************************** */

#ifndef _NTT_H
#define _NTT_H

#include "poly.h"

int32_t ansa2_ntt_domain_mul_coeff(int32_t a, int32_t b);
int32_t ansa2_ntt_domain_div_coeff(int32_t num, int32_t den);
void ansa2_ntt(ANSA2_POLY_32 *a);
void ansa2_ntt_nonneg(ANSA2_POLY_32 *a);
void ansa2_intt(ANSA2_POLY_32 *a);
void ansa2_intt_dual(ANSA2_POLY_32 *a, ANSA2_POLY_32 *b);
void ansa2_ntt_mul_intt(ANSA2_POLY_32 *out, const ANSA2_POLY_32 *lhs,
                        const ANSA2_POLY_32 *rhs);
void ansa2_ntt_mul_intt_dual(ANSA2_POLY_32 *out0,
                             const ANSA2_POLY_32 *lhs0,
                             const ANSA2_POLY_32 *rhs0,
                             ANSA2_POLY_32 *out1,
                             const ANSA2_POLY_32 *lhs1,
                             const ANSA2_POLY_32 *rhs1);

#endif
