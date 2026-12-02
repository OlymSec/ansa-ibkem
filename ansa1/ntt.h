/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * NTT                            *
 * ****************************** */

#ifndef _NTT_H
#define _NTT_H

#include "poly.h"

int32_t ansa1_ntt_domain_mul_coeff(int32_t a, int32_t b);
int32_t ansa1_ntt_domain_div_coeff(int32_t num, int32_t den);
void ansa1_ntt(ANSA1_POLY_32 *a);
void ansa1_ntt_nonneg(ANSA1_POLY_32 *a);
void ansa1_ntt_montgomery_preconverted(ANSA1_POLY_32 *a);
void ansa1_intt(ANSA1_POLY_32 *a);
void ansa1_intt_dual(ANSA1_POLY_32 *a, ANSA1_POLY_32 *b);
void ansa1_ntt_mul_intt(ANSA1_POLY_32 *out, const ANSA1_POLY_32 *lhs,
                        const ANSA1_POLY_32 *rhs);
void ansa1_ntt_mul_intt_dual(ANSA1_POLY_32 *out0,
                             const ANSA1_POLY_32 *lhs0,
                             const ANSA1_POLY_32 *rhs0,
                             ANSA1_POLY_32 *out1,
                             const ANSA1_POLY_32 *lhs1,
                             const ANSA1_POLY_32 *rhs1);

#endif
