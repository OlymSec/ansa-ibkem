#ifndef ANSA2_PARAM_H
#define ANSA2_PARAM_H

#include <stdint.h>

#define ANSA2_N 2048

#define ANSA2_Q 8380417LL /* ML-DSA modulus, q = 1 mod 4096 */

#define ANSA2_L 1

#ifndef ANSA2_MSG_BYTES
#define ANSA2_MSG_BYTES 48U
#endif

#if (ANSA2_MSG_BYTES == 0U) || (ANSA2_MSG_BYTES > 48U)
#error "ANSA2_MSG_BYTES must be in the range 1..48"
#endif

#define ANSA2_TRAPDOOR_IMPL_FALCON 1
#define ANSA2_TRAPDOOR_IMPL_ANTRAG 2

#define ANSA_QS_LOG 48
#define ANSA2_ANTRAG_R 1.29
#define ANSA2_ANTRAG_R_SQUARE 1.6641
#define ANSA2_ANTRAG_SIGMA1 4369.265007591818

#ifndef ANSA2_TRAPDOOR_IMPL
#define ANSA2_TRAPDOOR_IMPL ANSA2_TRAPDOOR_IMPL_ANTRAG
#endif

#if ANSA2_TRAPDOOR_IMPL != ANSA2_TRAPDOOR_IMPL_ANTRAG
#error "ANSA2 production build supports only the ANTRAG trapdoor"
#endif

/*
 Production ANSA-IBKEM2 line from Section 4:
   alpha = 1.17
   sigma0 = alpha * sqrt(q / (2N)) = 52.92229902606368
   QS = 2^48
   R = 1.29
   sigma1 = 4369.265007591818
 */
static const double ansa2_sigma_l[ANSA2_L + 1] = {52.92229902606368,
                                                  ANSA2_ANTRAG_SIGMA1};
/* alpha = 1.17; (sigma0 * sqrt(2N))^2 = alpha^2 * q. */
static const double ansa2_norm_l[ANSA2_L] = {11471952.831299998};

#define ANSA2_REDUCE_K_PREC 384

#endif
