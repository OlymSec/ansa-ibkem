#ifndef ANSA2_ANTRAG_INTERNAL_H
#define ANSA2_ANTRAG_INTERNAL_H

#include <stdint.h>
#include <stddef.h>

int ansa2_antrag_solve_ntru(int32_t *F_out, int32_t *G_out, const int32_t *f,
                             const int32_t *g, uint8_t *tmp);
#include "fastrandombytes.h"
#define ansa2_antrag_rng_seed		ansa2_fastrandombytes_setseed
#define ansa2_antrag_rng_reset 		ansa2_fastrandombytes_reset
#define ansa2_antrag_randombytes	ansa2_fastrandombytes

#endif
