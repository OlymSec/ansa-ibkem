#ifndef ANSA1_ANTRAG_INTERNAL_H
#define ANSA1_ANTRAG_INTERNAL_H

#include <stdint.h>
#include <stddef.h>

int ansa1_antrag_solve_ntru(int32_t *F_out, int32_t *G_out, const int32_t *f,
                             const int32_t *g, uint8_t *tmp);
#include "fastrandombytes.h"
#define ansa1_antrag_rng_seed		ansa1_fastrandombytes_setseed
#define ansa1_antrag_rng_reset 		ansa1_fastrandombytes_reset
#define ansa1_antrag_randombytes	ansa1_fastrandombytes

#endif
