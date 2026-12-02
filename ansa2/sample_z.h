/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Integer samplers               *
 * ****************************** */

#ifndef _SAMPLE_Z_H
#define _SAMPLE_Z_H

#include "poly.h"
#include <stdint.h>

int64_t ansa2_sample_z(const double center, const double sigma);
int64_t ansa2_sample_z0_fast(const double sigma);
void ansa2_sample_e(ANSA2_POLY_32 *out);
void ansa2_sample_0z(ANSA2_POLY_32 *sample);

#endif
