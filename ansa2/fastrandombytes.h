/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * PRG                            *
 * ****************************** */

#ifndef FASTRANDOMBYTES_H
#define FASTRANDOMBYTES_H

void ansa2_fastrandombytes(unsigned char *r, unsigned long long rlen);
void ansa2_fastrandombytes_setseed(const unsigned char *randomness, const int rlen);
void ansa2_fastrandombytes_reset(void);
void ansa2_fastrandombytes_reset();

#endif
