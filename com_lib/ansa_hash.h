#ifndef ANSA_HASH_H
#define ANSA_HASH_H

#ifdef ANSA_HASH_USE_LIGHT_HASH

#include <stddef.h>
#include <stdint.h>

typedef struct {
  uint64_t state[25];
  size_t rate;
  size_t pos;
  int finalized;
} KeccakWidth1600_SpongeInstance;

int KeccakWidth1600_SpongeInitialize(KeccakWidth1600_SpongeInstance *sponge,
                                     unsigned int rate,
                                     unsigned int capacity);
int KeccakWidth1600_SpongeAbsorb(KeccakWidth1600_SpongeInstance *sponge,
                                 const unsigned char *data,
                                 size_t data_len);
int KeccakWidth1600_SpongeAbsorbLastFewBits(
    KeccakWidth1600_SpongeInstance *sponge, unsigned char delimited_data);
int KeccakWidth1600_SpongeSqueeze(KeccakWidth1600_SpongeInstance *sponge,
                                  unsigned char *out, size_t out_len);

int SHA3_256(unsigned char *out, const unsigned char *in, size_t in_len);
int SHA3_512(unsigned char *out, const unsigned char *in, size_t in_len);
int SHAKE256(unsigned char *out, size_t out_len, const unsigned char *in,
             size_t in_len);

#else

#include <libXKCP.a.headers/SimpleFIPS202.h>
#include <libXKCP.a.headers/KeccakSponge.h>

#endif

#endif
