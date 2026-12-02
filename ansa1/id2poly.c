#include "id2poly.h"
#include "ansa_hash.h"

#include <stdlib.h>
#include <string.h>

int ansa1_public_key_hash(unsigned char out[ANSA1_PKH_BYTES],
                          const ANSA1_POLY_32 *h) {
  ANSA1_POLY_32 h_coeff;
  unsigned char h_ser[ANSA1_POLY_32_BYTES + 1U];

  if (out == NULL || h == NULL) {
    return 1;
  }

  memcpy(&h_coeff, h, sizeof(h_coeff));
  ansa1_intt(&h_coeff);
  h_ser[0] = (unsigned char)'H';
  ansa1_decode_poly(h_ser + 1U, &h_coeff);
  SHA3_256(out, h_ser, sizeof(h_ser));
  ansa_clean(&h_coeff, sizeof(h_coeff));
  return 0;
}

static int ansa1_normalize_pkh(unsigned char out[ANSA1_PKH_BYTES],
                               const ANSA1_POLY_32 *h,
                               const unsigned char *pkh) {
  if (out == NULL) {
    return 1;
  }
  if (pkh != NULL) {
    memcpy(out, pkh, ANSA1_PKH_BYTES);
    return 0;
  }
  return ansa1_public_key_hash(out, h);
}

static int ansa1_id2poly_from_pkh(ANSA1_POLY_32 *a,
                                  const unsigned char pkh[ANSA1_PKH_BYTES],
                                  const unsigned char *id,
                                  const unsigned int id_len,
                                  const int usage,
                                  const int ntt) {
  KeccakWidth1600_SpongeInstance shake256_state;
  unsigned char sample[3];
#define SAMPLE_SET_LEN  ((ANSA1_N + ANSA1_N/4)*3)
  unsigned char sample_set[SAMPLE_SET_LEN];
  unsigned char tag = (unsigned char)'I';
  uint32_t v;
  int i = 0, j = 0;

  if (a == NULL || pkh == NULL || id == NULL || usage != ID_USAGE_KEM) {
    return 1;
  }

  KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, &tag, 1U);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, pkh, ANSA1_PKH_BYTES);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, id, id_len);
  KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);

  KeccakWidth1600_SpongeSqueeze(&shake256_state, sample_set, sizeof(sample_set));
  while (i < ANSA1_N && j < SAMPLE_SET_LEN) {
    v = (uint32_t)sample_set[j] | ((uint32_t)sample_set[j+1] << 8) |
        (((uint32_t)sample_set[j+2] & 0x7FU) << 16);
	j += 3;
    if (v >= (uint32_t)ANSA1_Q) {
      continue;
    }
    a->poly[i++] = (int32_t)v;
  }

  while (i < ANSA1_N) {
    KeccakWidth1600_SpongeSqueeze(&shake256_state, sample, sizeof(sample));
    v = (uint32_t)sample[0] | ((uint32_t)sample[1] << 8) |
        (((uint32_t)sample[2] & 0x7FU) << 16);
    if (v >= (uint32_t)ANSA1_Q) {
      continue;
    }
    a->poly[i++] = (int32_t)v;
  }

  if (ntt) {
    ansa1_ntt_nonneg(a);
  }
  return 0;
}

int ansa1_id2poly_ex(ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                     const unsigned char *pkh, const unsigned char *id,
                     const unsigned int id_len, const int usage,
                     const int ntt) {
  unsigned char pkh_buf[ANSA1_PKH_BYTES];

  if (a == NULL || id == NULL) {
    return 1;
  }
  
  if (ansa1_normalize_pkh(pkh_buf, h, pkh) != 0) {
    return 1;
  }
  return ansa1_id2poly_from_pkh(a, pkh_buf, id, id_len, usage, ntt);
}

int ansa1_id2poly(ANSA1_POLY_32 *a, const ANSA1_POLY_32 *h,
                  const unsigned char *pkh, const unsigned char *id,
                  const unsigned int id_len) {
  return ansa1_id2poly_ex(a, h, pkh, id, id_len, ID_USAGE_KEM, 1);
}
