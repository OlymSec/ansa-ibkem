/* ****************************** *
 * IBE Section 4 Self-Check       *
 * ****************************** */

#include "ansa1_ibe_section4.h"

#include "ansa_hash.h"
#include "encode.h"
#include "id2poly.h"
#include "ntt.h"

#include <stdint.h>
#include <stdio.h>
#include <string.h>

static int ansa1_ibe_test_hash_to_rq(ANSA1_POLY_32 *a,
                                     const unsigned char *input,
                                     size_t input_len) {
  KeccakWidth1600_SpongeInstance shake256_state;
  unsigned char sample[3];
  uint32_t v;
  int i = 0;

  if (a == NULL || input == NULL || input_len == 0U) {
    return 1;
  }

  KeccakWidth1600_SpongeInitialize(&shake256_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&shake256_state, input, input_len);
  KeccakWidth1600_SpongeAbsorbLastFewBits(&shake256_state, 0x1F);

  while (i < ANSA1_N) {
    KeccakWidth1600_SpongeSqueeze(&shake256_state, sample, sizeof(sample));
    v = (uint32_t)sample[0] | ((uint32_t)sample[1] << 8) |
        (((uint32_t)sample[2] & 0x7FU) << 16);
    if (v >= (uint32_t)ANSA1_Q) {
      continue;
    }
    a->poly[i++] = (int32_t)v;
  }

  return 0;
}

int ansa1_ibe_section4_selfcheck(void) {
  static const unsigned char id[] = "ansa1-section4-selfcheck";
  unsigned char id_input[1U + ANSA1_PKH_BYTES + sizeof(id) - 1U];
  unsigned char seed[ANSA1_MSG_BYTES];
  unsigned char recovered[ANSA1_MSG_BYTES];
  unsigned char pkh[ANSA1_PKH_BYTES];
  ANSA1_POLY_32 from_id;
  ANSA1_POLY_32 expected;
  ANSA1_POLY_32 h;
  ANSA1_POLY_32 m;
  uint32_t i;

  memset(&h, 0, sizeof(h));
  for (i = 0; i < ANSA1_N; i++) {
    h.poly[i] = (int32_t)((i % 257U) - 128);
  }

  if (ansa1_public_key_hash(pkh, &h) != 0) {
    fprintf(stderr, "Section 4 self-check failed: public_key_hash error\n");
    return 1;
  }
  id_input[0] = 'I';
  memcpy(id_input + 1U, pkh, sizeof(pkh));
  memcpy(id_input + 1U + sizeof(pkh), id, sizeof(id) - 1U);

  if (ansa1_ibe_test_hash_to_rq(&expected, id_input, sizeof(id_input)) != 0) {
    fprintf(stderr, "Section 4 self-check failed: HashToRq error\n");
    return 1;
  }
  ansa1_ntt(&expected);

  if (ansa1_id2poly(&from_id, &h, NULL, id, (unsigned int)(sizeof(id) - 1U)) != 0) {
    fprintf(stderr, "Section 4 self-check failed: ansa1_id2poly error\n");
    return 1;
  }
  if (memcmp(&from_id, &expected, sizeof(expected)) != 0) {
    fprintf(stderr, "Section 4 self-check failed: ansa1_id2poly mismatch\n");
    return 1;
  }

  for (i = 0; i < (uint32_t)sizeof(seed); i++) {
    seed[i] = (unsigned char)(0xA0U + i);
  }

  ansa1_encode_msg_ecc(&m, seed, ANSA1_MSG_BYTES);
  memset(recovered, 0, sizeof(recovered));
  ansa1_decode_msg_ecc(recovered, &m, ANSA1_MSG_BYTES);
  if (memcmp(recovered, seed, sizeof(seed)) != 0) {
    fprintf(stderr, "Section 4 self-check failed: ansa1 BCH_D2 round-trip mismatch\n");
    return 1;
  }

  printf("Section 4 self-check  : PASS\n");
  return 0;
}
