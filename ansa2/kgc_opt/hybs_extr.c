/* ****************************** *
 * Hybrid Extraction Glue         *
 * ****************************** */

#include "kgc_internal.h"

#include "ansa_hash.h"
#include "encode.h"
#include "fastrandombytes.h"
#include "fft.h"
#include "id2poly.h"
#include "ntt.h"
#include "param.h"
#include "poly.h"

#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static void ansa2_basis2hash(
    unsigned char basis_hash[ANSA2_BASIS_HASH_BYTES],
    const ANSA2_MAT_32 *basis) {
  unsigned char basis_bytes[ANSA2_MAT_32_BYTES + 1U];
  uint32_t basis_len;

  basis_bytes[0] = (unsigned char)'B';
  basis_len = ansa2_decode_mat64(basis_bytes + 1U, basis);
  SHA3_512(basis_hash, basis_bytes, basis_len + 1U);
  ansa_clean(basis_bytes, sizeof(basis_bytes));
}

static int ansa2_id2seed_from_basis_hash(
    unsigned char seed[ANSA2_EXTRACT_SEED_BYTES],
    const unsigned char basis_hash[ANSA2_BASIS_HASH_BYTES],
    const unsigned char *id, const unsigned int id_len) {
  KeccakWidth1600_SpongeInstance prf_state;
  unsigned char tag = (unsigned char)'G';

  if (seed == NULL || basis_hash == NULL || (id == NULL && id_len != 0U)) {
    return 1;
  }
  KeccakWidth1600_SpongeInitialize(&prf_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&prf_state, &tag, 1U);
  KeccakWidth1600_SpongeAbsorb(&prf_state, basis_hash, ANSA2_BASIS_HASH_BYTES);
  if (id_len != 0U) {
    KeccakWidth1600_SpongeAbsorb(&prf_state, id, id_len);
  }
  KeccakWidth1600_SpongeAbsorbLastFewBits(&prf_state, 0x1F);
  KeccakWidth1600_SpongeSqueeze(&prf_state, seed, ANSA2_EXTRACT_SEED_BYTES);
  ansa_clean(&prf_state, sizeof(prf_state));
  return 0;
}

static int ansa2_id2seed(unsigned char seed[ANSA2_EXTRACT_SEED_BYTES],
                         const unsigned char *id,
                         const unsigned int id_len,
                         const ANSA2_MAT_32 *basis) {
  unsigned char basis_hash[ANSA2_BASIS_HASH_BYTES];
  int status;

  ansa2_basis2hash(basis_hash, basis);
  status = ansa2_id2seed_from_basis_hash(seed, basis_hash, id, id_len);
  ansa_clean(basis_hash, sizeof(basis_hash));
  return status;
}

int ansa2_hybs_extract(ANSA2_POLY_32 *t, const ANSA2_MAT_32 *basis,
                        const ANSA2_POLY_32 *a, const unsigned char *id,
                        const unsigned int id_len, uint64_t l) {
  unsigned char seed[ANSA2_EXTRACT_SEED_BYTES];
  int status;

  (void)l;

  if (ansa2_id2seed(seed, id, id_len, basis) != 0) {
    ansa_clean(seed, sizeof(seed));
    return 1;
  }

  status = ansa2_antrag_extract_ibe_poly(t, basis, a, seed);

  ansa_clean(seed, sizeof(seed));
  return status;
}

int ansa2_hybs_extract_prec(ANSA2_POLY_32 *t, const void *master_prvkey,
                             const ANSA2_POLY_32 *a, const unsigned char *id,
                             const unsigned int id_len, uint64_t l) {
  unsigned char seed[ANSA2_EXTRACT_SEED_BYTES];
  int status;
  const ansa2_master_prvkey_st *st =
      (const ansa2_master_prvkey_st *)master_prvkey;

  (void)l;

  if (st == NULL || st->alg != ANSA2_TRAPDOOR_IMPL_ANTRAG || !st->valid ||
      st->status != 0) {
    ansa_clean(seed, sizeof(seed));
    return -1;
  }

  if (ansa2_id2seed_from_basis_hash(seed, st->basis_hash, id, id_len) != 0) {
    ansa_clean(seed, sizeof(seed));
    return 1;
  }

  status = ansa2_antrag_extract_ibe_poly_prec(t, master_prvkey, a, seed);

  ansa_clean(seed, sizeof(seed));
  return status;
}
