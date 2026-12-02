/* ****************************** *
 * KGC Upper-Layer APIs          *
 * ****************************** */

#include "kgc.h"
#include "kgc_internal.h"
#include "encode.h"
#include "id2poly.h"
#include "ntt.h"
#include "randombytes.h"
#include "red.h"

#include <stdint.h>
#include <string.h>

static int ansa1_basis_public_key_matches(const ANSA1_MAT_32 *basis,
                                           const ANSA1_POLY_32 *h);
static int ansa1_basis_derive_public_key(ANSA1_POLY_32 *derived_h,
                                          const ANSA1_MAT_32 *basis);
static int ansa1_master_prvkey_ctx_valid(const void *ctx);

int ansa1_keygen(unsigned char *basis_bytes, unsigned char *h_bytes,
                  const int alg) {
  ANSA1_MAT_32 basis;
  ANSA1_POLY_32 h;
  unsigned char seed[32];

  if (alg != ANSA1_TRAPDOOR_IMPL_ANTRAG) {
    return -1;
  }

  if (ansa1_randombytes(seed, sizeof(seed)) != 0) {
    return 1;
  }

  {
    uint64_t antrag_attempts = 0;

    if (ansa1_antrag_keygen(&basis, &h, seed, &antrag_attempts)) {
      ansa_clean(seed, sizeof(seed));
      ansa_clean(&basis, sizeof(basis));
      return 1;
    }
  }
  ansa1_decode_mat64(basis_bytes, &basis);
  ansa1_decode_poly(h_bytes, &h);
  ansa_clean(&basis, sizeof(basis));
  ansa_clean(seed, sizeof(seed));
  return 0;
}

void ansa1_load_master_key(ANSA1_MAT_32 *basis, ANSA1_POLY_32 *h,
                           const unsigned char *basis_bytes,
                           const unsigned char *h_bytes) {
  ansa1_encode_mat64(basis, basis_bytes);
  ansa1_encode_poly_nm(h, h_bytes);
}

int ansa1_load_master_key_prec(void **ctx, ANSA1_POLY_32 *h,
                               const unsigned char *basis_bytes,
                               const unsigned char *h_bytes, int alg) {
  ANSA1_MAT_32 basis_chk;
  ANSA1_POLY_32 h_chk;

  if (alg != ANSA1_TRAPDOOR_IMPL_ANTRAG) {
    return -1;
  }
  ansa1_encode_mat64(&basis_chk, basis_bytes);
  ansa1_encode_poly_nm(&h_chk, h_bytes);
  if (!ansa1_basis_public_key_matches(&basis_chk, &h_chk)) {
    ansa_clean(&h_chk, sizeof(h_chk));
    ansa_clean(&basis_chk, sizeof(basis_chk));
    return -1;
  }
  ansa_clean(&h_chk, sizeof(h_chk));
  ansa_clean(&basis_chk, sizeof(basis_chk));
  return ansa1_keyload_antrag_prec(ctx, h, basis_bytes, h_bytes);
}

int ansa1_free_master_key(void *ctx) {
  if (ctx == NULL) {
    return 0;
  }
  ansa1_master_prvkey_free_antrag(ctx);
  return 0;
}

static int ansa1_basis_public_key_matches(const ANSA1_MAT_32 *basis,
                                           const ANSA1_POLY_32 *h) {
  ANSA1_POLY_32 derived_h;
  int match;

  if (basis == NULL || h == NULL) {
    return 0;
  }
  if (ansa1_basis_derive_public_key(&derived_h, basis) != 0) {
    return 0;
  }
  match = (memcmp(&derived_h, h, sizeof(derived_h)) == 0);
  ansa_clean(&derived_h, sizeof(derived_h));
  return match;
}

static int ansa1_master_prvkey_ctx_valid(const void *ctx) {
  const ansa1_master_prvkey_st *st = (const ansa1_master_prvkey_st *)ctx;

  return st != NULL && st->alg == ANSA1_TRAPDOOR_IMPL_ANTRAG && st->valid &&
         st->status == 0;
}

static int ansa1_basis_derive_public_key(ANSA1_POLY_32 *derived_h,
                                          const ANSA1_MAT_32 *basis) {
  ANSA1_POLY_32 f_ntt;
  ANSA1_POLY_32 g_ntt;
  uint32_t i;

  if (basis == NULL || derived_h == NULL) {
    return 1;
  }

  for (i = 0; i < ANSA1_N; i++) {
    g_ntt.poly[i] = basis->mat[0][0].poly[i];
    f_ntt.poly[i] = -basis->mat[0][1].poly[i];
  }
  ansa1_ntt(&g_ntt);
  ansa1_ntt(&f_ntt);
  for (i = 0; i < ANSA1_N; i++) {
    if (f_ntt.poly[i] == 0) {
      ansa_clean(derived_h, sizeof(*derived_h));
      ansa_clean(&g_ntt, sizeof(g_ntt));
      ansa_clean(&f_ntt, sizeof(f_ntt));
      return 1;
    }
    derived_h->poly[i] = ansa1_ntt_domain_div_coeff(g_ntt.poly[i],
                                                     f_ntt.poly[i]);
  }
  ansa_clean(&g_ntt, sizeof(g_ntt));
  ansa_clean(&f_ntt, sizeof(f_ntt));
  return 0;
}

static int ansa1_extract_by_id_internal(unsigned char *t_bytes,
                                         const ANSA1_MAT_32 *basis,
                                         const ANSA1_POLY_32 *h,
                                         const unsigned char *id,
                                         const unsigned int id_len) {
  ANSA1_POLY_32 a;
  ANSA1_POLY_32 t[ANSA1_L];
  int status = 1;

  if (!ansa1_basis_public_key_matches(basis, h)) {
    goto cleanup;
  }

  if (ansa1_id2poly_ex(&a, h, NULL, id, id_len, ID_USAGE_KEM, 0)) {
    goto cleanup;
  }

  if (ansa1_hybs_extract(t, basis, &a, id, id_len, 1) != 0) {
    goto cleanup;
  }

  ansa1_decode_poly_vec(t_bytes, t, ANSA1_L);
  status = 0;

cleanup:
  ansa_clean(t, sizeof(t));
  return status;
}

int ansa1_extract_by_id(unsigned char *t_bytes, const ANSA1_MAT_32 *basis,
                         const ANSA1_POLY_32 *h, const unsigned char *id,
                         const unsigned int id_len) {
  return ansa1_extract_by_id_internal(t_bytes, basis, h, id, id_len);
}

static int ansa1_extract_by_id_prec_internal(unsigned char *t_bytes,
                                             const void *ctx,
                                             const unsigned char *id,
                                             const unsigned int id_len) {
  ANSA1_POLY_32 a;
  ANSA1_POLY_32 t[ANSA1_L];
  int status = 1;
  const ansa1_master_prvkey_st *st;

  if (!ansa1_master_prvkey_ctx_valid(ctx)) {
    goto cleanup;
  }
  st = (const ansa1_master_prvkey_st *)ctx;

  if (ansa1_id2poly_ex(&a, &st->h, st->pkh, id, id_len, ID_USAGE_KEM, 0)) {
    goto cleanup;
  }

  if (ansa1_hybs_extract_prec(t, ctx, &a, id, id_len, 1) != 0) {
    goto cleanup;
  }

  ansa1_decode_poly_vec(t_bytes, t, ANSA1_L);
  status = 0;

cleanup:
  ansa_clean(t, sizeof(t));
  return status;
}

int ansa1_extract_by_id_prec(unsigned char *t_bytes,
                             const void *ctx,
                             const unsigned char *id,
                             const unsigned int id_len) {
  return ansa1_extract_by_id_prec_internal(t_bytes, ctx, id, id_len);
}
