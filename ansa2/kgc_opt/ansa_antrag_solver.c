#include "fft.h"
#include "ansa_antrag_internal.h"
#include "poly.h"

#include <limits.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include <gmp.h>
#include <mpc.h>
#include <mpfr.h>

#if ANSA2_Q != 8380417LL
#error "ansa2_antrag_solve_ntru currently supports only ANSA2_Q == 8380417"
#endif

#if ANSA2_N != 2048
#error "kgc_opt RNS multiplication currently supports ANSA2_N == 2048"
#endif

#define ANSA2_OPT_RNS_MAX_MODULI 16
#define ANSA2_OPT_RNS_M (2U * ANSA2_N)

typedef struct {
  uint32_t q;
  uint32_t m_inv_q;
  uint32_t r2;
  uint32_t m1;
  uint32_t root;
  uint32_t inv2;
} ansa2_opt_rns_modulus;

typedef struct {
  uint32_t *coefs;
  uint64_t deg;
  uint32_t mod_cnt;
} ansa2_opt_rns_poly;

static const ansa2_opt_rns_modulus ansa2_opt_rns_moduli[ANSA2_OPT_RNS_MAX_MODULI] = {
    {2147389441u, 1862176767u, 1141604340u, 1u, 1348434586u, 94207u},
    {2147377153u, 3690881023u, 269819887u, 2147202399u, 256662905u, 106495u},
    {2147352577u, 2147352575u, 3145700u, 1510789289u, 1497495388u, 131071u},
    {2147295233u, 1006444543u, 279363522u, 1602974112u, 1690783082u, 188415u},
    {2147217409u, 4277923839u, 100122496u, 1741280272u, 1424658538u, 266239u},
    {2147205121u, 1878769663u, 1111621492u, 1947281200u, 900560131u, 278527u},
    {2147196929u, 1543217151u, 310009707u, 83955659u, 2109652961u, 286719u},
    {2147082241u, 4227457023u, 385646296u, 2071053379u, 2138423082u, 401407u},
    {2147074049u, 1878638591u, 1198259916u, 74258207u, 1281182467u, 409599u},
    {2146988033u, 1324904447u, 1363381819u, 1007268244u, 1093831181u, 495615u},
    {2146963457u, 2130186239u, 325123596u, 1398771044u, 2039339639u, 520191u},
    {2146959361u, 2146959359u, 264240644u, 1799741913u, 243459085u, 524287u},
    {2146938881u, 1727508479u, 1974074844u, 1368154371u, 1002004751u, 544767u},
    {2146885633u, 1006034943u, 661929322u, 1721261728u, 731355094u, 598015u},
    {2146775041u, 2532651007u, 1260858461u, 218628721u, 1952606054u, 708607u},
    {2146738177u, 469016575u, 1034034169u, 1287548317u, 2089309058u, 745471u},
};

static uint32_t ansa2_opt_mq_montymul(const uint32_t x, const uint32_t y,
                                       const uint32_t qi) {
  const uint64_t q = ansa2_opt_rns_moduli[qi].q;
  uint64_t z = (uint64_t)x * (uint64_t)y;

  z += ((z * ansa2_opt_rns_moduli[qi].m_inv_q) & 0xFFFFFFFFu) * q;
  z >>= 32;
  z -= q;
  z += q & -(z >> 63);
  return (uint32_t)z;
}

static uint32_t ansa2_opt_to_monty(const uint32_t x, const uint32_t qi) {
  return ansa2_opt_mq_montymul(x, ansa2_opt_rns_moduli[qi].r2, qi);
}

static uint32_t ansa2_opt_from_monty(const uint32_t x, const uint32_t qi) {
  return ansa2_opt_mq_montymul(x, 1u, qi);
}

static uint32_t ansa2_opt_mq_add(const uint32_t x, const uint32_t y,
                                  const uint32_t qi) {
  const uint64_t q = ansa2_opt_rns_moduli[qi].q;
  uint64_t d = (uint64_t)x + (uint64_t)y - q;

  d += q & -(d >> 63);
  return (uint32_t)d;
}

static uint32_t ansa2_opt_mq_sub(const uint32_t x, const uint32_t y,
                                  const uint32_t qi) {
  uint64_t d = (uint64_t)x - (uint64_t)y;

  d += ansa2_opt_rns_moduli[qi].q & -(d >> 63);
  return (uint32_t)d;
}

static uint32_t ansa2_opt_bitrev11(uint32_t x) {
  x = ((x & 0x55555555u) << 1) | ((x >> 1) & 0x55555555u);
  x = ((x & 0x33333333u) << 2) | ((x >> 2) & 0x33333333u);
  x = ((x & 0x0F0F0F0Fu) << 4) | ((x >> 4) & 0x0F0F0F0Fu);
  x = ((x & 0x00FF00FFu) << 8) | ((x >> 8) & 0x00FF00FFu);
  x = (x << 16) | (x >> 16);
  return x >> 21;
}

static uint32_t ansa2_opt_root_idx(const uint32_t k) {
  return 2u * ansa2_opt_bitrev11(k) + 1u;
}

static size_t ansa2_opt_poly_z_bits(const ANSA2_POLY_Z *a,
                                     const uint64_t n) {
  size_t max = 0;

  for (uint64_t i = 0; i < n; i++) {
    const size_t bits = mpz_sizeinbase(a->poly[i], 2);
    if (bits > max) {
      max = bits;
    }
  }
  return max;
}

static void ansa2_opt_rns_from_mpz(const uint32_t mod_cnt, uint32_t *out,
                                    const mpz_t x) {
  for (uint32_t qi = 0; qi < mod_cnt; qi++) {
    const uint32_t r = mpz_fdiv_ui(x, ansa2_opt_rns_moduli[qi].q);
    out[qi] = ansa2_opt_to_monty(r, qi);
  }
}

static void ansa2_opt_rns_to_mpz(const uint64_t cnt, mpz_t *out,
                                  const uint32_t mod_cnt,
                                  const uint32_t *in) {
  mpz_t n1;
  mpz_t half_n1;

  mpz_init_set_ui(n1, ansa2_opt_rns_moduli[0].q);
  mpz_init(half_n1);
  for (uint64_t i = 0; i < cnt; i++) {
    mpz_set_ui(out[i], ansa2_opt_from_monty(in[i * mod_cnt], 0));
  }

  for (uint32_t qi = 1; qi < mod_cnt; qi++) {
    const uint32_t n2 = ansa2_opt_rns_moduli[qi].q;
    const uint32_t m1 = ansa2_opt_rns_moduli[qi].m1;

    for (uint64_t i = 0; i < cnt; i++) {
      const uint32_t a2 = in[i * mod_cnt + qi];
      const uint32_t a1_mod_n2 =
          ansa2_opt_to_monty(mpz_fdiv_ui(out[i], n2), qi);
      const uint32_t x =
          ansa2_opt_mq_montymul(m1, ansa2_opt_mq_sub(a2, a1_mod_n2, qi), qi);

      mpz_addmul_ui(out[i], n1, x);
    }
    mpz_mul_ui(n1, n1, n2);
  }

  mpz_fdiv_q_2exp(half_n1, n1, 1);
  for (uint64_t i = 0; i < cnt; i++) {
    mpz_fdiv_r(out[i], out[i], n1);
    if (mpz_cmp(out[i], half_n1) >= 0) {
      mpz_sub(out[i], out[i], n1);
    }
  }

  mpz_clear(half_n1);
  mpz_clear(n1);
}

static void ansa2_opt_rns_mul(const uint32_t mod_cnt, uint32_t *out,
                               const uint32_t *a, const uint32_t *b) {
  for (uint32_t qi = 0; qi < mod_cnt; qi++) {
    out[qi] = ansa2_opt_mq_montymul(a[qi], b[qi], qi);
  }
}

static void ansa2_opt_rns_root_pow(const uint32_t mod_cnt, uint32_t *out,
                                    uint32_t pow, uint32_t *tmp) {
  for (uint32_t qi = 0; qi < mod_cnt; qi++) {
    tmp[qi] = ansa2_opt_to_monty(1u, qi);
    out[qi] = ansa2_opt_rns_moduli[qi].root;
  }
  if (pow == 0) {
    for (uint32_t qi = 0; qi < mod_cnt; qi++) {
      out[qi] = tmp[qi];
    }
    return;
  }
  while (pow > 1) {
    if (pow & 1u) {
      ansa2_opt_rns_mul(mod_cnt, tmp, tmp, out);
    }
    ansa2_opt_rns_mul(mod_cnt, out, out, out);
    pow >>= 1;
  }
  ansa2_opt_rns_mul(mod_cnt, out, out, tmp);
}

static int ansa2_opt_rnspoly_from_z(ansa2_opt_rns_poly *out,
                                     const ANSA2_POLY_Z *in,
                                     const uint64_t n,
                                     const uint32_t mod_cnt) {
  out->deg = n;
  out->mod_cnt = mod_cnt;
  out->coefs = malloc(sizeof(uint32_t) * n * mod_cnt);
  if (out->coefs == NULL) {
    return 1;
  }

  for (uint64_t i = 0; i < n; i++) {
    ansa2_opt_rns_from_mpz(mod_cnt, out->coefs + i * mod_cnt, in->poly[i]);
  }
  return 0;
}

static void ansa2_opt_rnspoly_clear(ansa2_opt_rns_poly *p) {
  free(p->coefs);
  p->coefs = NULL;
  p->deg = 0;
  p->mod_cnt = 0;
}

static void ansa2_opt_rnspoly_to_z(ANSA2_POLY_Z *out,
                                    const ansa2_opt_rns_poly *in) {
  ansa2_opt_rns_to_mpz(in->deg, out->poly, in->mod_cnt, in->coefs);
}

static void ansa2_opt_rns_ntt(ansa2_opt_rns_poly *p,
                               uint32_t *scratch) {
  const uint32_t mod_cnt = p->mod_cnt;
  const uint64_t max_d = p->deg;
  const uint64_t l = ANSA2_N / max_d;
  uint64_t d = 1;
  uint64_t s = max_d;
  uint32_t *w = scratch;
  uint32_t *tmp1 = scratch + mod_cnt;
  uint32_t *tmp2 = scratch + 2u * mod_cnt;

  while (d < max_d) {
    d <<= 1;
    s >>= 1;
    for (uint64_t i = 0; i * 2 < d; i++) {
      const uint32_t pow =
          (uint32_t)((ansa2_opt_root_idx((uint32_t)(i * s * 2u * l)) * s * l) %
                     ANSA2_OPT_RNS_M);

      ansa2_opt_rns_root_pow(mod_cnt, w, pow, tmp1);
      for (uint64_t o = 0; o < s; o++) {
        const uint64_t k = o + 2u * s * i;
        uint32_t *pa = p->coefs + k * mod_cnt;
        uint32_t *pb = p->coefs + (k + s) * mod_cnt;

        ansa2_opt_rns_mul(mod_cnt, tmp1, pb, w);
        for (uint32_t qi = 0; qi < mod_cnt; qi++) {
          tmp2[qi] = pa[qi];
          pb[qi] = ansa2_opt_mq_sub(tmp2[qi], tmp1[qi], qi);
          pa[qi] = ansa2_opt_mq_add(tmp2[qi], tmp1[qi], qi);
        }
      }
    }
  }
}

static void ansa2_opt_rns_intt(ansa2_opt_rns_poly *p,
                                uint32_t *scratch) {
  const uint32_t mod_cnt = p->mod_cnt;
  const uint64_t max_d = p->deg;
  const uint64_t l = ANSA2_N / max_d;
  uint64_t d = max_d;
  uint64_t s = 1;
  uint32_t *inv_w = scratch;
  uint32_t *tmp1 = scratch + mod_cnt;
  uint32_t *tmp2 = scratch + 2u * mod_cnt;

  while (d > 1) {
    for (uint64_t i = 0; i * 2 < d; i++) {
      const uint32_t pow =
          (uint32_t)((ansa2_opt_root_idx((uint32_t)(i * s * 2u * l)) * s * l) %
                     ANSA2_OPT_RNS_M);
      const uint32_t inv_pow = (ANSA2_OPT_RNS_M - pow) % ANSA2_OPT_RNS_M;

      ansa2_opt_rns_root_pow(mod_cnt, inv_w, inv_pow, tmp1);
      for (uint64_t o = 0; o < s; o++) {
        const uint64_t k = o + 2u * s * i;
        uint32_t *pa = p->coefs + k * mod_cnt;
        uint32_t *pb = p->coefs + (k + s) * mod_cnt;

        for (uint32_t qi = 0; qi < mod_cnt; qi++) {
          tmp1[qi] = pa[qi];
          tmp2[qi] = pb[qi];
          pa[qi] = ansa2_opt_mq_add(tmp1[qi], tmp2[qi], qi);
          pb[qi] = ansa2_opt_mq_sub(tmp1[qi], tmp2[qi], qi);
        }
        ansa2_opt_rns_mul(mod_cnt, pb, pb, inv_w);
        for (uint32_t qi = 0; qi < mod_cnt; qi++) {
          pa[qi] = ansa2_opt_mq_montymul(pa[qi], ansa2_opt_rns_moduli[qi].inv2,
                                          qi);
          pb[qi] = ansa2_opt_mq_montymul(pb[qi], ansa2_opt_rns_moduli[qi].inv2,
                                          qi);
        }
      }
    }
    d >>= 1;
    s <<= 1;
  }
}

static void ansa2_opt_rns_elem_mul(ansa2_opt_rns_poly *a,
                                    const ansa2_opt_rns_poly *b) {
  const uint64_t n = a->deg;
  const uint32_t mod_cnt = a->mod_cnt;

  for (uint64_t i = 0; i < n; i++) {
    ansa2_opt_rns_mul(mod_cnt, a->coefs + i * mod_cnt,
                      a->coefs + i * mod_cnt, b->coefs + i * mod_cnt);
  }
}

static int ansa2_antrag_poly_mul_opt_zz(ANSA2_POLY_Z *out,
                                         const ANSA2_POLY_Z *a,
                                         const ANSA2_POLY_Z *b,
                                         const uint64_t n) {
  ansa2_opt_rns_poly ar = {0};
  ansa2_opt_rns_poly br = {0};
  uint32_t *scratch = NULL;
  uint32_t mod_cnt;
  int ret = 0;

  if (n <= 64) {
    return ansa2_poly_mul_zz(out, a, b, n);
  }

  mod_cnt = (uint32_t)((ansa2_opt_poly_z_bits(a, n) +
                        ansa2_opt_poly_z_bits(b, n) + 64u) /
                           30u +
                       2u);
  if (mod_cnt > ANSA2_OPT_RNS_MAX_MODULI) {
    return ansa2_poly_mul_zz(out, a, b, n);
  }

  if (ansa2_opt_rnspoly_from_z(&ar, a, n, mod_cnt) ||
      ansa2_opt_rnspoly_from_z(&br, b, n, mod_cnt)) {
    ret = 1;
    goto cleanup;
  }
  scratch = malloc(sizeof(uint32_t) * mod_cnt * 3u);
  if (scratch == NULL) {
    ret = 1;
    goto cleanup;
  }

  ansa2_opt_rns_ntt(&ar, scratch);
  ansa2_opt_rns_ntt(&br, scratch);
  ansa2_opt_rns_elem_mul(&ar, &br);
  ansa2_opt_rns_intt(&ar, scratch);
  ansa2_opt_rnspoly_to_z(out, &ar);

cleanup:
  free(scratch);
  ansa2_opt_rnspoly_clear(&br);
  ansa2_opt_rnspoly_clear(&ar);
  return ret;
}

static int ansa2_antrag_field_norm(ANSA2_POLY_Z *out, const ANSA2_POLY_Z *a,
                                    const uint64_t n) {
  ANSA2_POLY_Z *a_e = NULL;
  ANSA2_POLY_Z *a_o = NULL;
  ANSA2_POLY_Z *tmp = NULL;
  uint64_t i;
  int ret = 0;

  a_e = malloc(sizeof(*a_e));
  if (!a_e) {
    return 1;
  }
  memset(a_e, 0, sizeof(*a_e));
  a_o = malloc(sizeof(*a_o));
  if (!a_o) {
    ansa_safe_free(a_e, sizeof(*a_e));
    return 1;
  }
  memset(a_o, 0, sizeof(*a_o));
  tmp = malloc(sizeof(*tmp));
  if (!tmp) {
    ansa_safe_free(a_o, sizeof(*a_o));
    ansa_safe_free(a_e, sizeof(*a_e));
    return 1;
  }
  memset(tmp, 0, sizeof(*tmp));

  ansa2_poly_z_init(a_e, n);
  ansa2_poly_z_init(a_o, n);
  ansa2_poly_z_init(tmp, n);

  for (i = 0; i < n; i++) {
    mpz_set(a_e->poly[i], a->poly[i << 1]);
    mpz_set(a_o->poly[i], a->poly[(i << 1) + 1]);
  }

  if (ansa2_antrag_poly_mul_opt_zz(out, a_e, a_e, n) ||
      ansa2_antrag_poly_mul_opt_zz(tmp, a_o, a_o, n)) {
    ret = 1;
    goto cleanup;
  }

  mpz_add(out->poly[0], out->poly[0], tmp->poly[n - 1]);
  for (i = 1; i < n; i++) {
    mpz_sub(out->poly[i], out->poly[i], tmp->poly[i - 1]);
  }

cleanup:
  ansa2_poly_z_clear(tmp, n);
  ansa2_poly_z_clear(a_o, n);
  ansa2_poly_z_clear(a_e, n);
  ansa_safe_free(tmp, sizeof(*tmp));
  ansa_safe_free(a_o, sizeof(*a_o));
  ansa_safe_free(a_e, sizeof(*a_e));
  return ret;
}

static int ansa2_antrag_lift(ANSA2_POLY_Z *out, const ANSA2_POLY_Z *g,
                              const ANSA2_POLY_Z *F_prime,
                              const uint64_t n) {
  ANSA2_POLY_Z *gx = NULL;
  ANSA2_POLY_Z *F_prime_x2 = NULL;
  uint64_t i;
  int ret = 0;

  gx = malloc(sizeof(*gx));
  if (!gx) {
    return 1;
  }
  memset(gx, 0, sizeof(*gx));
  F_prime_x2 = malloc(sizeof(*F_prime_x2));
  if (!F_prime_x2) {
    ansa_safe_free(gx, sizeof(*gx));
    return 1;
  }
  memset(F_prime_x2, 0, sizeof(*F_prime_x2));

  ansa2_poly_z_init(gx, n);
  ansa2_poly_z_init(F_prime_x2, n);

  for (i = 0; i < n; i += 2) {
    mpz_set(gx->poly[i], g->poly[i]);
    mpz_neg(gx->poly[i + 1], g->poly[i + 1]);
  }

  for (i = 0; i < (n >> 1); i++) {
    mpz_set(F_prime_x2->poly[i << 1], F_prime->poly[i]);
  }

  if (ansa2_antrag_poly_mul_opt_zz(out, gx, F_prime_x2, n)) {
    ret = 1;
  }

  ansa2_poly_z_clear(F_prime_x2, n);
  ansa2_poly_z_clear(gx, n);
  ansa_safe_free(F_prime_x2, sizeof(*F_prime_x2));
  ansa_safe_free(gx, sizeof(*gx));
  return ret;
}

static int ansa2_antrag_reduce_k(ANSA2_POLY_Z *F_red,
                                  ANSA2_POLY_Z *G_red,
                                  const ANSA2_POLY_Z *f,
                                  const ANSA2_POLY_Z *g,
                                  const ANSA2_POLY_Z *F,
                                  const ANSA2_POLY_Z *G, const uint64_t n) {
  ANSA2_POLY_FFT_HIGH *f_hi = NULL;
  ANSA2_POLY_FFT_HIGH *g_hi = NULL;
  ANSA2_POLY_FFT_HIGH *F_hi = NULL;
  ANSA2_POLY_FFT_HIGH *G_hi = NULL;
  ANSA2_POLY_FFT_HIGH *k_denom = NULL;
  ANSA2_POLY_FFT_HIGH *k_fft = NULL;
  ANSA2_POLY_FFT_HIGH *f_hi_adj = NULL;
  ANSA2_POLY_FFT_HIGH *g_hi_adj = NULL;
  ANSA2_POLY_Z *k_poly = NULL;
  ANSA2_POLY_Z *fk = NULL;
  ANSA2_POLY_Z *gk = NULL;
  ANSA2_POLY_Z *F_new = NULL;
  ANSA2_POLY_Z *G_new = NULL;
  mpfr_t k_round;
  mpz_t norm_old;
  mpz_t norm_new;
  uint64_t i;
  int ret = 0;
  int norm_init = 0;
  int k_round_init = 0;
  int f_hi_init = 0;
  int g_hi_init = 0;
  int f_hi_adj_init = 0;
  int g_hi_adj_init = 0;
  int k_denom_init = 0;
  int k_fft_init = 0;
  int F_hi_init = 0;
  int G_hi_init = 0;
  int k_poly_init = 0;
  int fk_init = 0;
  int gk_init = 0;
  int F_new_init = 0;
  int G_new_init = 0;

  f_hi = malloc(sizeof(*f_hi));
  g_hi = malloc(sizeof(*g_hi));
  F_hi = malloc(sizeof(*F_hi));
  G_hi = malloc(sizeof(*G_hi));
  k_denom = malloc(sizeof(*k_denom));
  k_fft = malloc(sizeof(*k_fft));
  f_hi_adj = malloc(sizeof(*f_hi_adj));
  g_hi_adj = malloc(sizeof(*g_hi_adj));
  k_poly = malloc(sizeof(*k_poly));
  fk = malloc(sizeof(*fk));
  gk = malloc(sizeof(*gk));
  F_new = malloc(sizeof(*F_new));
  G_new = malloc(sizeof(*G_new));
  if (!f_hi || !g_hi || !F_hi || !G_hi || !k_denom || !k_fft || !f_hi_adj ||
      !g_hi_adj || !k_poly || !fk || !gk || !F_new || !G_new) {
    ret = 1;
    goto cleanup;
  }

  ansa2_poly_fft_init_high(f_hi, n);
  f_hi_init = 1;
  ansa2_poly_fft_init_high(g_hi, n);
  g_hi_init = 1;
  ansa2_poly_fft_init_high(f_hi_adj, n);
  f_hi_adj_init = 1;
  ansa2_poly_fft_init_high(g_hi_adj, n);
  g_hi_adj_init = 1;
  ansa2_poly_fft_init_high(k_denom, n);
  k_denom_init = 1;
  ansa2_poly_fft_init_high(k_fft, n);
  k_fft_init = 1;
  ansa2_poly_fft_init_high(F_hi, n);
  F_hi_init = 1;
  ansa2_poly_fft_init_high(G_hi, n);
  G_hi_init = 1;

  mpz_inits(norm_old, norm_new, NULL);
  norm_init = 1;

  for (i = 0; i < n; i++) {
    mpc_set_z(f_hi->poly[i], f->poly[i], MPC_RNDNN);
    mpc_set_z(g_hi->poly[i], g->poly[i], MPC_RNDNN);
  }
  ansa2_fft_reduce_k(f_hi, n);
  ansa2_fft_reduce_k(g_hi, n);

  for (i = 0; i < n; i++) {
    mpc_conj(f_hi_adj->poly[i], f_hi->poly[i], MPC_RNDNN);
    mpc_conj(g_hi_adj->poly[i], g_hi->poly[i], MPC_RNDNN);
    mpc_mul(k_denom->poly[i], f_hi->poly[i], f_hi_adj->poly[i], MPC_RNDNN);
    mpc_fma(k_denom->poly[i], g_hi->poly[i], g_hi_adj->poly[i],
            k_denom->poly[i], MPC_RNDNN);
  }

  for (i = 0; i < n; i++) {
    mpz_set(F_red->poly[i], F->poly[i]);
    mpz_set(G_red->poly[i], G->poly[i]);
    mpz_addmul(norm_old, F_red->poly[i], F_red->poly[i]);
    mpz_addmul(norm_old, G_red->poly[i], G_red->poly[i]);
  }

  mpfr_init2(k_round, ANSA2_REDUCE_K_PREC);
  k_round_init = 1;
  ansa2_poly_z_init(k_poly, n);
  k_poly_init = 1;
  ansa2_poly_z_init(fk, n);
  fk_init = 1;
  ansa2_poly_z_init(gk, n);
  gk_init = 1;
  ansa2_poly_z_init(F_new, n);
  F_new_init = 1;
  ansa2_poly_z_init(G_new, n);
  G_new_init = 1;

  while (1) {
    for (i = 0; i < n; i++) {
      mpc_set_z(F_hi->poly[i], F_red->poly[i], MPC_RNDNN);
      mpc_set_z(G_hi->poly[i], G_red->poly[i], MPC_RNDNN);
    }

    ansa2_fft_reduce_k(F_hi, n);
    ansa2_fft_reduce_k(G_hi, n);

    for (i = 0; i < n; i++) {
      mpc_mul(k_fft->poly[i], F_hi->poly[i], f_hi_adj->poly[i], MPC_RNDNN);
      mpc_fma(k_fft->poly[i], G_hi->poly[i], g_hi_adj->poly[i],
              k_fft->poly[i], MPC_RNDNN);
      mpc_div(k_fft->poly[i], k_fft->poly[i], k_denom->poly[i], MPC_RNDNN);
    }

    ansa2_ifft_reduce_k(k_fft, n);

    for (i = 0; i < n; i++) {
      mpfr_round(k_round, mpc_realref(k_fft->poly[i]));
      mpfr_get_z(k_poly->poly[i], k_round, MPFR_RNDN);
    }

    if (ansa2_antrag_poly_mul_opt_zz(fk, f, k_poly, n) ||
        ansa2_antrag_poly_mul_opt_zz(gk, g, k_poly, n)) {
      ret = 1;
      goto cleanup;
    }

    for (i = 0; i < n; i++) {
      mpz_sub(F_new->poly[i], F_red->poly[i], fk->poly[i]);
      mpz_sub(G_new->poly[i], G_red->poly[i], gk->poly[i]);
      mpz_addmul(norm_new, F_new->poly[i], F_new->poly[i]);
      mpz_addmul(norm_new, G_new->poly[i], G_new->poly[i]);
    }

    if (mpz_cmp(norm_old, norm_new) <= 0) {
      break;
    }

    for (i = 0; i < n; i++) {
      mpz_set(F_red->poly[i], F_new->poly[i]);
      mpz_set(G_red->poly[i], G_new->poly[i]);
    }
    mpz_set(norm_old, norm_new);
    mpz_set_ui(norm_new, 0);
  }

cleanup:
  if (f_hi_init) {
    ansa2_poly_fft_clear_high(f_hi, n);
  }
  if (g_hi_init) {
    ansa2_poly_fft_clear_high(g_hi, n);
  }
  if (f_hi_adj_init) {
    ansa2_poly_fft_clear_high(f_hi_adj, n);
  }
  if (g_hi_adj_init) {
    ansa2_poly_fft_clear_high(g_hi_adj, n);
  }
  if (k_denom_init) {
    ansa2_poly_fft_clear_high(k_denom, n);
  }
  if (k_fft_init) {
    ansa2_poly_fft_clear_high(k_fft, n);
  }
  if (F_hi_init) {
    ansa2_poly_fft_clear_high(F_hi, n);
  }
  if (G_hi_init) {
    ansa2_poly_fft_clear_high(G_hi, n);
  }
  if (k_round_init) {
    mpfr_clear(k_round);
  }
  if (k_poly_init) {
    ansa2_poly_z_clear(k_poly, n);
  }
  if (fk_init) {
    ansa2_poly_z_clear(fk, n);
  }
  if (gk_init) {
    ansa2_poly_z_clear(gk, n);
  }
  if (F_new_init) {
    ansa2_poly_z_clear(F_new, n);
  }
  if (G_new_init) {
    ansa2_poly_z_clear(G_new, n);
  }
  if (norm_init) {
    mpz_clears(norm_old, norm_new, NULL);
  }

  ansa_safe_free(G_new, sizeof(*G_new));
  ansa_safe_free(F_new, sizeof(*F_new));
  ansa_safe_free(gk, sizeof(*gk));
  ansa_safe_free(fk, sizeof(*fk));
  ansa_safe_free(k_poly, sizeof(*k_poly));
  ansa_safe_free(g_hi_adj, sizeof(*g_hi_adj));
  ansa_safe_free(f_hi_adj, sizeof(*f_hi_adj));
  ansa_safe_free(k_fft, sizeof(*k_fft));
  ansa_safe_free(k_denom, sizeof(*k_denom));
  ansa_safe_free(G_hi, sizeof(*G_hi));
  ansa_safe_free(F_hi, sizeof(*F_hi));
  ansa_safe_free(g_hi, sizeof(*g_hi));
  ansa_safe_free(f_hi, sizeof(*f_hi));
  return ret;
}

static int64_t ansa2_antrag_tower_solver(ANSA2_POLY_Z *F, ANSA2_POLY_Z *G,
                                          const ANSA2_POLY_Z *f,
                                          const ANSA2_POLY_Z *g,
                                          const uint64_t n) {
  mpz_t d;
  mpz_t u;
  mpz_t v;
  ANSA2_POLY_Z *F_prime = NULL;
  ANSA2_POLY_Z *G_prime = NULL;
  ANSA2_POLY_Z *F_unred = NULL;
  ANSA2_POLY_Z *G_unred = NULL;
  ANSA2_POLY_Z *f_prime = NULL;
  ANSA2_POLY_Z *g_prime = NULL;
  const uint64_t n2 = n >> 1;
  int64_t ret;

  if (n == 1) {
    mpz_inits(d, u, v, NULL);
    mpz_gcdext(d, u, v, f->poly[0], g->poly[0]);
    if (mpz_cmp_ui(d, 1)) {
      ret = 2;
    } else {
      mpz_mul_si(F->poly[0], v, -ANSA2_Q);
      mpz_mul_ui(G->poly[0], u, ANSA2_Q);
      ret = 0;
    }
    mpz_clears(d, u, v, NULL);
    return ret;
  }

  F_prime = malloc(sizeof(*F_prime));
  G_prime = malloc(sizeof(*G_prime));
  F_unred = malloc(sizeof(*F_unred));
  G_unred = malloc(sizeof(*G_unred));
  f_prime = malloc(sizeof(*f_prime));
  g_prime = malloc(sizeof(*g_prime));
  if (!F_prime || !G_prime || !F_unred || !G_unred || !f_prime || !g_prime) {
    ansa_safe_free(g_prime, sizeof(*g_prime));
    ansa_safe_free(f_prime, sizeof(*f_prime));
    ansa_safe_free(G_unred, sizeof(*G_unred));
    ansa_safe_free(F_unred, sizeof(*F_unred));
    ansa_safe_free(G_prime, sizeof(*G_prime));
    ansa_safe_free(F_prime, sizeof(*F_prime));
    return 1;
  }
  memset(F_prime, 0, sizeof(*F_prime));
  memset(G_prime, 0, sizeof(*G_prime));
  memset(F_unred, 0, sizeof(*F_unred));
  memset(G_unred, 0, sizeof(*G_unred));
  memset(f_prime, 0, sizeof(*f_prime));
  memset(g_prime, 0, sizeof(*g_prime));

  ansa2_poly_z_init(F_prime, n2);
  ansa2_poly_z_init(G_prime, n2);
  ansa2_poly_z_init(F_unred, n);
  ansa2_poly_z_init(G_unred, n);
  ansa2_poly_z_init(f_prime, n2);
  ansa2_poly_z_init(g_prime, n2);

  if (ansa2_antrag_field_norm(f_prime, f, n2) ||
      ansa2_antrag_field_norm(g_prime, g, n2)) {
    ret = 1;
    goto cleanup;
  }

  ret = ansa2_antrag_tower_solver(F_prime, G_prime, f_prime, g_prime, n2);
  if (!ret) {
    if (ansa2_antrag_lift(F_unred, g, F_prime, n) ||
        ansa2_antrag_lift(G_unred, f, G_prime, n) ||
        ansa2_antrag_reduce_k(F, G, f, g, F_unred, G_unred, n)) {
      ret = 1;
    }
  }

cleanup:
  ansa2_poly_z_clear(g_prime, n2);
  ansa2_poly_z_clear(f_prime, n2);
  ansa2_poly_z_clear(G_unred, n);
  ansa2_poly_z_clear(F_unred, n);
  ansa2_poly_z_clear(G_prime, n2);
  ansa2_poly_z_clear(F_prime, n2);
  ansa_safe_free(g_prime, sizeof(*g_prime));
  ansa_safe_free(f_prime, sizeof(*f_prime));
  ansa_safe_free(G_unred, sizeof(*G_unred));
  ansa_safe_free(F_unred, sizeof(*F_unred));
  ansa_safe_free(G_prime, sizeof(*G_prime));
  ansa_safe_free(F_prime, sizeof(*F_prime));
  return ret;
}

int ansa2_antrag_solve_ntru(int32_t *F_out, int32_t *G_out, const int32_t *f,
                             const int32_t *g, uint8_t *tmp) {
  ANSA2_POLY_Z f_z;
  ANSA2_POLY_Z g_z;
  ANSA2_POLY_Z F_z;
  ANSA2_POLY_Z G_z;
  int ret;
  uint64_t i;

  (void)tmp;
  memset(&f_z, 0, sizeof(f_z));
  memset(&g_z, 0, sizeof(g_z));
  memset(&F_z, 0, sizeof(F_z));
  memset(&G_z, 0, sizeof(G_z));

  ansa2_poly_z_init(&f_z, ANSA2_N);
  ansa2_poly_z_init(&g_z, ANSA2_N);
  ansa2_poly_z_init(&F_z, ANSA2_N);
  ansa2_poly_z_init(&G_z, ANSA2_N);

  for (i = 0; i < ANSA2_N; i++) {
    mpz_set_si(f_z.poly[i], f[i]);
    mpz_set_si(g_z.poly[i], g[i]);
  }

  ret = (int)ansa2_antrag_tower_solver(&F_z, &G_z, &f_z, &g_z, ANSA2_N);
  if (ret == 0) {
    for (i = 0; i < ANSA2_N; i++) {
      long F_i;
      long G_i;

      if (!mpz_fits_slong_p(F_z.poly[i]) || !mpz_fits_slong_p(G_z.poly[i])) {
        ret = 1;
        break;
      }
      F_i = mpz_get_si(F_z.poly[i]);
      G_i = mpz_get_si(G_z.poly[i]);
      if (F_i < INT32_MIN || F_i > INT32_MAX || G_i < INT32_MIN ||
          G_i > INT32_MAX) {
        ret = 1;
        break;
      }
      F_out[i] = (int32_t)F_i;
      G_out[i] = (int32_t)G_i;
    }
  }

  ansa2_poly_z_clear(&G_z, ANSA2_N);
  ansa2_poly_z_clear(&F_z, ANSA2_N);
  ansa2_poly_z_clear(&g_z, ANSA2_N);
  ansa2_poly_z_clear(&f_z, ANSA2_N);
  return ret == 0;
}
