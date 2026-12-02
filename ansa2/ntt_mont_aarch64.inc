#if ANSA2_NTT_MONT_AARCH64
#include <arm_neon.h>
#ifndef ANSA2_NTT_MONT_AARCH64_CONVERT
#define ANSA2_NTT_MONT_AARCH64_CONVERT 0
#endif
#ifndef ANSA2_NTT_MONT_AARCH64_NTT_LAYERS
#define ANSA2_NTT_MONT_AARCH64_NTT_LAYERS 0
#endif
#ifndef ANSA2_NTT_MONT_AARCH64_INTT_FIRST
#define ANSA2_NTT_MONT_AARCH64_INTT_FIRST 0
#endif
#ifndef ANSA2_NTT_MONT_AARCH64_INTT_LAYERS
#define ANSA2_NTT_MONT_AARCH64_INTT_LAYERS 0
#endif
#ifndef ANSA2_NTT_MONT_AARCH64_INTT_SCALE
#define ANSA2_NTT_MONT_AARCH64_INTT_SCALE 0
#endif
#ifndef ANSA2_NTT_MONT_AARCH64_MUL_FIRST
#define ANSA2_NTT_MONT_AARCH64_MUL_FIRST 0
#endif
#endif

#if ANSA2_NTT_MONT_AARCH64
static inline int32x4_t ansa2_mont_caddq_vec(int32x4_t a) {
  const int32x4_t q = vdupq_n_s32((int32_t)ANSA2_Q);
  return vaddq_s32(a, vandq_s32(vshrq_n_s32(a, 31), q));
}

static inline int32x4_t ansa2_mont_csubq_vec(int32x4_t a) {
  const int32x4_t q = vdupq_n_s32((int32_t)ANSA2_Q);
  a = vsubq_s32(a, q);
  return vaddq_s32(a, vandq_s32(vshrq_n_s32(a, 31), q));
}

static inline int32x4_t ansa2_mont_add_vec(const int32x4_t a,
                                           const int32x4_t b) {
  return ansa2_mont_csubq_vec(vaddq_s32(a, b));
}

static inline int32x4_t ansa2_mont_sub_vec(const int32x4_t a,
                                           const int32x4_t b) {
  return ansa2_mont_caddq_vec(vsubq_s32(a, b));
}

static inline int32x4_t ansa2_montgomery_reduce_vec(const int64x2_t lo,
                                                    const int64x2_t hi) {
  const int32x4_t q = vdupq_n_s32((int32_t)ANSA2_Q);
  int32x4_t t = vcombine_s32(vmovn_s64(lo), vmovn_s64(hi));
  int64x2_t rlo, rhi;

  t = vmulq_n_s32(t, (int32_t)ANSA2_MONT_QINV);
  rlo = vsubq_s64(lo, vmull_s32(vget_low_s32(t), vget_low_s32(q)));
  rhi = vsubq_s64(hi, vmull_s32(vget_high_s32(t), vget_high_s32(q)));
  rlo = vshrq_n_s64(rlo, 32);
  rhi = vshrq_n_s64(rhi, 32);
  return ansa2_mont_caddq_vec(vcombine_s32(vmovn_s64(rlo), vmovn_s64(rhi)));
}

static inline int32x4_t ansa2_mont_mul_vec(const int32x4_t a,
                                           const int32x4_t b) {
  const int64x2_t lo = vmull_s32(vget_low_s32(a), vget_low_s32(b));
  const int64x2_t hi = vmull_s32(vget_high_s32(a), vget_high_s32(b));
  return ansa2_montgomery_reduce_vec(lo, hi);
}

static inline int32x4_t ansa2_mont_mul_vec_n(const int32x4_t a,
                                             const int32_t b) {
  const int64x2_t lo = vmull_n_s32(vget_low_s32(a), b);
  const int64x2_t hi = vmull_n_s32(vget_high_s32(a), b);
  return ansa2_montgomery_reduce_vec(lo, hi);
}

static inline int32x4_t ansa2_mont_to_mont_vec(const int32x4_t a) {
  return ansa2_mont_mul_vec_n(a, (int32_t)ANSA2_MONT_R2);
}

#if ANSA2_NTT_MONT_AARCH64_CONVERT
static inline int32x4_t ansa2_mont_from_signed_vec(int32x4_t a) {
  const int32x4_t q = vdupq_n_s32((int32_t)ANSA2_Q);
  a = vaddq_s32(a, vandq_s32(vshrq_n_s32(a, 31), q));
  return ansa2_mont_to_mont_vec(ansa2_mont_csubq_vec(a));
}

static inline int32x4_t ansa2_mont_from_nonneg_vec(const int32x4_t a) {
  return ansa2_mont_to_mont_vec(ansa2_mont_csubq_vec(a));
}
#endif

#if ANSA2_NTT_MONT_AARCH64_NTT_LAYERS
static inline void ansa2_mont_ntt_butterfly_vec(int32_t *r,
                                                const uint64_t j,
                                                const uint64_t len,
                                                const int32_t tw) {
  const int32x4_t x = vld1q_s32(r + j);
  const int32x4_t y = ansa2_mont_mul_vec_n(vld1q_s32(r + j + len), tw);
  vst1q_s32(r + j, ansa2_mont_add_vec(x, y));
  vst1q_s32(r + j + len, ansa2_mont_sub_vec(x, y));
}

#if ANSA2_NTT_MONT_AARCH64_NTT_LEN4
static inline void ansa2_mont_ntt_len4_pair_vec(int32_t *r,
                                                const uint64_t base,
                                                const int32_t tw0,
                                                const int32_t tw1) {
  const int32x4_t x0 = vld1q_s32(r + base);
  const int32x4_t y0 = vld1q_s32(r + base + 4);
  const int32x4_t x1 = vld1q_s32(r + base + 8);
  const int32x4_t y1 = vld1q_s32(r + base + 12);
  const int32x4_t y0t = ansa2_mont_mul_vec_n(y0, tw0);
  const int32x4_t y1t = ansa2_mont_mul_vec_n(y1, tw1);

  vst1q_s32(r + base, ansa2_mont_add_vec(x0, y0t));
  vst1q_s32(r + base + 4, ansa2_mont_sub_vec(x0, y0t));
  vst1q_s32(r + base + 8, ansa2_mont_add_vec(x1, y1t));
  vst1q_s32(r + base + 12, ansa2_mont_sub_vec(x1, y1t));
}
#endif

#if ANSA2_NTT_MONT_AARCH64_NTT_LEN2
static inline void ansa2_mont_ntt_len2_pair_vec(int32_t *r,
                                                const uint64_t base,
                                                const int32_t tw0,
                                                const int32_t tw1) {
  const int32x4_t g0 = vld1q_s32(r + base);
  const int32x4_t g1 = vld1q_s32(r + base + 4);
  const int32x4_t tw = vcombine_s32(vdup_n_s32(tw0), vdup_n_s32(tw1));
  const int32x4_t x = vcombine_s32(vget_low_s32(g0), vget_low_s32(g1));
  const int32x4_t y = vcombine_s32(vget_high_s32(g0), vget_high_s32(g1));
  const int32x4_t yt = ansa2_mont_mul_vec(y, tw);
  const int32x4_t lo = ansa2_mont_add_vec(x, yt);
  const int32x4_t hi = ansa2_mont_sub_vec(x, yt);

  vst1q_s32(r + base, vcombine_s32(vget_low_s32(lo), vget_low_s32(hi)));
  vst1q_s32(r + base + 4, vcombine_s32(vget_high_s32(lo), vget_high_s32(hi)));
}
#endif

#if ANSA2_NTT_MONT_AARCH64_NTT_LEN1
static inline void ansa2_mont_ntt_len1_quad_vec(int32_t *r,
                                                const uint64_t base,
                                                const int32_t *tw) {
  const int32x4x2_t pair = vld2q_s32(r + base);
  const int32x4_t twv = vld1q_s32(tw);
  const int32x4_t yt = ansa2_mont_mul_vec(pair.val[1], twv);
  const int32x4x2_t out = {
      {ansa2_mont_add_vec(pair.val[0], yt),
       ansa2_mont_sub_vec(pair.val[0], yt)}};

  vst2q_s32(r + base, out);
}
#endif
#endif

#if ANSA2_NTT_MONT_AARCH64_INTT_LAYERS
static inline void ansa2_mont_intt_butterfly_vec(int32_t *r,
                                                 const uint64_t j,
                                                 const uint64_t len,
                                                 const int32_t tw) {
  const int32x4_t x = vld1q_s32(r + j);
  const int32x4_t y = vld1q_s32(r + j + len);
  vst1q_s32(r + j, ansa2_mont_add_vec(x, y));
  vst1q_s32(r + j + len,
            ansa2_mont_mul_vec_n(ansa2_mont_sub_vec(x, y), tw));
}

static inline void ansa2_mont_intt_dual_butterfly_vec(int32_t *a, int32_t *b,
                                                      const uint64_t j,
                                                      const uint64_t len,
                                                      const int32_t tw) {
  const int32x4_t x0 = vld1q_s32(a + j);
  const int32x4_t y0 = vld1q_s32(a + j + len);
  const int32x4_t x1 = vld1q_s32(b + j);
  const int32x4_t y1 = vld1q_s32(b + j + len);
  vst1q_s32(a + j, ansa2_mont_add_vec(x0, y0));
  vst1q_s32(a + j + len,
            ansa2_mont_mul_vec_n(ansa2_mont_sub_vec(x0, y0), tw));
  vst1q_s32(b + j, ansa2_mont_add_vec(x1, y1));
  vst1q_s32(b + j + len,
            ansa2_mont_mul_vec_n(ansa2_mont_sub_vec(x1, y1), tw));
}

#if ANSA2_NTT_MONT_AARCH64_INTT_LEN2
static inline void ansa2_mont_intt_len2_pair_vec(int32_t *r,
                                                 const uint64_t base,
                                                 const int32_t tw0,
                                                 const int32_t tw1) {
  const int32x4_t g0 = vld1q_s32(r + base);
  const int32x4_t g1 = vld1q_s32(r + base + 4);
  const int32x4_t tw = vcombine_s32(vdup_n_s32(tw0), vdup_n_s32(tw1));
  const int32x4_t x = vcombine_s32(vget_low_s32(g0), vget_low_s32(g1));
  const int32x4_t y = vcombine_s32(vget_high_s32(g0), vget_high_s32(g1));
  const int32x4_t lo = ansa2_mont_add_vec(x, y);
  const int32x4_t hi = ansa2_mont_mul_vec(ansa2_mont_sub_vec(x, y), tw);

  vst1q_s32(r + base, vcombine_s32(vget_low_s32(lo), vget_low_s32(hi)));
  vst1q_s32(r + base + 4, vcombine_s32(vget_high_s32(lo), vget_high_s32(hi)));
}

static inline void ansa2_mont_intt_dual_len2_pair_vec(
    int32_t *a, int32_t *b, const uint64_t base, const int32_t tw0,
    const int32_t tw1) {
  const int32x4_t ag0 = vld1q_s32(a + base);
  const int32x4_t ag1 = vld1q_s32(a + base + 4);
  const int32x4_t bg0 = vld1q_s32(b + base);
  const int32x4_t bg1 = vld1q_s32(b + base + 4);
  const int32x4_t tw = vcombine_s32(vdup_n_s32(tw0), vdup_n_s32(tw1));
  const int32x4_t ax = vcombine_s32(vget_low_s32(ag0), vget_low_s32(ag1));
  const int32x4_t ay = vcombine_s32(vget_high_s32(ag0), vget_high_s32(ag1));
  const int32x4_t bx = vcombine_s32(vget_low_s32(bg0), vget_low_s32(bg1));
  const int32x4_t by = vcombine_s32(vget_high_s32(bg0), vget_high_s32(bg1));
  const int32x4_t alo = ansa2_mont_add_vec(ax, ay);
  const int32x4_t ahi = ansa2_mont_mul_vec(ansa2_mont_sub_vec(ax, ay), tw);
  const int32x4_t blo = ansa2_mont_add_vec(bx, by);
  const int32x4_t bhi = ansa2_mont_mul_vec(ansa2_mont_sub_vec(bx, by), tw);

  vst1q_s32(a + base, vcombine_s32(vget_low_s32(alo), vget_low_s32(ahi)));
  vst1q_s32(a + base + 4, vcombine_s32(vget_high_s32(alo), vget_high_s32(ahi)));
  vst1q_s32(b + base, vcombine_s32(vget_low_s32(blo), vget_low_s32(bhi)));
  vst1q_s32(b + base + 4, vcombine_s32(vget_high_s32(blo), vget_high_s32(bhi)));
}
#endif

#if ANSA2_NTT_MONT_AARCH64_INTT_LEN4_SINGLE || \
    ANSA2_NTT_MONT_AARCH64_INTT_LEN4_DUAL
static inline void ansa2_mont_intt_len4_pair_vec(int32_t *r,
                                                 const uint64_t base,
                                                 const int32_t tw0,
                                                 const int32_t tw1) {
  const int32x4_t x0 = vld1q_s32(r + base);
  const int32x4_t y0 = vld1q_s32(r + base + 4);
  const int32x4_t x1 = vld1q_s32(r + base + 8);
  const int32x4_t y1 = vld1q_s32(r + base + 12);

  vst1q_s32(r + base, ansa2_mont_add_vec(x0, y0));
  vst1q_s32(r + base + 4,
            ansa2_mont_mul_vec_n(ansa2_mont_sub_vec(x0, y0), tw0));
  vst1q_s32(r + base + 8, ansa2_mont_add_vec(x1, y1));
  vst1q_s32(r + base + 12,
            ansa2_mont_mul_vec_n(ansa2_mont_sub_vec(x1, y1), tw1));
}

static inline void ansa2_mont_intt_dual_len4_pair_vec(
    int32_t *a, int32_t *b, const uint64_t base, const int32_t tw0,
    const int32_t tw1) {
  ansa2_mont_intt_len4_pair_vec(a, base, tw0, tw1);
  ansa2_mont_intt_len4_pair_vec(b, base, tw0, tw1);
}
#endif
#endif

#if ANSA2_NTT_MONT_AARCH64_INTT_FIRST
static void ansa2_mont_intt_first_layer_vec(ANSA2_POLY_32 *a) {
  uint64_t i;

  for (i = 0; i < (ANSA2_N >> 1); i += 4) {
    int32x4x2_t pair = vld2q_s32(a->poly + (i << 1));
    const int32x4_t tw = vld1q_s32(mont_root_inv + (ANSA2_N >> 1) + i);
    const int32x4_t x = pair.val[0];
    const int32x4_t y = pair.val[1];
    pair.val[0] = ansa2_mont_add_vec(x, y);
    pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(x, y), tw);
    vst2q_s32(a->poly + (i << 1), pair);
  }
}

static void ansa2_mont_intt_dual_first_layer_vec(ANSA2_POLY_32 *a,
                                                 ANSA2_POLY_32 *b) {
  uint64_t i;

  for (i = 0; i < (ANSA2_N >> 1); i += 4) {
    int32x4x2_t pair0 = vld2q_s32(a->poly + (i << 1));
    int32x4x2_t pair1 = vld2q_s32(b->poly + (i << 1));
    const int32x4_t tw = vld1q_s32(mont_root_inv + (ANSA2_N >> 1) + i);
    const int32x4_t x0 = pair0.val[0];
    const int32x4_t y0 = pair0.val[1];
    const int32x4_t x1 = pair1.val[0];
    const int32x4_t y1 = pair1.val[1];
    pair0.val[0] = ansa2_mont_add_vec(x0, y0);
    pair0.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(x0, y0), tw);
    pair1.val[0] = ansa2_mont_add_vec(x1, y1);
    pair1.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(x1, y1), tw);
    vst2q_s32(a->poly + (i << 1), pair0);
    vst2q_s32(b->poly + (i << 1), pair1);
  }
}
#endif

#if ANSA2_NTT_MONT_AARCH64_MUL_FIRST
static void ansa2_mont_mul_intt_first_layer_vec(ANSA2_POLY_32 *out,
                                                const ANSA2_POLY_32 *lhs,
                                                const ANSA2_POLY_32 *rhs) {
  uint64_t i;

  for (i = 0; i < (ANSA2_N >> 1); i += 4) {
    int32x4x2_t lhs_pair = vld2q_s32(lhs->poly + (i << 1));
    int32x4x2_t rhs_pair = vld2q_s32(rhs->poly + (i << 1));
    int32x4x2_t out_pair;
    const int32x4_t tw = vld1q_s32(mont_root_inv + (ANSA2_N >> 1) + i);
    const int32x4_t p0 = ansa2_mont_mul_vec(lhs_pair.val[0], rhs_pair.val[0]);
    const int32x4_t p1 = ansa2_mont_mul_vec(lhs_pair.val[1], rhs_pair.val[1]);
    out_pair.val[0] = ansa2_mont_add_vec(p0, p1);
    out_pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(p0, p1), tw);
    vst2q_s32(out->poly + (i << 1), out_pair);
  }
}

static void ansa2_mont_mul_intt_dual_first_layer_vec(
    ANSA2_POLY_32 *out0, const ANSA2_POLY_32 *lhs0,
    const ANSA2_POLY_32 *rhs0, ANSA2_POLY_32 *out1,
    const ANSA2_POLY_32 *lhs1, const ANSA2_POLY_32 *rhs1) {
  uint64_t i;

  for (i = 0; i < (ANSA2_N >> 1); i += 4) {
    int32x4x2_t lhs0_pair = vld2q_s32(lhs0->poly + (i << 1));
    int32x4x2_t rhs0_pair = vld2q_s32(rhs0->poly + (i << 1));
    int32x4x2_t lhs1_pair = vld2q_s32(lhs1->poly + (i << 1));
    int32x4x2_t rhs1_pair = vld2q_s32(rhs1->poly + (i << 1));
    int32x4x2_t out0_pair;
    int32x4x2_t out1_pair;
    const int32x4_t tw = vld1q_s32(mont_root_inv + (ANSA2_N >> 1) + i);
    const int32x4_t p00 =
        ansa2_mont_mul_vec(lhs0_pair.val[0], rhs0_pair.val[0]);
    const int32x4_t p01 =
        ansa2_mont_mul_vec(lhs0_pair.val[1], rhs0_pair.val[1]);
    const int32x4_t p10 =
        ansa2_mont_mul_vec(lhs1_pair.val[0], rhs1_pair.val[0]);
    const int32x4_t p11 =
        ansa2_mont_mul_vec(lhs1_pair.val[1], rhs1_pair.val[1]);
    out0_pair.val[0] = ansa2_mont_add_vec(p00, p01);
    out0_pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(p00, p01), tw);
    out1_pair.val[0] = ansa2_mont_add_vec(p10, p11);
    out1_pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(p10, p11), tw);
    vst2q_s32(out0->poly + (i << 1), out0_pair);
    vst2q_s32(out1->poly + (i << 1), out1_pair);
  }
}

static void ansa2_mont_mul_intt_dual_shared_rhs_first_layer_vec(
    ANSA2_POLY_32 *out0, const ANSA2_POLY_32 *lhs0,
    const ANSA2_POLY_32 *rhs, ANSA2_POLY_32 *out1,
    const ANSA2_POLY_32 *lhs1) {
  uint64_t i;

  for (i = 0; i < (ANSA2_N >> 1); i += 4) {
    int32x4x2_t lhs0_pair = vld2q_s32(lhs0->poly + (i << 1));
    int32x4x2_t lhs1_pair = vld2q_s32(lhs1->poly + (i << 1));
    int32x4x2_t rhs_pair = vld2q_s32(rhs->poly + (i << 1));
    int32x4x2_t out0_pair;
    int32x4x2_t out1_pair;
    const int32x4_t tw = vld1q_s32(mont_root_inv + (ANSA2_N >> 1) + i);
    const int32x4_t p00 =
        ansa2_mont_mul_vec(lhs0_pair.val[0], rhs_pair.val[0]);
    const int32x4_t p01 =
        ansa2_mont_mul_vec(lhs0_pair.val[1], rhs_pair.val[1]);
    const int32x4_t p10 =
        ansa2_mont_mul_vec(lhs1_pair.val[0], rhs_pair.val[0]);
    const int32x4_t p11 =
        ansa2_mont_mul_vec(lhs1_pair.val[1], rhs_pair.val[1]);
    out0_pair.val[0] = ansa2_mont_add_vec(p00, p01);
    out0_pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(p00, p01), tw);
    out1_pair.val[0] = ansa2_mont_add_vec(p10, p11);
    out1_pair.val[1] = ansa2_mont_mul_vec(ansa2_mont_sub_vec(p10, p11), tw);
    vst2q_s32(out0->poly + (i << 1), out0_pair);
    vst2q_s32(out1->poly + (i << 1), out1_pair);
  }
}
#endif
#endif

