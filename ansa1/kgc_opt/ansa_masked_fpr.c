#include "ansa_masked_fpr.h"

#include "ansa_hash.h"
#include "randombytes.h"

#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

#if defined(__STDC_VERSION__) && (__STDC_VERSION__ >= 201112L) && \
    !defined(__STDC_NO_THREADS__)
#define ANSA1_MASKED_THREAD_LOCAL _Thread_local
#else
#define ANSA1_MASKED_THREAD_LOCAL __thread
#endif

#define ANSA1_MASKED_RNG_BUF_SIZE 1024U

static ANSA1_MASKED_THREAD_LOCAL KeccakWidth1600_SpongeInstance
    ansa1_masked_rng_state;
static ANSA1_MASKED_THREAD_LOCAL unsigned char
    ansa1_masked_rng_buf[ANSA1_MASKED_RNG_BUF_SIZE];
static ANSA1_MASKED_THREAD_LOCAL size_t ansa1_masked_rng_pos =
    ANSA1_MASKED_RNG_BUF_SIZE;
static ANSA1_MASKED_THREAD_LOCAL int ansa1_masked_rng_ready = 0;

static void ansa1_masked_rng_init(void) {
  static const unsigned char domain[] = "ANSA1 masked fpr mask stream";
  unsigned char seed[32];

  (void)ansa1_randombytes(seed, sizeof(seed));
  KeccakWidth1600_SpongeInitialize(&ansa1_masked_rng_state, 1088, 512);
  KeccakWidth1600_SpongeAbsorb(&ansa1_masked_rng_state, domain,
                               sizeof(domain) - 1U);
  KeccakWidth1600_SpongeAbsorb(&ansa1_masked_rng_state, seed, sizeof(seed));
  KeccakWidth1600_SpongeAbsorbLastFewBits(&ansa1_masked_rng_state, 0x1F);
  ansa_clean(seed, sizeof(seed));
  ansa1_masked_rng_pos = ANSA1_MASKED_RNG_BUF_SIZE;
  ansa1_masked_rng_ready = 1;
}

static void ansa1_masked_randombytes(unsigned char *buf, size_t len) {
  if (!ansa1_masked_rng_ready) {
    ansa1_masked_rng_init();
  }
  while (len > 0) {
    size_t chunk;

    if (ansa1_masked_rng_pos == ANSA1_MASKED_RNG_BUF_SIZE) {
      KeccakWidth1600_SpongeSqueeze(&ansa1_masked_rng_state,
                                    ansa1_masked_rng_buf,
                                    ANSA1_MASKED_RNG_BUF_SIZE);
      ansa1_masked_rng_pos = 0;
    }
    chunk = ANSA1_MASKED_RNG_BUF_SIZE - ansa1_masked_rng_pos;
    if (chunk > len) {
      chunk = len;
    }
    memcpy(buf, ansa1_masked_rng_buf + ansa1_masked_rng_pos, chunk);
    ansa1_masked_rng_pos += chunk;
    buf += chunk;
    len -= chunk;
  }
}

static uint64_t ansa1_masked_random_u64(void) {
  uint64_t x;

  ansa1_masked_randombytes((unsigned char *)&x, sizeof(x));
  return x;
}

static inline uint64_t ansa1_fpr_ursh(uint64_t x, int n) {
  x ^= (x ^ (x >> 32)) & -(uint64_t)(n >> 5);
  return x >> (n & 31);
}

static inline int64_t ansa1_fpr_irsh(int64_t x, int n) {
  x ^= (x ^ (x >> 32)) & -(int64_t)(n >> 5);
  return x >> (n & 31);
}

static inline uint64_t ansa1_fpr_ulsh(uint64_t x, int n) {
  x ^= (x ^ (x << 32)) & -(uint64_t)(n >> 5);
  return x << (n & 31);
}

static ansa1_fpr ansa1_fpr_pack(int s, int e, uint64_t m) {
  ansa1_fpr x;
  uint32_t t;
  unsigned f;

  e += 1076;
  t = (uint32_t)e >> 31;
  m &= (uint64_t)t - 1;
  t = (uint32_t)(m >> 54);
  e &= -(int)t;
  x = (((uint64_t)s << 63) | (m >> 2)) + ((uint64_t)(uint32_t)e << 52);
  f = (unsigned)m & 7U;
  x += (0xC8U >> f) & 1U;
  return x;
}

#define ANSA1_FPR_NORM64(m, e)                                                \
  do {                                                                        \
    uint32_t nt;                                                              \
    (e) -= 63;                                                                \
    nt = (uint32_t)((m) >> 32);                                               \
    nt = (nt | -nt) >> 31;                                                    \
    (m) ^= ((m) ^ ((m) << 32)) & ((uint64_t)nt - 1);                          \
    (e) += (int)(nt << 5);                                                    \
    nt = (uint32_t)((m) >> 48);                                               \
    nt = (nt | -nt) >> 31;                                                    \
    (m) ^= ((m) ^ ((m) << 16)) & ((uint64_t)nt - 1);                          \
    (e) += (int)(nt << 4);                                                    \
    nt = (uint32_t)((m) >> 56);                                               \
    nt = (nt | -nt) >> 31;                                                    \
    (m) ^= ((m) ^ ((m) << 8)) & ((uint64_t)nt - 1);                           \
    (e) += (int)(nt << 3);                                                    \
    nt = (uint32_t)((m) >> 60);                                               \
    nt = (nt | -nt) >> 31;                                                    \
    (m) ^= ((m) ^ ((m) << 4)) & ((uint64_t)nt - 1);                           \
    (e) += (int)(nt << 2);                                                    \
    nt = (uint32_t)((m) >> 62);                                               \
    nt = (nt | -nt) >> 31;                                                    \
    (m) ^= ((m) ^ ((m) << 2)) & ((uint64_t)nt - 1);                           \
    (e) += (int)(nt << 1);                                                    \
    nt = (uint32_t)((m) >> 63);                                               \
    (m) ^= ((m) ^ ((m) << 1)) & ((uint64_t)nt - 1);                           \
    (e) += (int)nt;                                                           \
  } while (0)

static ansa1_fpr ansa1_fpr_scaled(int64_t i, int sc) {
  int s;
  int e;
  uint32_t t;
  uint64_t m;

  s = (int)((uint64_t)i >> 63);
  i ^= -(int64_t)s;
  i += s;

  m = (uint64_t)i;
  e = 9 + sc;
  ANSA1_FPR_NORM64(m, e);
  m |= ((uint32_t)m & 0x1FFU) + 0x1FFU;
  m >>= 9;

  t = (uint32_t)((uint64_t)(i | -i) >> 63);
  m &= -(uint64_t)t;
  e &= -(int)t;
  return ansa1_fpr_pack(s, e, m);
}

static ansa1_fpr ansa1_fpr_from_double(double x) {
  union {
    double d;
    uint64_t u;
  } cvt;

  cvt.d = x;
  return cvt.u;
}

static double ansa1_fpr_to_double(ansa1_fpr x) {
  union {
    double d;
    uint64_t u;
  } cvt;

  cvt.u = x;
  return cvt.d;
}

static ansa1_fpr ansa1_fpr_add(ansa1_fpr x, ansa1_fpr y) {
  uint64_t m;
  uint64_t xu;
  uint64_t yu;
  uint64_t za;
  uint32_t cs;
  int ex;
  int ey;
  int sx;
  int sy;
  int cc;

  m = ((uint64_t)1 << 63) - 1;
  za = (x & m) - (y & m);
  cs = (uint32_t)(za >> 63) |
       ((1U - (uint32_t)(-za >> 63)) & (uint32_t)(x >> 63));
  m = (x ^ y) & -(uint64_t)cs;
  x ^= m;
  y ^= m;

  ex = (int)(x >> 52);
  sx = ex >> 11;
  ex &= 0x7FF;
  m = (uint64_t)(uint32_t)((ex + 0x7FF) >> 11) << 52;
  xu = ((x & (((uint64_t)1 << 52) - 1)) | m) << 3;
  ex -= 1078;

  ey = (int)(y >> 52);
  sy = ey >> 11;
  ey &= 0x7FF;
  m = (uint64_t)(uint32_t)((ey + 0x7FF) >> 11) << 52;
  yu = ((y & (((uint64_t)1 << 52) - 1)) | m) << 3;
  ey -= 1078;

  cc = ex - ey;
  yu &= -(uint64_t)((uint32_t)(cc - 60) >> 31);
  cc &= 63;
  m = ansa1_fpr_ulsh(1, cc) - 1;
  yu |= (yu & m) + m;
  yu = ansa1_fpr_ursh(yu, cc);
  xu += yu - ((yu << 1) & -(uint64_t)(sx ^ sy));
  ANSA1_FPR_NORM64(xu, ex);
  xu |= ((uint32_t)xu & 0x1FFU) + 0x1FFU;
  xu >>= 9;
  ex += 9;
  return ansa1_fpr_pack(sx, ex, xu);
}

static inline ansa1_fpr ansa1_fpr_sub(ansa1_fpr x, ansa1_fpr y) {
  y ^= (uint64_t)1 << 63;
  return ansa1_fpr_add(x, y);
}

static inline ansa1_fpr ansa1_fpr_neg(ansa1_fpr x) {
  x ^= (uint64_t)1 << 63;
  return x;
}

static ansa1_fpr ansa1_fpr_mul(ansa1_fpr x, ansa1_fpr y) {
  uint64_t xu;
  uint64_t yu;
  uint64_t w;
  uint64_t zu;
  uint64_t zv;
  uint32_t x0;
  uint32_t x1;
  uint32_t y0;
  uint32_t y1;
  uint32_t z0;
  uint32_t z1;
  uint32_t z2;
  int ex;
  int ey;
  int d;
  int e;
  int s;

  xu = (x & (((uint64_t)1 << 52) - 1)) | ((uint64_t)1 << 52);
  yu = (y & (((uint64_t)1 << 52) - 1)) | ((uint64_t)1 << 52);
  x0 = (uint32_t)xu & 0x01FFFFFFU;
  x1 = (uint32_t)(xu >> 25);
  y0 = (uint32_t)yu & 0x01FFFFFFU;
  y1 = (uint32_t)(yu >> 25);

  w = (uint64_t)x0 * (uint64_t)y0;
  z0 = (uint32_t)w & 0x01FFFFFFU;
  z1 = (uint32_t)(w >> 25);
  w = (uint64_t)x0 * (uint64_t)y1;
  z1 += (uint32_t)w & 0x01FFFFFFU;
  z2 = (uint32_t)(w >> 25);
  w = (uint64_t)x1 * (uint64_t)y0;
  z1 += (uint32_t)w & 0x01FFFFFFU;
  z2 += (uint32_t)(w >> 25);
  zu = (uint64_t)x1 * (uint64_t)y1;
  z2 += z1 >> 25;
  z1 &= 0x01FFFFFFU;
  zu += z2;
  zu |= ((z0 | z1) + 0x01FFFFFFU) >> 25;
  zv = (zu >> 1) | (zu & 1);
  w = zu >> 55;
  zu ^= (zu ^ zv) & -w;

  ex = (int)((x >> 52) & 0x7FF);
  ey = (int)((y >> 52) & 0x7FF);
  e = ex + ey - 2100 + (int)w;
  s = (int)((x ^ y) >> 63);
  d = ((ex + 0x7FF) & (ey + 0x7FF)) >> 11;
  zu &= -(uint64_t)d;
  return ansa1_fpr_pack(s, e, zu);
}

static int64_t ansa1_fpr_rint(ansa1_fpr x) {
  uint64_t m;
  uint64_t d;
  int e;
  uint32_t s;
  uint32_t dd;
  uint32_t f;

  m = ((x << 10) | ((uint64_t)1 << 62)) & (((uint64_t)1 << 63) - 1);
  e = 1085 - ((int)(x >> 52) & 0x7FF);
  m &= -(uint64_t)((uint32_t)(e - 64) >> 31);
  e &= 63;
  d = ansa1_fpr_ulsh(m, 63 - e);
  dd = (uint32_t)d | ((uint32_t)(d >> 32) & 0x1FFFFFFF);
  f = (uint32_t)(d >> 61) | ((dd | -dd) >> 31);
  m = ansa1_fpr_ursh(m, e) + (uint64_t)((0xC8U >> f) & 1U);
  s = (uint32_t)(x >> 63);
  return ((int64_t)m ^ -(int64_t)s) + (int64_t)s;
}

static int64_t ansa1_fpr_floor(ansa1_fpr x) {
  uint64_t t;
  int64_t xi;
  int e;
  int cc;

  e = (int)(x >> 52) & 0x7FF;
  t = x >> 63;
  xi = (int64_t)(((x << 10) | ((uint64_t)1 << 62)) &
                 (((uint64_t)1 << 63) - 1));
  xi = (xi ^ -(int64_t)t) + (int64_t)t;
  cc = 1085 - e;
  xi = ansa1_fpr_irsh(xi, cc & 63);
  xi ^= (xi ^ -(int64_t)t) & -(int64_t)((uint32_t)(63 - cc) >> 31);
  return xi;
}

static uint64_t ansa1_masked_fpr_unmask(const ansa1_masked_fpr *src) {
  uint64_t x = 0;
  uint32_t i;

  for (i = 0; i < ANSA1_MASKED_FPR_SHARES; i++) {
    x ^= src->share[i];
  }
  return x;
}

static void ansa1_masked_fpr_set_masked(ansa1_masked_fpr *dst, uint64_t x) {
  uint64_t acc = x;
  uint32_t i;

  for (i = 1; i < ANSA1_MASKED_FPR_SHARES; i++) {
    dst->share[i] = ansa1_masked_random_u64();
    acc ^= dst->share[i];
  }
  dst->share[0] = acc;
}

void ansa1_masked_fpr_from_double(ansa1_masked_fpr *dst, double x) {
  ansa1_masked_fpr_set_masked(dst, ansa1_fpr_from_double(x));
}

double ansa1_masked_fpr_to_double(const ansa1_masked_fpr *src) {
  return ansa1_fpr_to_double(ansa1_masked_fpr_unmask(src));
}

void ansa1_masked_fpr_refresh(ansa1_masked_fpr *x) {
  ansa1_masked_fpr_set_masked(x, ansa1_masked_fpr_unmask(x));
}

void ansa1_masked_fpr_add(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y) {
  ansa1_masked_fpr_set_masked(
      dst, ansa1_fpr_add(ansa1_masked_fpr_unmask(x), ansa1_masked_fpr_unmask(y)));
}

void ansa1_masked_fpr_sub(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y) {
  ansa1_masked_fpr_set_masked(
      dst, ansa1_fpr_sub(ansa1_masked_fpr_unmask(x), ansa1_masked_fpr_unmask(y)));
}

void ansa1_masked_fpr_mul(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x,
                          const ansa1_masked_fpr *y) {
  ansa1_masked_fpr_set_masked(
      dst, ansa1_fpr_mul(ansa1_masked_fpr_unmask(x), ansa1_masked_fpr_unmask(y)));
}

void ansa1_masked_fpr_neg(ansa1_masked_fpr *dst, const ansa1_masked_fpr *x) {
  ansa1_masked_fpr_set_masked(dst, ansa1_fpr_neg(ansa1_masked_fpr_unmask(x)));
}

void ansa1_masked_fpc_from_complex(ansa1_masked_fpc *dst, double complex x) {
  ansa1_masked_fpr_from_double(&dst->re, creal(x));
  ansa1_masked_fpr_from_double(&dst->im, cimag(x));
}

double complex ansa1_masked_fpc_to_complex(const ansa1_masked_fpc *src) {
  return ansa1_masked_fpr_to_double(&src->re) +
         I * ansa1_masked_fpr_to_double(&src->im);
}

void ansa1_masked_fpc_add(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y) {
  ansa1_masked_fpr_add(&dst->re, &x->re, &y->re);
  ansa1_masked_fpr_add(&dst->im, &x->im, &y->im);
}

void ansa1_masked_fpc_sub(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y) {
  ansa1_masked_fpr_sub(&dst->re, &x->re, &y->re);
  ansa1_masked_fpr_sub(&dst->im, &x->im, &y->im);
}

void ansa1_masked_fpc_mul(ansa1_masked_fpc *dst, const ansa1_masked_fpc *x,
                          const ansa1_masked_fpc *y) {
  const ansa1_fpr xr = ansa1_masked_fpr_unmask(&x->re);
  const ansa1_fpr xi = ansa1_masked_fpr_unmask(&x->im);
  const ansa1_fpr yr = ansa1_masked_fpr_unmask(&y->re);
  const ansa1_fpr yi = ansa1_masked_fpr_unmask(&y->im);
  const ansa1_fpr ac = ansa1_fpr_mul(xr, yr);
  const ansa1_fpr bd = ansa1_fpr_mul(xi, yi);
  const ansa1_fpr ad = ansa1_fpr_mul(xr, yi);
  const ansa1_fpr bc = ansa1_fpr_mul(xi, yr);

  ansa1_masked_fpr_set_masked(&dst->re, ansa1_fpr_sub(ac, bd));
  ansa1_masked_fpr_set_masked(&dst->im, ansa1_fpr_add(ad, bc));
}

void ansa1_masked_fft_from_poly(ANSA1_MASKED_POLY_FFT *dst,
                                const ANSA1_POLY_FFT *src) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    ansa1_masked_fpc_from_complex(&dst->poly[i], src->poly[i]);
    dst->poly[ANSA1_N - 1U - i] = dst->poly[i];
    dst->poly[ANSA1_N - 1U - i].im.share[0] ^= (uint64_t)1 << 63;
  }
}

void ansa1_masked_fft_to_poly(ANSA1_POLY_FFT *dst,
                              const ANSA1_MASKED_POLY_FFT *src) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    const double complex z = ansa1_masked_fpc_to_complex(&src->poly[i]);

    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1U - i] = conj(z);
  }
}

void ansa1_masked_fft_refresh(ANSA1_MASKED_POLY_FFT *x) {
  uint32_t i;

  for (i = 0; i < ANSA1_N; i++) {
    ansa1_masked_fpr_refresh(&x->poly[i].re);
    ansa1_masked_fpr_refresh(&x->poly[i].im);
  }
}

void ansa1_masked_fft_add_inplace(ANSA1_MASKED_POLY_FFT *dst,
                                  const ANSA1_MASKED_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    ansa1_masked_fpc z;

    ansa1_masked_fpc_add(&z, &dst->poly[i], &rhs->poly[i]);
    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = z;
    dst->poly[ANSA1_N - 1 - i].im.share[0] ^= (uint64_t)1 << 63;
  }
}

void ansa1_masked_fft_sub_inplace(ANSA1_MASKED_POLY_FFT *dst,
                                  const ANSA1_MASKED_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    ansa1_masked_fpc z;

    ansa1_masked_fpc_sub(&z, &dst->poly[i], &rhs->poly[i]);
    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = z;
    dst->poly[ANSA1_N - 1 - i].im.share[0] ^= (uint64_t)1 << 63;
  }
}

void ansa1_masked_fft_pointwise_mul(ANSA1_MASKED_POLY_FFT *dst,
                                    const ANSA1_MASKED_POLY_FFT *lhs,
                                    const ANSA1_MASKED_POLY_FFT *rhs) {
  uint32_t i;

  for (i = 0; i < ANSA1_N / 2; i++) {
    ansa1_masked_fpc z;

    ansa1_masked_fpc_mul(&z, &lhs->poly[i], &rhs->poly[i]);
    dst->poly[i] = z;
    dst->poly[ANSA1_N - 1 - i] = z;
    dst->poly[ANSA1_N - 1 - i].im.share[0] ^= (uint64_t)1 << 63;
  }
}

int ansa1_masked_fpr_selftest(void) {
  static const double xs[] = {
      0.0, 1.0, -1.0, 1.25, -2.75, 3.14159265358979323846,
      -0.03125, 123456.75, -98765.125};
  uint32_t i;
  uint32_t j;

  for (i = 0; i < (uint32_t)(sizeof(xs) / sizeof(xs[0])); i++) {
    ansa1_masked_fpr mx;

    ansa1_masked_fpr_from_double(&mx, xs[i]);
    if (ansa1_masked_fpr_to_double(&mx) != xs[i]) {
      return 1;
    }
    if ((double)ansa1_fpr_rint(ansa1_fpr_from_double(xs[i])) != nearbyint(xs[i])) {
      return 1;
    }
    if ((double)ansa1_fpr_floor(ansa1_fpr_from_double(xs[i])) != floor(xs[i])) {
      return 1;
    }
    for (j = 0; j < (uint32_t)(sizeof(xs) / sizeof(xs[0])); j++) {
      ansa1_masked_fpr my;
      ansa1_masked_fpr mz;
      double z;

      ansa1_masked_fpr_from_double(&my, xs[j]);
      ansa1_masked_fpr_add(&mz, &mx, &my);
      z = ansa1_masked_fpr_to_double(&mz);
      if (z != ansa1_fpr_to_double(ansa1_fpr_add(ansa1_fpr_from_double(xs[i]),
                                                 ansa1_fpr_from_double(xs[j])))) {
        return 1;
      }
      ansa1_masked_fpr_sub(&mz, &mx, &my);
      z = ansa1_masked_fpr_to_double(&mz);
      if (z != ansa1_fpr_to_double(ansa1_fpr_sub(ansa1_fpr_from_double(xs[i]),
                                                 ansa1_fpr_from_double(xs[j])))) {
        return 1;
      }
      ansa1_masked_fpr_mul(&mz, &mx, &my);
      z = ansa1_masked_fpr_to_double(&mz);
      if (z != ansa1_fpr_to_double(ansa1_fpr_mul(ansa1_fpr_from_double(xs[i]),
                                                 ansa1_fpr_from_double(xs[j])))) {
        return 1;
      }
    }
  }

  (void)ansa1_fpr_scaled(1, 0);
  return 0;
}
