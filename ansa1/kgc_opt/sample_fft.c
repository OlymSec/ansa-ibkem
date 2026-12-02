/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Lattice Gaussian sampler       *
 * ****************************** */

#include "sample_fft.h"
#include "fft.h"
#include "mat.h"
#include "param.h"
#include "poly.h"
#include "sample_z.h"
#include <stdint.h>
#include <stdlib.h>

static const uint64_t q2 = ANSA1_Q * ANSA1_Q; /* q^2 constant for LDL step. */

/* ffLDL from Falcon (dim = 2, recursive case).
 * This implements the LDL* decomposition in FFT domain, which is the
 * preprocessing step for ffSampling (Alg. 6, PDF p.7). */
static int fft_ldl_dim2(ANSA1_POLY_FFT *tree_dim2, const ANSA1_POLY_R *d,
                        const ANSA1_POLY_R *d0, const ANSA1_POLY_FFT *d1,
                        const uint64_t n, const double sigma) {
  uint64_t p;

  ANSA1_POLY_R *d_new = NULL;     /* local D values for children. */
  ANSA1_POLY_R *d0_new = NULL;    /* split real part. */
  ANSA1_POLY_FFT *d1_new = NULL;  /* split complex part. */

  if (n == 0) {
    return 0;
  }

  if (n == 1) {
    tree_dim2->poly[0] = sigma / sqrt(d0->poly[0]); /* leaf sigma' (Alg. 6, PDF p.7). */
    return 0;
  }

  d_new = malloc(sizeof(ANSA1_POLY_R) * 2);
  d0_new = malloc(sizeof(ANSA1_POLY_R));
  d1_new = malloc(sizeof(ANSA1_POLY_FFT));
  if (!d_new || !d0_new || !d1_new) {
    ansa_safe_free(d_new, sizeof(ANSA1_POLY_R) * 2);
    ansa_safe_free(d0_new, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d1_new, sizeof(ANSA1_POLY_FFT));
    return 1;
  }

  for (p = 0; p < n; p++) {
    d_new[0].poly[p] = d0->poly[p]; /* D0,0. */
    tree_dim2->poly[p] = conj(d1->poly[p]) / d_new[0].poly[p]; /* L1,0. */
    d_new[1].poly[p] =
        d->poly[p << 1] * d->poly[(p << 1) + 1] / d_new[0].poly[p]; /* D1,1. */
  }

  ansa1_split_fft_r(d0_new, d1_new, d_new, n);
  if (fft_ldl_dim2(tree_dim2 + 1, d_new, d0_new, d1_new, n >> 1, sigma)) {
    ansa_safe_free(d1_new, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(d0_new, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d_new, sizeof(ANSA1_POLY_R) * 2);
    return 1;
  }

  ansa1_split_fft_r(d0_new, d1_new, d_new + 1, n);
  if (fft_ldl_dim2(tree_dim2 + n, d_new + 1, d0_new, d1_new, n >> 1, sigma)) {
    ansa_safe_free(d1_new, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(d0_new, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d_new, sizeof(ANSA1_POLY_R) * 2);
    return 1;
  }

  ansa_safe_free(d1_new, sizeof(ANSA1_POLY_FFT));
  ansa_safe_free(d0_new, sizeof(ANSA1_POLY_R));
  ansa_safe_free(d_new, sizeof(ANSA1_POLY_R) * 2);
  return 0;
}

/* ffLDL from Falcon (dim = 2, top level).
 * The root stores the full ANSA1_L matrix; lower nodes store only ANSA1_L[1,0] to save
 * memory. Latte-2 uses dim=2, so this is the entire ffLDL tree. */
int ansa1_fft_ldl(ANSA1_MAT_FFT *tree_root, ANSA1_POLY_FFT *tree_dim2,
                   const ANSA1_MAT_FFT *g, const uint64_t dim,
                   const double sigma) {
  uint64_t p;
  ANSA1_POLY_R *d = NULL;  /* D values for root. */
  ANSA1_POLY_R *d0 = NULL; /* split real part. */
  ANSA1_POLY_FFT *d1 = NULL; /* split complex part. */

  d = malloc(sizeof(ANSA1_POLY_R) * (ANSA1_L + 1));
  d0 = malloc(sizeof(ANSA1_POLY_R));
  d1 = malloc(sizeof(ANSA1_POLY_FFT));
  if (!d || !d0 || !d1) {
    ansa_safe_free(d, sizeof(ANSA1_POLY_R) * (ANSA1_L + 1));
    ansa_safe_free(d0, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d1, sizeof(ANSA1_POLY_FFT));
    return 1;
  }

  for (p = 0; p < ANSA1_N; p++) {
    d[0].poly[p] = creal(g->mat[0][0].poly[p]); /* D0,0 from Gram matrix. */
    tree_root->mat[1][0].poly[p] = g->mat[1][0].poly[p] / d[0].poly[p]; /* L1,0. */
    d[1].poly[p] = q2 / d[0].poly[p]; /* D1,1 for dim=2. */
  }

  ansa1_split_fft_r(d0, d1, d, ANSA1_N);
  if (fft_ldl_dim2(tree_dim2, d, d0, d1, ANSA1_N >> 1, sigma)) {
    ansa_safe_free(d1, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(d0, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d, sizeof(ANSA1_POLY_R) * (ANSA1_L + 1));
    return 1;
  }

  ansa1_split_fft_r(d0, d1, d + 1, ANSA1_N);
  if (fft_ldl_dim2(tree_dim2 + ANSA1_N - 1, d + 1, d0, d1, ANSA1_N >> 1, sigma)) {
    ansa_safe_free(d1, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(d0, sizeof(ANSA1_POLY_R));
    ansa_safe_free(d, sizeof(ANSA1_POLY_R) * (ANSA1_L + 1));
    return 1;
  }

  ansa_safe_free(d1, sizeof(ANSA1_POLY_FFT));
  ansa_safe_free(d0, sizeof(ANSA1_POLY_R));
  ansa_safe_free(d, sizeof(ANSA1_POLY_R) * (ANSA1_L + 1));
  return 0;
}

/* ffSampling from Falcon (dim = 2, recursive).
 * Samples z from a 2D Gaussian using the LDL tree (Alg. 6, PDF p.7). */
static int fft_sampling_dim2(ANSA1_POLY_FFT *z, const ANSA1_POLY_FFT *tree_dim2,
                             const ANSA1_POLY_FFT *t, const uint64_t n) {
  uint64_t n2 = n >> 1; /* child size. */

  uint64_t p;

  ANSA1_POLY_FFT *t_j = NULL; /* working vector for conditional mean. */
  ANSA1_POLY_FFT *t_j_split = NULL; /* split t_j. */
  ANSA1_POLY_FFT *z_j_split = NULL; /* split z_j. */

  if (n == 1) {
    z[0].poly[0] = ansa1_sample_z(creal(t[0].poly[0]), creal(tree_dim2->poly[0]));
    z[1].poly[0] = ansa1_sample_z(creal(t[1].poly[0]), creal(tree_dim2->poly[0]));
    return 0;
  }

  t_j = calloc(1, sizeof(ANSA1_POLY_FFT));
  t_j_split = malloc(sizeof(ANSA1_POLY_FFT) * 2);
  z_j_split = malloc(sizeof(ANSA1_POLY_FFT) * 2);
  if (!t_j || !t_j_split || !z_j_split) {
    ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    return 1;
  }

  for (p = 0; p < n; p++) {
    t_j->poly[p] = t[1].poly[p]; /* start from t1. */
  }

  ansa1_split_fft(t_j_split, t_j_split + 1, t_j, n);

  if (fft_sampling_dim2(z_j_split, tree_dim2 + n, t_j_split, n2)) {
    ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
    return 1;
  }

  ansa1_merge_fft(z + 1, z_j_split, z_j_split + 1, n);

  for (p = 0; p < n; p++) {
    t_j->poly[p] =
        t[0].poly[p] + (t[1].poly[p] - z[1].poly[p]) * tree_dim2->poly[p];
  }

  ansa1_split_fft(t_j_split, t_j_split + 1, t_j, n);

  if (fft_sampling_dim2(z_j_split, tree_dim2 + 1, t_j_split, n2)) {
    ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
    return 1;
  }

  ansa1_merge_fft(z, z_j_split, z_j_split + 1, n);

  ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
  ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
  ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
  return 0;
}

/* ffSampling from Falcon (general dim, but Latte-2 uses dim = 2).
 * Iteratively samples each coordinate using conditional Gaussians (Alg. 6, PDF p.7). */
static int fft_sampling(ANSA1_POLY_FFT *z, const ANSA1_MAT_FFT *tree_root,
                        const ANSA1_POLY_FFT *tree_dim2, const ANSA1_POLY_FFT *t,
                        const uint64_t dim) {
  int64_t i, j, p;

  ANSA1_POLY_FFT *t_j = NULL; /* conditional mean accumulator. */
  ANSA1_POLY_FFT *t_j_split = NULL;
  ANSA1_POLY_FFT *z_j_split = NULL;

  t_j = malloc(sizeof(ANSA1_POLY_FFT));
  t_j_split = malloc(sizeof(ANSA1_POLY_FFT) * 2);
  z_j_split = malloc(sizeof(ANSA1_POLY_FFT) * 2);
  if (!t_j || !t_j_split || !z_j_split) {
    ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
    ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
    return 1;
  }

  for (j = (int64_t)dim - 1; j >= 0; j--) {
    for (p = 0; p < ANSA1_N; p++) {
      t_j->poly[p] = t[j].poly[p]; /* start from t_j. */
    }

    for (i = j + 1; i < (int64_t)dim; i++) {
      for (p = 0; p < ANSA1_N; p++) {
        t_j->poly[p] = t_j->poly[p] + (t[i].poly[p] - z[i].poly[p]) *
                                        tree_root->mat[i][j].poly[p];
      }
    }

    ansa1_split_fft(t_j_split, t_j_split + 1, t_j, ANSA1_N);

    if (fft_sampling_dim2(z_j_split, tree_dim2 + j * (ANSA1_N - 1), t_j_split,
                          ANSA1_N >> 1)) {
      ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
      ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
      ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
      return 1;
    }

    ansa1_merge_fft(z + j, z_j_split, z_j_split + 1, ANSA1_N);
  }

  ansa_safe_free(z_j_split, sizeof(ANSA1_POLY_FFT) * 2);
  ansa_safe_free(t_j_split, sizeof(ANSA1_POLY_FFT) * 2);
  ansa_safe_free(t_j, sizeof(ANSA1_POLY_FFT));
  return 0;
}

/* Sample a short preimage of c under the lattice basis (Alg. 3 line 7, PDF p.6).
 * Equivalent to (c, 0) - GPV(B, sigma, c) in Falcon notation.
 * Uses ffSampling from Alg. 6 (PDF p.7). When is_extract=1, only the trapdoor
 * part is returned. 

   1. A′ℓ = a in code
	  extract(...) converts a into FFT form c:
	   - NTT → time: latte1_intt(&c_ntt);
	   - time → FFT: latte1_fft(c, LATTE1_N);
		 So the algorithm’s A′ℓ corresponds to the code’s c (FFT of a).
   2. S_{ℓ−1}^{−1} is not stored explicitly
	  basis is S_{ℓ-1}, not its inverse. The inverse is computed implicitly using the NTRU structure.
   3. The exact computation of (A′ℓ, 0) · S_{ℓ−1}^{−1}
	  In latte1_sample_preimage (latte1/sample_fft.c), the code does:
	  // t = (c, 0) * B^{-1} 
	  t[0].poly[p] = c->poly[p] * b->mat[1][1].poly[p] / LATTE1_Q;
	  t[1].poly[p] = -c->poly[p] * b->mat[0][1].poly[p] / LATTE1_Q;
 
	  Here b is the FFT form of the basis B = S_{ℓ-1} (the matrix [[g, -f], [G, -F]]).
	  For this NTRU basis,
	  [
	  B^{-1} = \frac{1}{q}\begin{pmatrix}-F & f \ -G & g\end{pmatrix}
	  ]
	  so:
	   - t[0] = c * (-F) / q
	   - t[1] = c * f / q
 
	  This is exactly (A′ℓ, 0) · S_{ℓ−1}^{−1} in FFT form.
   4. This t is then the input to ffSampling
 */
int ansa1_sample_preimage(ANSA1_POLY_FFT *s, const ANSA1_MAT_FFT *b,
                           const ANSA1_MAT_FFT *tree_root,
                           const ANSA1_POLY_FFT *tree_dim2, const ANSA1_POLY_FFT *c,
                           const uint64_t dim, const uint64_t is_extract) {
  ANSA1_POLY_FFT *t = NULL; /* (c,0) * B^{-1} in FFT domain. */
  ANSA1_POLY_FFT *z = NULL; /* ffSampling output in FFT domain. */

  uint64_t i, j, p;

  t = malloc(sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
  z = malloc(sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
  if (!t || !z) {
    ansa_safe_free(t, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
    ansa_safe_free(z, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
    return 1;
  }

  /* t = (c, 0) * B^{-1}
   * Here we only consider dim = 2 */
  for (p = 0; p < ANSA1_N; p++) {
    t[0].poly[p] = c->poly[p] * b->mat[1][1].poly[p] / ANSA1_Q;
    t[1].poly[p] = -c->poly[p] * b->mat[0][1].poly[p] / ANSA1_Q;
  }

  /* z = ffSampling(t, tree) (Alg. 6, PDF p.7). */
  if (fft_sampling(z, tree_root, tree_dim2, t, dim)) {
    ansa_safe_free(z, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
    ansa_safe_free(t, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
    return 1;
  }

  /* preimage s = (t - z) * B */
  for (i = 0; i < dim; i++) {
    for (p = 0; p < ANSA1_N; p++) {
      z[i].poly[p] = t[i].poly[p] - z[i].poly[p];
    }
  }
  for (i = is_extract; i < dim; i++) {
    for (p = 0; p < ANSA1_N; p++) {
      s[i - is_extract].poly[p] = 0;
    }

    for (j = 0; j < dim; j++) {
      for (p = 0; p < ANSA1_N; p++) {
        s[i - is_extract].poly[p] =
            s[i - is_extract].poly[p] + z[j].poly[p] * b->mat[j][i].poly[p];
      }
    }
  }
  ansa_safe_free(z, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
  ansa_safe_free(t, sizeof(ANSA1_POLY_FFT) * (ANSA1_L + 1));
  return 0;
}
