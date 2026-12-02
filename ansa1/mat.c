/* ****************************** *
 * Implemented by Raymond K. ZHAO *
 *                                *
 * Matrice arithmetic             *
 * ****************************** */

#include "mat.h"
#include "param.h"
#include "poly.h"
#include <stdint.h>
#include <stdlib.h>

/* Compute the Gram matrix a * (a*)^T */
int ansa1_gram(ANSA1_MAT_FFT *out, const ANSA1_MAT_FFT *a, const uint64_t dim,
                const uint64_t n) {
  uint64_t i, j, k, p;

  ANSA1_MAT_FFT *a_head = NULL;

  a_head = malloc(sizeof(ANSA1_MAT_FFT));
  if (!a_head) {
    return 1;
  }

  for (i = 0; i < dim; i++) {
    for (j = 0; j < dim; j++) {
      for (p = 0; p < ANSA1_N; p++) {
        a_head->mat[i][j].poly[p] = conj(a->mat[i][j].poly[p]);
      }
    }
  }

  for (i = 0; i < dim; i++) {
    for (j = 0; j < dim; j++) {
      if (i == j) {
        for (p = 0; p < ANSA1_N; p++) {
          out->mat[i][j].poly[p] =
              creal(a->mat[i][0].poly[p]) * creal(a->mat[i][0].poly[p]) +
              cimag(a->mat[i][0].poly[p]) * cimag(a->mat[i][0].poly[p]);
          for (k = 1; k < dim; k++) {
            out->mat[i][j].poly[p] =
                out->mat[i][j].poly[p] +
                creal(a->mat[i][k].poly[p]) * creal(a->mat[i][k].poly[p]) +
                cimag(a->mat[i][k].poly[p]) * cimag(a->mat[i][k].poly[p]);
          }
        }
      } else {
        for (p = 0; p < ANSA1_N; p++) {
          out->mat[i][j].poly[p] =
              a->mat[i][0].poly[p] * a_head->mat[j][0].poly[p];
          for (k = 1; k < dim; k++) {
            out->mat[i][j].poly[p] =
                out->mat[i][j].poly[p] +
                a->mat[i][k].poly[p] * a_head->mat[j][k].poly[p];
          }
        }
      }
    }
  }

  ansa_safe_free(a_head, sizeof(ANSA1_MAT_FFT));
  return 0;
}
