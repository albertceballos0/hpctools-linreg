#include <stdlib.h>
#include <string.h>
#include "gemm.h"

/* -------------------------------------------------------------------------
 * compute_XtX (optimized, Task 2)
 *
 * XtX = X^T * X, X is N x p row-major, XtX is p x p row-major.
 *
 * Changes with respect to the baseline (a-b-i loop order):
 *  1. Loop interchange to i-a-b: XtX += x_i^T x_i (rank-1 update per row of
 *     X). The innermost loop now walks X[i][b] and XtX[a][b] with unit
 *     stride, so it is contiguous and auto-vectorizable (no reduction).
 *  2. Symmetry: XtX is symmetric, so only the upper triangle (b >= a) is
 *     computed and mirrored at the end -> ~half of the flops.
 *  3. Blocking on the rows of XtX (BA rows at a time): the BA x p strip of
 *     XtX being updated stays in L2 while all N rows of X stream through,
 *     instead of sweeping the whole p x p matrix (32 MB for p=2000) for
 *     every row of X.
 *  4. Unroll by 4 on i: each XtX[a][b] is loaded/stored once per 4 rows of
 *     X, cutting load/store traffic on XtX by 4x (register reuse).
 *  5. restrict-qualified pointers so the compiler needs no aliasing checks.
 * ---------------------------------------------------------------------- */
#ifndef BA
#define BA 32
#endif

void compute_XtX(const double X[], double XtX[], int N, int p) {
  const double *restrict Xr = X;
  double *restrict C = XtX;

  memset(C, 0, (size_t)p * p * sizeof(double));

  for (int a0 = 0; a0 < p; a0 += BA) {
    int a1 = (a0 + BA < p) ? a0 + BA : p;
    int i = 0;
    for (; i + 3 < N; i += 4) {
      const double *restrict x0 = Xr + (size_t)(i + 0) * p;
      const double *restrict x1 = Xr + (size_t)(i + 1) * p;
      const double *restrict x2 = Xr + (size_t)(i + 2) * p;
      const double *restrict x3 = Xr + (size_t)(i + 3) * p;
      for (int a = a0; a < a1; a++) {
        const double s0 = x0[a], s1 = x1[a], s2 = x2[a], s3 = x3[a];
        double *restrict c = C + (size_t)a * p;
        for (int b = a; b < p; b++) {
          c[b] += s0 * x0[b] + s1 * x1[b] + s2 * x2[b] + s3 * x3[b];
        }
      }
    }
    for (; i < N; i++) {
      const double *restrict x0 = Xr + (size_t)i * p;
      for (int a = a0; a < a1; a++) {
        const double s0 = x0[a];
        double *restrict c = C + (size_t)a * p;
        for (int b = a; b < p; b++) {
          c[b] += s0 * x0[b];
        }
      }
    }
  }

  /* mirror upper triangle into lower triangle */
  for (int a = 0; a < p; a++)
    for (int b = 0; b < a; b++)
      C[(size_t)a * p + b] = C[(size_t)b * p + a];
}
