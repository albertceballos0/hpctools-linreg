#include <string.h>
#include "gemv.h"

/* -------------------------------------------------------------------------
 * compute_Xty (optimized, Task 2)
 *
 * Xty = X^T * y. Baseline walked X by columns (stride p). Here the loop is
 * interchanged to i-a: Xty += y[i] * x_i, so X is read row by row with unit
 * stride (one single streaming pass over X) and the inner loop is an
 * AXPY that vectorizes without needing reassociation (-ffast-math).
 * ---------------------------------------------------------------------- */
void compute_Xty(const double X[], const double y[], double Xty[],
                 int N, int p) {
  const double *restrict Xr = X;
  double *restrict out = Xty;

  memset(out, 0, (size_t)p * sizeof(double));
  for (int i = 0; i < N; i++) {
    const double yi = y[i];
    const double *restrict xi = Xr + (size_t)i * p;
    for (int a = 0; a < p; a++) {
      out[a] += yi * xi[a];
    }
  }
}
