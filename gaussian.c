#include "gaussian.h"
#include <stdlib.h>
#include <math.h>

/* -------------------------------------------------------------------------
 * TODO (STUDENT): gaussian_elimination_solve
 *
 * Solve the p x p system:
 *
 *   XtX * beta = Xty
 *
 * using Gaussian elimination with partial pivoting, followed by back
 * substitution:
 *
 *   1. Build an augmented p x (p+1) matrix [XtX | Xty] (work on a local
 *      copy — do not modify XtX/Xty in place, you may want to keep them
 *      for the report).
 *   2. Forward elimination: for each pivot column k = 0..p-1,
 *        a. partial pivoting: find the row r >= k with the largest
 *           absolute value in column k, and swap rows k and r if r != k
 *           (this avoids dividing by a very small/zero pivot).
 *        b. eliminate column k from all rows below k by subtracting an
 *           appropriate multiple of row k.
 *   3. Back substitution: once the augmented matrix is in upper
 *      triangular form, solve for beta[p-1], beta[p-2], ..., beta[0]
 *      from the bottom row upward.
 *
 * XtX  : p x p, row-major (read-only)
 * Xty  : p (right-hand side, read-only)
 * beta : p (output, caller-allocated)
 * ---------------------------------------------------------------------- */
static double *build_augmented(const double *XtX, const double *Xty, int p) {
  int cols = p + 1;
  double *aug = malloc((size_t)p * cols * sizeof(double));

  for (int i = 0; i < p; i++) {
    for (int j = 0; j < p; j++) {
      aug[i * cols + j] = XtX[i * p + j];
    }
    aug[i * cols + p] = Xty[i];
  }

  return aug;
}

static void swap_rows(double *aug, int cols, int r1, int r2) {
  if (r1 == r2) return;
  for (int c = 0; c < cols; c++) {
    double tmp = aug[r1 * cols + c];
    aug[r1 * cols + c] = aug[r2 * cols + c];
    aug[r2 * cols + c] = tmp;
  }
}

/* Row update r -= factor * k over columns [c0, cols). restrict tells the
 * compiler rows r and k never overlap, so it vectorizes without the runtime
 * aliasing check (loop versioning) GCC inserted in the baseline. */
static inline void axpy_row(double *restrict dst, const double *restrict src,
                            double factor, int n) {
  for (int c = 0; c < n; c++) dst[c] -= factor * src[c];
}

static int pivot_row(const double *aug, int cols, int p, int k) {
  int piv = k;
  double best = fabs(aug[k * cols + k]);

  for (int r = k + 1; r < p; r++) {
    double val = fabs(aug[r * cols + k]);
    if (val > best) {
      best = val;
      piv = r;
    }
  }

  return piv;
}

void gaussian_elimination_solve(const double *XtX, const double *Xty,
                                double *beta, int p) {
  int cols = p + 1;
  double *aug = build_augmented(XtX, Xty, p);

  /* Forward elimination with partial pivoting */
  for (int k = 0; k < p; k++) {
    swap_rows(aug, cols, k, pivot_row(aug, cols, p, k));

    double pivot = aug[k * cols + k];
    for (int r = k + 1; r < p; r++) {
      double factor = aug[r * cols + k] / pivot;
      if (factor == 0.0) continue;
      axpy_row(aug + r * cols + k, aug + k * cols + k, factor, cols - k);
    }
  }

  /* Back substitution */
  for (int i = p - 1; i >= 0; i--) {
    double sum = aug[i * cols + p];
    for (int j = i + 1; j < p; j++) {
      sum -= aug[i * cols + j] * beta[j];
    }
    beta[i] = sum / aug[i * cols + i];
  }

  free(aug);
}

/* -------------------------------------------------------------------------
 * gauss_jordan_solve
 *
 * Alternative solver for XtX * beta = Xty using Gauss-Jordan elimination
 * with partial pivoting: each pivot row is normalized and used to eliminate
 * its column from *every* other row (above and below), leaving the
 * augmented matrix in reduced row-echelon form. beta is then read directly
 * off the last column, no back substitution needed.
 * ---------------------------------------------------------------------- */
void gauss_jordan_solve(const double *XtX, const double *Xty,
                        double *beta, int p) {
  int cols = p + 1;
  double *aug = build_augmented(XtX, Xty, p);

  for (int k = 0; k < p; k++) {
    swap_rows(aug, cols, k, pivot_row(aug, cols, p, k));

    double pivot = aug[k * cols + k];
    for (int c = k; c < cols; c++) {
      aug[k * cols + c] /= pivot;
    }

    for (int r = 0; r < p; r++) {
      if (r == k) continue;
      double factor = aug[r * cols + k];
      if (factor == 0.0) continue;
      axpy_row(aug + r * cols + k, aug + k * cols + k, factor, cols - k);
    }
  }

  for (int i = 0; i < p; i++) {
    beta[i] = aug[i * cols + p];
  }

  free(aug);
}

/* -------------------------------------------------------------------------
 * cholesky_solve (Task 2)
 *
 * XtX is symmetric positive definite, so it can be factorized as
 * XtX = L * L^T (Cholesky) with ~p^3/3 flops, half of Gaussian
 * elimination (~2p^3/3) and a third of Gauss-Jordan (~p^3), with no
 * pivoting needed. Then L z = Xty (forward) and L^T beta = z (backward).
 *
 * L is stored row-major in a p x p buffer; the inner products run over
 * contiguous rows of L. At -O3 GCC can only vectorize these reductions as
 * in-order ("fold-left") reductions, which keeps the exact FP summation
 * order but is slow; with -Ofast (-ffast-math) it reassociates the sum
 * into independent vector accumulators, which is why Cholesky benefits
 * from -Ofast much more than the other kernels.
 * ---------------------------------------------------------------------- */
void cholesky_solve(const double *XtX, const double *Xty,
                    double *beta, int p) {
  double *restrict L = calloc((size_t)p * p, sizeof(double));
  double *restrict z = malloc((size_t)p * sizeof(double));

  for (int i = 0; i < p; i++) {
    const double *restrict Li = L + (size_t)i * p;
    for (int j = 0; j <= i; j++) {
      const double *restrict Lj = L + (size_t)j * p;
      double s = XtX[(size_t)i * p + j];
      for (int k = 0; k < j; k++) s -= Li[k] * Lj[k];
      if (i == j)
        L[(size_t)i * p + i] = sqrt(s);
      else
        L[(size_t)i * p + j] = s / Lj[j];
    }
  }

  /* forward: L z = Xty */
  for (int i = 0; i < p; i++) {
    const double *restrict Li = L + (size_t)i * p;
    double s = Xty[i];
    for (int k = 0; k < i; k++) s -= Li[k] * z[k];
    z[i] = s / Li[i];
  }
  /* backward: L^T beta = z  (column access of L -> axpy form, row-wise) */
  for (int i = 0; i < p; i++) beta[i] = z[i];
  for (int i = p - 1; i >= 0; i--) {
    const double *restrict Li = L + (size_t)i * p;
    beta[i] /= Li[i];
    const double bi = beta[i];
    for (int k = 0; k < i; k++) beta[k] -= Li[k] * bi;
  }

  free(L);
  free(z);
}
