/**
# Small dense linear solver (`dense_small.h`)

Solves a small $M \times M$ dense linear system $A x = b$ ($M \le
\text{DENSE\_SMALL\_MAX}$) by Gaussian elimination with partial pivoting.
Both `A` (row-major, stride `DENSE_SMALL_MAX`) and `b` are modified in-place,
with the solution returned in `b`.
*/

#ifndef DENSE_SMALL_MAX
# define DENSE_SMALL_MAX 8
#endif

static inline void solve_dense_small (int M,
				      double A[DENSE_SMALL_MAX][DENSE_SMALL_MAX],
				      double b[DENSE_SMALL_MAX])
{
  for (int k = 0; k < M; k++) {
    int piv = k;
    double maxv = fabs (A[k][k]);
    for (int r = k + 1; r < M; r++) {
      if (fabs (A[r][k]) > maxv) {
	maxv = fabs (A[r][k]);
	piv = r;
      }
    }
    if (piv != k) {
      for (int c = k; c < M; c++) {
	double tmp = A[k][c];
	A[k][c] = A[piv][c];
	A[piv][c] = tmp;
      }
      double tb = b[k];
      b[k] = b[piv];
      b[piv] = tb;
    }
    double diag = A[k][k];
    if (diag == 0.)
      continue;
    for (int r = k + 1; r < M; r++) {
      double f = A[r][k]/diag;
      A[r][k] = 0.;
      for (int c = k + 1; c < M; c++)
	A[r][c] -= f*A[k][c];
      b[r] -= f*b[k];
    }
  }
  for (int k = M - 1; k >= 0; k--) {
    double s = b[k];
    for (int c = k + 1; c < M; c++)
      s -= A[k][c]*b[c];
    b[k] = A[k][k] != 0. ? s/A[k][k] : 0.;
  }
}
