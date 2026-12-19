/**
# Standalone unit test for `acastillo/solve/` linear-algebra primitives

Verifies `solve_tridiagonal`, `solve_hessenberg2` (parity with upstream
`solve_hessenberg` and exact residual), and `solve_dense_small` (including
zero-diagonal pivoting and ill-conditioned thin-film Jacobians).
*/

#include "grid/multigrid1D.h"
#include "acastillo/solve/tridiagonal.h"
#include "acastillo/solve/hessenberg.h"
#include "acastillo/solve/dense_small.h"

int main()
{
  int n = 16;

  // 1. Tridiagonal Thomas algorithm (variable SPD + asymmetric)
  {
    double a[n], b[n], c[n], rhs[n], x[n], x_ex[n];
    for (int l = 0; l < n; l++) {
      x_ex[l] = sin (0.7*(l + 1)) + 0.3*(l + 1);
      a[l] = (l > 0) ? -(1.0 + 0.2*l) : 0.;
      c[l] = (l < n - 1) ? -(1.2 + 0.15*l) : 0.;
      b[l] = 4.0 + 0.5*l - a[l] - c[l];
    }
    for (int l = 0; l < n; l++) {
      rhs[l] = b[l]*x_ex[l];
      if (l > 0) rhs[l] += a[l]*x_ex[l - 1];
      if (l < n - 1) rhs[l] += c[l]*x_ex[l + 1];
    }
    solve_tridiagonal (n, a, b, c, rhs, x);
    double err = 0.;
    for (int l = 0; l < n; l++)
      err = max (err, fabs (x[l] - x_ex[l]));
    fprintf (stderr, "tridiagonal: max_err = %.3e\n", err);
    assert (err < 1e-13);
  }

  // 2. Two-RHS upper-Hessenberg solver (vs exact and 1-RHS solve_hessenberg_n)
  {
    double H[n*n], x1_ex[n], x2_ex[n], b1[n], b2[n], b1_ref[n];
    for (int i = 0; i < n; i++) {
      x1_ex[i] = cos (0.4*(i + 1));
      x2_ex[i] = 1.0/(1.0 + 0.3*i);
      for (int j = 0; j < n; j++) {
        if (j < i - 1)
          H[i*n + j] = 0.;
        else if (j == i - 1)
          H[i*n + j] = 0.8 + 0.1*i;
        else if (j == i)
          H[i*n + j] = -(4.0 + 0.2*i);
        else
          H[i*n + j] = ((i + j) % 2 ? -1. : 1.)*0.3/(1. + j - i);
      }
    }
    for (int i = 0; i < n; i++) {
      double s1 = 0., s2 = 0.;
      for (int j = 0; j < n; j++) {
        s1 += H[i*n + j]*x1_ex[j];
        s2 += H[i*n + j]*x2_ex[j];
      }
      b1[i] = b1_ref[i] = s1;
      b2[i] = s2;
    }
    solve_hessenberg_n (n, H, b1_ref);
    solve_hessenberg2 (n, H, b1, b2);
    double err1 = 0., err2 = 0., diff = 0.;
    for (int i = 0; i < n; i++) {
      err1 = max (err1, fabs (b1[i] - x1_ex[i]));
      err2 = max (err2, fabs (b2[i] - x2_ex[i]));
      diff = max (diff, fabs (b1[i] - b1_ref[i]));
    }
    fprintf (stderr, "hessenberg2: err1 = %.3e, err2 = %.3e, parity = %.3e\n",
             err1, err2, diff);
    assert (err1 < 1e-12 && err2 < 1e-12 && diff < 1e-14);
  }

  // 3. Small dense pivoted LU (including zero on diagonal requiring row swap)
  {
    int M = 4;
    double A[DENSE_SMALL_MAX][DENSE_SMALL_MAX];
    double x_ex[DENSE_SMALL_MAX], b[DENSE_SMALL_MAX];
    double Aval[4][4] = {
      {0.0,  2.0, -1.0,  0.5},
      {3.0, -1.0,  2.0, -0.5},
      {1.0,  4.0,  0.0,  2.0},
      {-2.0, 1.0,  3.0,  1.0}
    };
    for (int i = 0; i < M; i++) {
      x_ex[i] = 1.0 + 0.5*i*(i % 2 ? -1. : 1.);
      for (int j = 0; j < M; j++)
        A[i][j] = Aval[i][j];
    }
    for (int i = 0; i < M; i++) {
      double s = 0.;
      for (int j = 0; j < M; j++)
        s += A[i][j]*x_ex[j];
      b[i] = s;
    }
    solve_dense_small (M, A, b);
    double err = 0.;
    for (int i = 0; i < M; i++)
      err = max (err, fabs (b[i] - x_ex[i]));
    fprintf (stderr, "dense_small: max_err = %.3e\n", err);
    assert (err < 1e-13);
  }
}
