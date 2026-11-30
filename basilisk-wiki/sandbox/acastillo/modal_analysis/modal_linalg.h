/**
# Small Dense Linear Algebra (GSL Wrappers)

Thin wrappers around the GNU Scientific Library ([Galassi et al. (2009)](#galassi2009))
for the small reduced matrices ($r \sim 10\text{--}40$) that arise inside
`pod_core.h` and `dmd_core.h`:

- `modal_jacobi_sym()`: symmetric eigendecomposition ($A = V \operatorname{diag}(d) V^\top$)
  via `gsl_eigen_symmv()`.
- `modal_jacobi_svd()`: thin SVD ($K = U \operatorname{diag}(S) W^\top$, $m \ge n$)
  via `gsl_linalg_SV_decomp_jacobi()`.
- `modal_eig_nonsym()`: real non-symmetric eigendecomposition
  ($K W = W \operatorname{diag}(w_r + i w_i)$) via `gsl_eigen_nonsymmv()`.
- `modal_csolve()`: regularized complex linear solve $(A + \varepsilon I) x = b$
  via `gsl_linalg_complex_LU_solve()`.
*/

#ifndef MODAL_LINALG_H
#define MODAL_LINALG_H

#include <gsl/gsl_cblas.h>
#include <gsl/gsl_complex.h>
#include <gsl/gsl_complex_math.h>
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_linalg.h>
#pragma autolink -lgsl -lgslcblas

// Smith's overflow-safe complex division z = x / y
static inline void _modal_cdiv (double xr, double xi, double yr, double yi,
                                double * zr, double * zi)
{
  gsl_complex z = gsl_complex_div (gsl_complex_rect (xr, xi),
                                   gsl_complex_rect (yr, yi));
  *zr = GSL_REAL (z);
  *zi = GSL_IMAG (z);
}

// Symmetric eigendecomposition A = V diag(d) V^T with eigenvalues sorted descending
static inline void modal_jacobi_sym (int n, double ** A, double * d, double ** V)
{
  gsl_matrix * m = gsl_matrix_alloc (n, n);
  gsl_vector * eval = gsl_vector_alloc (n);
  gsl_matrix * evec = gsl_matrix_alloc (n, n);
  gsl_eigen_symmv_workspace * w = gsl_eigen_symmv_alloc (n);

  for (int i = 0; i < n; i++)
    for (int j = 0; j < n; j++)
      gsl_matrix_set (m, i, j, A[i][j]);

  gsl_eigen_symmv (m, eval, evec, w);
  gsl_eigen_symmv_sort (eval, evec, GSL_EIGEN_SORT_VAL_DESC);

  for (int i = 0; i < n; i++) {
    d[i] = gsl_vector_get (eval, i);
    for (int j = 0; j < n; j++)
      V[i][j] = gsl_matrix_get (evec, i, j);
  }

  gsl_eigen_symmv_free (w);
  gsl_matrix_free (m);
  gsl_vector_free (eval);
  gsl_matrix_free (evec);
}

// One-sided Jacobi SVD K = U diag(S) W^T (m >= n), S sorted descending
static inline void modal_jacobi_svd (int m, int n, double ** K, double * S, double ** W)
{
  gsl_matrix * a = gsl_matrix_alloc (m, n);
  gsl_matrix * v = gsl_matrix_alloc (n, n);
  gsl_vector * s = gsl_vector_alloc (n);

  for (int i = 0; i < m; i++)
    for (int j = 0; j < n; j++)
      gsl_matrix_set (a, i, j, K[i][j]);

  gsl_linalg_SV_decomp_jacobi (a, v, s);

  for (int j = 0; j < n; j++) {
    S[j] = gsl_vector_get (s, j);
    for (int i = 0; i < n; i++)
      W[i][j] = gsl_matrix_get (v, i, j);
  }

  gsl_matrix_free (a);
  gsl_matrix_free (v);
  gsl_vector_free (s);
}

// Non-symmetric real eigendecomposition K W = W diag(wr + i*wi)
static inline void modal_eig_nonsym (int nn, double ** K_in,
                                     double * wr, double * wi,
                                     double ** vr, double ** vi)
{
  gsl_matrix * m = gsl_matrix_alloc (nn, nn);
  gsl_vector_complex * eval = gsl_vector_complex_alloc (nn);
  gsl_matrix_complex * evec = gsl_matrix_complex_alloc (nn, nn);
  gsl_eigen_nonsymmv_workspace * w = gsl_eigen_nonsymmv_alloc (nn);

  for (int i = 0; i < nn; i++)
    for (int j = 0; j < nn; j++)
      gsl_matrix_set (m, i, j, K_in[i][j]);

  gsl_eigen_nonsymmv (m, eval, evec, w);

  for (int j = 0; j < nn; j++) {
    gsl_complex lj = gsl_vector_complex_get (eval, j);
    wr[j] = GSL_REAL (lj);
    wi[j] = GSL_IMAG (lj);
    for (int i = 0; i < nn; i++) {
      gsl_complex vij = gsl_matrix_complex_get (evec, i, j);
      vr[i][j] = GSL_REAL (vij);
      vi[i][j] = GSL_IMAG (vij);
    }
  }

  gsl_eigen_nonsymmv_free (w);
  gsl_matrix_free (m);
  gsl_vector_complex_free (eval);
  gsl_matrix_complex_free (evec);
}

// Regularized complex linear solve (A + reg*I) x = b via LU factorization
static inline void modal_csolve (int n, double ** Ar_in, double ** Ai_in,
                                 const double * br_in, const double * bi_in,
                                 double * xr, double * xi)
{
  gsl_matrix_complex * a = gsl_matrix_complex_alloc (n, n);
  gsl_vector_complex * b = gsl_vector_complex_alloc (n);
  gsl_vector_complex * x = gsl_vector_complex_alloc (n);
  gsl_permutation * p = gsl_permutation_alloc (n);

  double diag_max = 0.;
  for (int i = 0; i < n; i++)
    diag_max = max (diag_max, fabs (Ar_in[i][i]));
  double reg = 1e-13*max (diag_max, 1e-30);

  for (int i = 0; i < n; i++) {
    gsl_vector_complex_set (b, i, gsl_complex_rect (br_in[i], bi_in[i]));
    for (int j = 0; j < n; j++) {
      double re = Ar_in[i][j] + (i == j ? reg : 0.);
      gsl_matrix_complex_set (a, i, j, gsl_complex_rect (re, Ai_in[i][j]));
    }
  }

  int signum = 0;
  gsl_linalg_complex_LU_decomp (a, p, &signum);
  gsl_linalg_complex_LU_solve (a, p, b, x);

  for (int i = 0; i < n; i++) {
    gsl_complex xi_val = gsl_vector_complex_get (x, i);
    xr[i] = GSL_REAL (xi_val);
    xi[i] = GSL_IMAG (xi_val);
  }

  gsl_permutation_free (p);
  gsl_matrix_complex_free (a);
  gsl_vector_complex_free (b);
  gsl_vector_complex_free (x);
}

#endif // MODAL_LINALG_H

/**

# References

~~~bib

@book{galassi2009,
  title={GNU Scientific Library Reference Manual},
  author={Galassi, Mark and Davies, Jim and Theiler, James and Gough, Brian and Jungman, Gerard and Alken, Patrick and Booth, Michael and Rossi, Fabrice},
  edition={3rd},
  year={2009},
  publisher={Network Theory Ltd.}
}

~~~
*/
