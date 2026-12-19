/**
# Tridiagonal linear solver (`tridiagonal.h`)

Solves the $n \times n$ tridiagonal system
$$
a_l x_{l-1} + b_l x_l + c_l x_{l+1} = \mathrm{rhs}_l, \qquad l = 0, \dots, n - 1,
$$
using the $O(n)$ Thomas algorithm (in-place on `b`, `rhs`, writing the
solution into `x`). Implemented as an AST macro so arrays inline directly
without C pointer parameters, keeping it CPU-, MPI-, and `_GPU` (GLSL) safe.
*/

macro solve_tridiagonal (int n, double * a, double * b, double * c,
			 double * rhs, double * x)
{
  for (int _l = 1; _l < n; _l++) {
    if (b[_l - 1] != 0.) {
      double _f = a[_l]/b[_l - 1];
      b[_l] -= _f*c[_l - 1];
      rhs[_l] -= _f*rhs[_l - 1];
    }
  }
  x[n - 1] = b[n - 1] != 0. ? rhs[n - 1]/b[n - 1] : 0.;
  for (int _l = n - 2; _l >= 0; _l--)
    x[_l] = b[_l] != 0. ? (rhs[_l] - c[_l]*x[_l + 1])/b[_l] : 0.;
}
