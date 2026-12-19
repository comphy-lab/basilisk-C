/**
# A solver for Hessenberg systems

An [Hessenberg
matrix](https://en.wikipedia.org/wiki/Hessenberg_matrix) is an "almost
triangular" matrix i.e. the sum of a triangular matrix and a
tridiagonal matrix.

The macros below solve $H x = b$ (`solve_hessenberg` / `solve_hessenberg_n`)
and simultaneous two-RHS systems $H x_1 = b_1$, $H x_2 = b_2$
(`solve_hessenberg2`) where $H$ is an upper Hessenberg matrix of rank $n$.
$H$ is given as a one-dimensional array where each matrix element is indexed
as $H_{ij} = H[in + j]$ and is not modified; the right-hand side vector(s)
are overwritten with the solution(s). Implemented as AST macros so arrays
inline directly without C pointer parameters (CPU-, MPI-, and `_GPU`
GLSL-safe).

## References

~~~bib
@book{henry1994,
  title={The shifted Hessenberg system solve computation},
  author={Henry, Greg},
  year={1994},
  publisher={Cornell Theory Center, Cornell University},
  url={https://pdfs.semanticscholar.org/df75/8d16317f246ac4049a1569b6f56510a4add7.pdf}
}
~~~
*/

macro solve_hessenberg_n (int n, double * H, double * x)
{
  {
    double _v[n], _c[n], _s[n];
    _v[0] = 1.;
    for (int _i = 0; _i < n; _i++)
      _v[_i] = H[n*(_i + 1) - 1];
    for (int _k = n - 1; _k >= 1; _k--) {
      double _a = H[_k*n + _k - 1];
      double _t = sqrt (sq(_v[_k]) + sq(_a));
      _c[_k] = _v[_k]/_t;
      _s[_k] = -_a/_t;
      x[_k] /= _c[_k]*_v[_k] - _s[_k]*_a;
      double _ykck = x[_k]*_c[_k], _yksk = x[_k]*_s[_k];
      for (int _l = 0; _l <= _k - 2; _l++) {
	_a = H[_l*n + _k - 1];
	x[_l] -= _ykck*_v[_l] - _yksk*_a;
	_v[_l] = _c[_k]*_a + _s[_k]*_v[_l];
      }
      _a = H[(_k - 1)*n + _k - 1];
      x[_k - 1] -= _ykck*_v[_k - 1] - _yksk*_a;
      _v[_k - 1] = _c[_k]*_a + _s[_k]*_v[_k - 1];
    }
    double _tau1 = x[0]/_v[0];
    for (int _k = 1; _k < n; _k++) {
      double _tau2 = x[_k];
      x[_k - 1] = _c[_k]*_tau1 - _s[_k]*_tau2;
      _tau1 = _c[_k]*_tau2 + _s[_k]*_tau1;
    }
    x[n - 1] = _tau1;
  }
}

#if LAYERS
macro solve_hessenberg (double * H, double * x)
{
  solve_hessenberg_n (nl, H, x);
}
#endif

macro solve_hessenberg2 (int n, double * H, double * x1, double * x2)
{
  {
    double _v[n], _c[n], _s[n];
    _v[0] = 1.;
    for (int _i = 0; _i < n; _i++)
      _v[_i] = H[n*(_i + 1) - 1];
    for (int _k = n - 1; _k >= 1; _k--) {
      double _a = H[_k*n + _k - 1];
      double _t = sqrt (sq(_v[_k]) + sq(_a));
      _c[_k] = _v[_k]/_t;
      _s[_k] = -_a/_t;
      double _inv = 1./(_c[_k]*_v[_k] - _s[_k]*_a);
      x1[_k] *= _inv;
      x2[_k] *= _inv;
      double _y1c = x1[_k]*_c[_k], _y1s = x1[_k]*_s[_k];
      double _y2c = x2[_k]*_c[_k], _y2s = x2[_k]*_s[_k];
      for (int _l = 0; _l <= _k - 2; _l++) {
	_a = H[_l*n + _k - 1];
	x1[_l] -= _y1c*_v[_l] - _y1s*_a;
	x2[_l] -= _y2c*_v[_l] - _y2s*_a;
	_v[_l] = _c[_k]*_a + _s[_k]*_v[_l];
      }
      _a = H[(_k - 1)*n + _k - 1];
      x1[_k - 1] -= _y1c*_v[_k - 1] - _y1s*_a;
      x2[_k - 1] -= _y2c*_v[_k - 1] - _y2s*_a;
      _v[_k - 1] = _c[_k]*_a + _s[_k]*_v[_k - 1];
    }
    double _t1 = x1[0]/_v[0], _u1 = x2[0]/_v[0];
    for (int _k = 1; _k < n; _k++) {
      double _t2 = x1[_k], _u2 = x2[_k];
      x1[_k - 1] = _c[_k]*_t1 - _s[_k]*_t2;
      _t1 = _c[_k]*_t2 + _s[_k]*_t1;
      x2[_k - 1] = _c[_k]*_u1 - _s[_k]*_u2;
      _u1 = _c[_k]*_u2 + _s[_k]*_u1;
    }
    x1[n - 1] = _t1;
    x2[n - 1] = _u1;
  }
}
