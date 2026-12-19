/**
# Stencil-entry diagonalization and vertical-column multigrid solver

Extends Basilisk's built-in `diagonalize(a)` to arbitrary stencil offsets
`(dk, dl, dm)` on CPU via block-scoped `const int` shadowing of `val_diagonal`
(zero changes to `qcc`, compile-time constant folded, OpenMP/MPI/dimension-safe),
and provides [`solve_column()`](#solve_column) for anisotropic / multilayer
elliptic systems with tridiagonal vertical coupling on both CPU and `_GPU`
(using 3-color vertical probing under `_GPU` where `val_diagonal` is hardcoded
in the shader generator).
*/

#include "poisson.h"
#include "acastillo/solve/tridiagonal.h"
#include "acastillo/solve/relax.h"

#if !_GPU
static const int _diag_k = 0, _diag_l = 0, _diag_m = 0;
@undef val_diagonal
@define val_diagonal(a,k,l,m) ((k) == _diag_k && (l) == _diag_l && (m) == _diag_m)

macro diagonalize_at (scalar a, int dk = 0, int dl = 0, int dm = 0)
{
  {
    const int _diag_k = dk, _diag_l = dl, _diag_m = dm;
    NOT_UNUSED (_diag_k); NOT_UNUSED (_diag_l); NOT_UNUSED (_diag_m);
    diagonalize (a)
      {...}
  }
}
#endif

macro mgstats solve_column (scalar a, double func, double rhs,
			    int nrelax = 4,
			    int minlevel = 0,
			    double tolerance = TOLERANCE)
{
  mgstats _s = (mgstats){0};
  scalar _res = a.block > 1 ? new_block_scalar ("_res", "", a.block) : new_scalar ("_res");
  scalar _da  = a.block > 1 ? new_block_scalar ("_da",  "", a.block) : new_scalar ("_da");
  scalar_clone (_da, a);
  foreach_dimension()
    if (_da.v.x.i == a.i)
      _da.v.x.i = _da.i;
  for (int b = 0; b < nboundary; b++)
    _da.boundary[b] = _da.boundary_homogeneous[b];
  _s.nrelax = nrelax;
  double _resb;
  {
    double maxres = 0.;
    foreach (reduction(max:maxres))
      foreach_blockf (a) {
	_res[] = rhs - func;
	if (fabs (_res[]) > maxres)
	  maxres = fabs (_res[]);
      }
    _resb = _s.resb = _s.resa = maxres;
  }
  for (_s.i = 0; _s.i < NITERMAX && (_s.i < NITERMIN || _s.resa > tolerance); _s.i++) {
    {
      restriction ({_res});
      int _maxlevel = grid->maxdepth;
      int _minlevel = min (minlevel, _maxlevel);
      for (int _l = _minlevel; _l <= _maxlevel; _l++) {
	if (_l == _minlevel)
	  foreach_level_or_leaf (_l)
	    foreach_blockf (_da)
	      _da[] = 0.;
	else
	  foreach_level (_l)
	    foreach_blockf (_da)
	      _da[] = bilinear (point, _da);
	boundary_level ({_da}, _l);
	for (int _it = 0; _it < _s.nrelax; _it++) {
	  scalar a = _da;
	  foreach_relax (_l) {
	    double _sub[nl], _diag[nl], _sup[nl], _r[nl], _x[nl];
#if _GPU
	    double _f0[nl];
	    double _one = 1.;
	    dimensional (_one = a[]);
	    foreach_layer()
	      a[] = 0.;
	    foreach_layer() {
	      int _k = point.l;
	      _f0[_k] = func;
	      _r[_k] = _res[] - _f0[_k];
	      _sub[_k] = 0.;
	      _diag[_k] = 0.;
	      _sup[_k] = 0.;
	    }
	    for (int _p = 0; _p < 3; _p++) {
	      foreach_layer()
		a[] = (point.l % 3 == _p) ? _one : 0.;
	      foreach_layer() {
		int _k = point.l;
		double _df = (func - _f0[_k])/_one;
		if (_k % 3 == _p)
		  _diag[_k] = _df;
		else if (_k > 0 && (_k - 1) % 3 == _p)
		  _sub[_k] = _df;
		else if (_k < nl - 1 && (_k + 1) % 3 == _p)
		  _sup[_k] = _df;
	      }
	    }
#else
	    foreach_layer()
	      a[] = 0.;
	    foreach_layer() {
	      int _k = point.l;
	      _r[_k] = _res[] - func;
	      diagonalize_at (a, 0, 0, -1) _sub[_k]  = func;
	      diagonalize_at (a, 0, 0,  0) _diag[_k] = func;
	      diagonalize_at (a, 0, 0, +1) _sup[_k]  = func;
	    }
#endif
	    solve_tridiagonal (nl, _sub, _diag, _sup, _r, _x);
	    foreach_layer()
	      a[] = _x[point.l];
	  }
	  boundary_level ({_da}, _l);
	}
      }
      foreach()
	foreach_blockf (a)
	  a[] += _da[];
    }
    {
      double maxres = 0.;
      foreach (reduction(max:maxres))
	foreach_blockf (a) {
	  _res[] = rhs - func;
	  if (fabs (_res[]) > maxres)
	    maxres = fabs (_res[]);
	}
      _s.resa = maxres;
      if (_s.resa > tolerance) {
	if (_resb/_s.resa < 1.2 && _s.nrelax < 100)
	  _s.nrelax++;
	else if (_resb/_s.resa > 10 && _s.nrelax > 2)
	  _s.nrelax--;
      }
      _resb = _s.resa;
    }
  }
  _s.minlevel = minlevel;
  if (_s.resa > tolerance)
    fprintf (ferr,
	     "solve_column.h:%d: warning: convergence for %s not reached after %d iterations\n"
	     "  res: %g nrelax: %d\n", LINENO, a.name,
	     _s.i, _s.resa, _s.nrelax),
      fflush (ferr);
  delete ({_res, _da});
  return _s;
}
