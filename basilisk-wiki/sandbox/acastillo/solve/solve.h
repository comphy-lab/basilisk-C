/**
# Helper macros to invert (linear) spatial operators

Drop-in replacement for upstream [`src/solve.h`](/src/solve.h) extending
[`solve()`](#solve) to multi-layer (`LAYERS`, `a.block == nl`) fields and
GPU (`-DSTRICT_GPU=1`, red-black Gauss--Seidel relaxation).

The macros below can be used to easily invert linear systems described
by stencils i.e.
$$
\mathcal{L}(a) = b
$$
For example, let us consider the Poisson equation
$$
\nabla^2 a = b
$$
where $a$ is unknown and $b$ is given. This can be discretised as

~~~literatec
(a[1] + a[-1] + a[0,1] + a[0,-1] - 4.*a[])/sq(Delta) = b[];
~~~

This can be solved using the [`solve()`](#solve) macro below and a
[multigrid solver](/src/poisson.h#mg_solve) with

~~~literatec
solve (a, (a[1] + a[-1] + a[0,1] + a[0,-1] - 4.*a[])/sq(Delta), b[]);
~~~

The macro can take the same optional arguments as
[`mg_solve()`](/src/poisson.h#mg_solve) to tune the multigrid solver, and
returns [multigrid statistics](/src/poisson.h#mgstats).

## Single unknown (1-layer and `nl`-layer fields, CPU and GPU)

Compared to upstream [`src/solve.h`](/src/solve.h):

1. Clones `_res` and `_da` via `list_clone ({a})` and wraps the residual and
   relaxation loops in `foreach_blockf (a)`, completing multi-layer (`LAYERS`)
   support without tripping `assert (clone.block == src.block)` when
   `a.block > 1`.
2. Uses `#if GAUSS_SEIDEL || _GPU` red-black parity relaxation with
   `point.i == 0 ||` (preserving `qcc`'s compile-time stencil pre-pass under
   `LAYERS` while remaining race-free at `level == 0` on multi-root GPU grids).
3. Aligns `boundary_level ({_da}, ...)` placement with `mg_cycle()`, avoiding
   one redundant ghost-cell sync per multigrid level per V-cycle. */

#include "poisson.h"

macro
mgstats solve (scalar a, double func, double rhs,
	       int nrelax = 4,
	       int minlevel = 0,
	       double tolerance = TOLERANCE)
{{
  mgstats _s = (mgstats){0};
  scalar _res = a.block > 1 ? new_block_scalar ("_res", "", a.block) : new_scalar ("_res");
  scalar * _lda = list_clone ({a});
  scalar _da = _lda[0];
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
      for (int l = _minlevel; l <= _maxlevel; l++) {
	if (l == _minlevel)
	  foreach_level_or_leaf (l)
	    foreach_blockf (_da)
	      _da[] = 0.;
	else {
	  boundary_level ({_da}, l - 1);
	  foreach_level (l)
	    foreach_blockf (_da)
	      _da[] = bilinear (point, _da);
	}
	for (int i = 0; i < _s.nrelax; i++) {
	  boundary_level ({_da}, l);
	  scalar a = _da;
#if GAUSS_SEIDEL || _GPU
	  for (int parity = 0; parity < 2; parity++)
	    foreach_level_or_leaf (l, nowarning)
# if dimension == 2
	      if (point.i == 0 || ((point.i + parity) % 2) != (point.j % 2))
# elif dimension == 3
	      if (point.i == 0 || ((point.i + point.j + point.k + parity) % 2))
# endif
#else
	  foreach_level_or_leaf (l, nowarning)
#endif
	    foreach_blockf (a) {
	      a[] = 0.;
	      double _n = _res[] - func, _d;
	      diagonalize(a)
		_d = func;
	      a[] = _n/_d;
	    }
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
    }
    if (_s.resa > tolerance) {
      if (_resb/_s.resa < 1.2 && _s.nrelax < 100)
	_s.nrelax++;
      else if (_resb/_s.resa > 10 && _s.nrelax > 2)
	_s.nrelax--;
    }
    _resb = _s.resa;
  }
  _s.minlevel = minlevel;
  if (_s.resa > tolerance)
    fprintf (stderr,
	     "src/solve.h:%d: warning: convergence for %s not reached after %d iterations\n"
	     "  res: %g nrelax: %d\n", LINENO, a.name,
	     _s.i, _s.resa, _s.nrelax),
      fflush (ferr);
  delete ({_res});
  delete (_lda), free (_lda);
  return _s;
}}

/**
## Multiple unknowns (CPU)

The `msolve()` macro below is preserved verbatim from upstream
[`src/solve.h`](/src/solve.h#msolve) for coupled multi-equation CPU systems. */

macro msolve (scalar * X, double * equations,
	      mgstats * mg = NULL,
	      int nrelax = 4,
	      int minlevel = 0,
	      double tolerance = 1e-3)
{{
  mgstats _s = (mgstats){0};
  _s.nrelax = nrelax;
  scalar * _list = (scalar *) X;
  scalar * _lres = list_clone (_list), * _lds = list_clone (_list), * _lrhs = list_clone (_list);
  int _len = list_len (_list);
  double _resb;

  {
    {...}
    double maxres = 0.;
    foreach (reduction(max:maxres)) {
      double * R = equations;
      int i = 0;
      for (scalar res in _lres) {
	res[] = R[i++];
	if (fabs (res[]) > maxres)
	  maxres = fabs (res[]);
      }
      scalar s, ds;
      for (s, ds in _list, _lds)
	ds[] = s[];
    }
    _resb = _s.resb = _s.resa = maxres;
  }

  int _maxlevel = grid->maxdepth;
  int _minlevel = min (minlevel, _maxlevel);
  reset (_list, 0.);
  for (int l = _minlevel; l <= _maxlevel; l++)
    foreach_level (l) {
      double * R = equations;
      int i = 0;
      for (scalar rhs in _lrhs)
	rhs[] = R[i++];
    }

  for (_s.i = 0; _s.i < NITERMAX && (_s.i < NITERMIN || _s.resa > tolerance); _s.i++) {

    for (scalar s in _list)
      for (int b = 0; b < nboundary; b++)
	s.boundary[b] = s.boundary_homogeneous[b];

    restriction (_lres);
    for (int _l = _minlevel; _l <= _maxlevel; _l++) {
      if (_l == _minlevel)
	foreach_level_or_leaf (_l)
	  for (scalar s in _list)
	    s[] = 0.;
      else
	foreach_level (_l)
	  for (scalar s in _list)
	    s[] = bilinear (point, s);
      boundary_level (_list, _l);

      for (int _iter = 0; _iter < _s.nrelax; _iter++) {
	foreach_level_or_leaf (_l) {

	  for (scalar _s in _list)
	    _s[] = 0.;
	  double * _R = equations, _D[_len][_len];

	  int _k = 0;
	  for (scalar _s in _list) {
	    _s[] = 1.;
	    double * _r = equations;
	    for (int j = 0; j < _len; j++)
	      _D[_k][j] = _r[j] - _R[j];
	    _s[] = 0.; _k++;
	  }

	  _k = 0;
	  scalar rhs, res;
	  for (rhs, res in _lrhs, _lres)
	    _R[_k++] += res[] - rhs[];

	  if (_len == 1) {
	    scalar x0 = _list[0];
	    assert (_D[0][0] != 0.);
	    x0[] = - _R[0]/_D[0][0];
	  }
	  else if (_len == 2) {
	    double det = _D[0][0]*_D[1][1] - _D[0][1]*_D[1][0];
	    assert (det != 0.);
	    scalar x0 = _list[0], x1 = _list[1];
	    x0[] = (_D[1][0]*_R[1] - _D[1][1]*_R[0])/det;
	    x1[] = (_D[0][1]*_R[0] - _D[0][0]*_R[1])/det;
	  }
	  else
	    assert (false); // not implemented yet
	}
	boundary_level (_list, _l);
      }
    }

    foreach() {
      scalar s, ds;
      for (s, ds in _list, _lds)
	s[] += ds[], ds[] = s[];
    }
    {
      scalar s, ds;
      for (s, ds in _list, _lds)
	for (int b = 0; b < nboundary; b++)
	  s.boundary[b] = ds.boundary[b];
    }

    {...}
    double maxres = 0.;
    foreach (reduction(max:maxres)) {
      double * _R = equations;
      int i = 0;
      for (scalar res in _lres) {
	res[] = _R[i++];
	if (fabs (res[]) > maxres)
	  maxres = fabs (res[]);
      }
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

  _s.minlevel = minlevel;
  if (_s.resa > tolerance) {
    fprintf (stderr, "src/solve.h:%d: warning: convergence for {", LINENO);
    for (scalar a in _list)
      fprintf (stderr, "%s%s", a.name, --_len ? "," : "");
    fprintf (stderr, "} not reached after %d iterations\n"
	     "  res: %g nrelax: %d\n",
	     _s.i, _s.resa, _s.nrelax);
    fflush (stderr);
  }
  delete (_lres), free (_lres);
  delete (_lds), free (_lds);
  delete (_lrhs), free (_lrhs);
  if (((long)mg) + 1 != 1) // just to avoid a warning
    *mg = _s;
}}
