/**
# Multigrid relaxation traversal (`relax.h`)

Provides the AST macro `foreach_relax (lev)` for uniform Gauss--Seidel
relaxation across CPU, MPI, and `_GPU` (red-black parity traversal in 1D,
2D, and 3D, with `point.i == 0 ||` preserving `qcc`'s compile-time stencil
pre-pass under `LAYERS` while remaining race-free on multi-root GPU grids).
*/

macro foreach_relax (int lev)
{
#if GAUSS_SEIDEL || _GPU
  for (int _parity = 0; _parity < 2; _parity++)
    foreach_level_or_leaf (lev, nowarning)
# if dimension == 1
      if (point.i == 0 || ((point.i + _parity) % 2))
# elif dimension == 2
      if (point.i == 0 || ((point.i + _parity) % 2) != (point.j % 2))
# elif dimension == 3
      if (point.i == 0 || ((point.i + point.j + point.k + _parity) % 2))
# endif
      {...}
#else
  foreach_level_or_leaf (lev, nowarning)
    {...}
#endif
}
