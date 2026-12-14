/**
# `implicit_horizontal_diffusion()` fails for `nl > 1` in multilayer solver

`src/layered/diffusion.h` calls `poisson (s, b, alpha, lambda)` on the
`nl`-layer field `s` (`s.block == nl`) inside an outer `foreach_layer()` loop
(`_layer = 0 .. nl - 1`). Because `src/grid/stencils.h:108` gates automatic
boundary updates on `if (_layer == 0 || s.block == 1)`, `_layer == 0` exits
`mg_solve()` with `s` marked clean and `_layer >= 1` never updates `s`'s ghost
cells between V-cycles (nor marks `s` dirty on exit).

Below, two identical decoupled layers diffuse the same `cos(2*pi*x)` mode on a
periodic domain; layer 1 diverges from layer 0 near the periodic boundary. */

#include "grid/multigrid1D.h"
#include "layered/hydro.h"
#include "layered/diffusion.h"

int main()
{
  periodic (right);
  nl = 2;
  TOLERANCE = 1e-12;
  init_grid (64);

  h = new scalar[nl];
  hf = new face vector[nl];
  scalar s = new scalar[nl];

  foreach()
    foreach_layer() {
      h[] = 1.;
      s[] = cos (2.*pi*x/L0);
    }
  foreach_face()
    foreach_layer()
      hf.x[] = 1.;

  for (int i = 0; i < 10; i++)
    implicit_horizontal_diffusion ({s}, 0.01, 1e-3);

  double diff = 0.;
  foreach()
    diff = max (diff, fabs (s[0,0,1] - s[0,0,0]));

  fprintf (stderr, "max|s[l=1] - s[l=0]| = %g (expected 0)\n", diff);
  assert (diff < 1e-10);
}
