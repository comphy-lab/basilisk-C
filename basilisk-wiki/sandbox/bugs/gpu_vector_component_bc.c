/**
# Modifying a single component of a vector field applies wrong `top`/`bottom` BCs on GPU

In `src/grid/gpu/grid.h`, `boundary_top()` / `boundary_bottom()` look up
tangential boundary conditions on the sibling vector component `b = s.v.y`.
When a loop modifies only `u.x` (or `mg_solve()` relaxes `da = list_clone({u.x})`
inside `poisson(u.x, ...)` / `diffusion(u.x, ...)`), `u.y` is not in `s_output`,
so `setup_shader()`, `hash_external()`, `write_external()`, and `merge_external()`
do not bind or emit `u.y.boundary_top` / `u.y.boundary_bottom`. As a result,
`_attr_boundary_top` dispatches `u.x.boundary[top]` (`antisymmetry`, `u.n = 0`)
instead of `u.y.boundary[top]` (`symmetry`, `du.t/dn = 0`).

~~~bash
# CPU execution (passes: top_ghost = 1)
qcc -autolink -DCPU -O2 gpu_vector_component_bc.c -lm && ./a.out

# GPU execution (fails: top_ghost = -1)
qcc -autolink -O2 gpu_vector_component_bc.c -lm && ./a.out
~~~ */

#include "grid/gpu/multigrid.h"

int main()
{
#if CPU
  on_cpu = true;
#endif
  init_grid (16);
  vector u[];
  foreach()
    u.x[] = 1.;

  double top_ghost = 0.;
  foreach (reduction(+:top_ghost))
    if (y > L0 - Delta)
      top_ghost += u.x[0,1];
  top_ghost /= N;

  fprintf (stderr, "top_ghost = %g (expected 1)\n", top_ghost);
  assert (fabs (top_ghost - 1.) < 1e-6);
}
