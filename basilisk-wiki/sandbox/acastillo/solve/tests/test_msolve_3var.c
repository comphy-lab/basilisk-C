/**
# 3-unknown coupled screened-Poisson test for `msolve()`

Tests `msolve()` in [`acastillo/solve/solve.h`](acastillo/solve/solve.h) with
$M = 3$ coupled unknowns using `solve_dense_small()`:

1. **Asymmetric 3-field screened Poisson** $-\nabla^2 \mathbf{q} + \mathbf{A}\mathbf{q} = \mathbf{f}$
   on a periodic 2D box $[0, 1]^2$ with manufactured trigonometric solutions across
   $N = 16, 32, 64$ — verifies 2nd-order spatial convergence and mesh-independent
   multigrid V-cycles.
2. **Cyclically permuted equations** `(eq1, eq2, eq0)` so the dominant
   $-\nabla^2$ entries sit off the diagonal of the local $3\times 3$ block,
   exercising partial pivoting in `solve_dense_small()`.
*/

#include "grid/multigrid.h"
#include "acastillo/solve/solve.h"

static const double A[3][3] = {
  {  4.0,  1.5, -0.8 },
  { -0.6,  5.0,  2.1 },
  {  1.2, -1.7,  3.0 }
};

static inline double u_ex (double x, double y) { return sin (2.*pi*x)*sin (2.*pi*y); }
static inline double v_ex (double x, double y) { return cos (2.*pi*x)*sin (2.*pi*y); }
static inline double w_ex (double x, double y) { return sin (2.*pi*x)*cos (2.*pi*y); }

#define lap(s) ((s[1] + s[-1] + s[0,1] + s[0,-1] - 4.*s[])/sq(Delta))

static double run_case (int n, bool permute, int * iters)
{
  init_grid (n);
  scalar u[], v[], w[], f0[], f1[], f2[];
  double lam = 8.*sq(pi); // -lap(u_ex) = 8*pi^2 * u_ex
  foreach() {
    double ue = u_ex (x, y), ve = v_ex (x, y), we = w_ex (x, y);
    f0[] = lam*ue + A[0][0]*ue + A[0][1]*ve + A[0][2]*we;
    f1[] = lam*ve + A[1][0]*ue + A[1][1]*ve + A[1][2]*we;
    f2[] = lam*we + A[2][0]*ue + A[2][1]*ve + A[2][2]*we;
    u[] = v[] = w[] = 0.;
  }

  mgstats mg;
  if (!permute) {
    msolve ({u, v, w}, {
      -lap(u) + A[0][0]*u[] + A[0][1]*v[] + A[0][2]*w[] - f0[],
      -lap(v) + A[1][0]*u[] + A[1][1]*v[] + A[1][2]*w[] - f1[],
      -lap(w) + A[2][0]*u[] + A[2][1]*v[] + A[2][2]*w[] - f2[]
    }, mg = &mg, tolerance = 1e-10);
  }
  else {
    msolve ({u, v, w}, {
      -lap(v) + A[1][0]*u[] + A[1][1]*v[] + A[1][2]*w[] - f1[],
      -lap(w) + A[2][0]*u[] + A[2][1]*v[] + A[2][2]*w[] - f2[],
      -lap(u) + A[0][0]*u[] + A[0][1]*v[] + A[0][2]*w[] - f0[]
    }, mg = &mg, tolerance = 1e-10);
  }

  double emax = 0.;
  foreach (reduction(max:emax)) {
    double eu = fabs (u[] - u_ex (x, y));
    double ev = fabs (v[] - v_ex (x, y));
    double ew = fabs (w[] - w_ex (x, y));
    if (eu > emax) emax = eu;
    if (ev > emax) emax = ev;
    if (ew > emax) emax = ew;
  }
  *iters = mg.i;
  return emax;
}

int main()
{
  L0 = 1.;
  origin (0., 0.);
  periodic (right);
  periodic (top);

  double err[3];
  int idx = 0;
  for (int n = 16; n <= 64; n *= 2) {
    int it = 0;
    err[idx] = run_case (n, false, &it);
    fprintf (stderr, "N=%d  Linf=%.3e  iters=%d\n", n, err[idx], it);
    assert (it <= 15);
    idx++;
  }
  assert (err[0]/err[1] > 3.8);
  assert (err[1]/err[2] > 3.8);
  assert (err[2] < 2e-3);

  int it_p = 0;
  double err_p = run_case (32, true, &it_p);
  fprintf (stderr, "N=32 (permuted/pivoting)  Linf=%.3e  iters=%d\n", err_p, it_p);
  assert (it_p <= 15);
  assert (fabs (err_p - err[1]) < 1e-9);
  return 0;
}
