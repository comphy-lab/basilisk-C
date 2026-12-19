/**
# Unsplit anisotropic multilayer Helmholtz benchmark: `solve()` vs `solve_column()`

Solves the unsplit 2D ($x, z$) implicit viscous / screened-Poisson equation:
$$
h_l\,u_l - \nu\,\Delta t\left[
  \partial_x(h_l\,\partial_x u_l) + \partial_z(\partial_z u)\big|_l
\right] = f_l
$$
on $x \in [0, L]$ (periodic), $z \in [0, H]$ with no-slip walls $u(x, 0) = u(x, H) = 0$
and exact manufactured solution $u_{\text{ex}}(x, z) = \cos(2\pi x/L)\sin(\pi z/H)$.

Compares pointwise `solve()` (`diagonalize(u)`) against vertical-line
`solve_column()` (`diagonalize_at` + `solve_tridiagonal`) across aspect ratios
$H/L \in \{1.0, 0.1, 0.01\}$, uniform vs. geometrically stretched layers, and
horizontal/vertical refinement.
*/

#include "grid/multigrid1D.h"
#include "layered/hydro.h"
#include "acastillo/solve/solve.h"
#include "acastillo/solve/solve_column.h"

double H_tot = 1.;
double nu_dt = 0.05;

static double u_exact (double x, double z)
{
  return cos (2.*pi*x/L0)*sin (pi*z/H_tot);
}

#define _visc_op(s) (                                                    \
  h[]*s[]                                                                \
  - nu_dt*(0.5*(h[1] + h[])*(s[1] - s[])                                 \
           - 0.5*(h[] + h[-1])*(s[] - s[-1]))/sq(Delta)                  \
  - nu_dt*(point.l < nl - 1                                              \
           ? 2.*(s[0,0,1] - s[])/(h[0,0,1] + h[])                        \
           : -2.*s[]/h[])                                                \
  + nu_dt*(point.l > 0                                                   \
           ? 2.*(s[] - s[0,0,-1])/(h[] + h[0,0,-1])                      \
           :  2.*s[]/h[])                                                \
)

static void setup_beta (double * bet, int n, double rmin)
{
  if (rmin >= 1. || n < 2) {
    for (int l = 0; l < n; l++)
      bet[l] = 1./n;
    return;
  }
  double target = rmin/n;
  double lo = 1. + 1e-12, hi = 2.;
  while ((hi - 1.)/(pow (hi, n) - 1.) > target)
    hi *= 2.;
  for (int it = 0; it < 60; it++) {
    double mid = 0.5*(lo + hi);
    if ((mid - 1.)/(pow (mid, n) - 1.) > target) lo = mid;
    else hi = mid;
  }
  double r = 0.5*(lo + hi);
  double hmin = (r - 1.)/(pow (r, n) - 1.);
  for (int l = 0; l < n; l++)
    bet[l] = hmin*pow (r, l);
}

static void run_bench (int nx, int nlay, double Hval, double rmin,
		       int * it_pt, double * res_pt,
		       int * it_col, double * res_col, double * err_col)
{
  N = nx;
  nl = nlay;
  H_tot = Hval;
  init_grid (N);

  double bet[nl];
  setup_beta (bet, nl, rmin);

  scalar hloc = new scalar[nl];
  scalar u1 = new scalar[nl], u2 = new scalar[nl], rhs = new scalar[nl];
  double kx = 2.*pi/L0, kz = pi/H_tot;
  double factor = 1. + nu_dt*(sq(kx) + sq(kz));

  foreach() {
    double z = 0.;
    foreach_layer() {
      hloc[] = H_tot*bet[point.l];
      double zc = z + 0.5*hloc[];
      rhs[] = hloc[]*factor*u_exact (x, zc);
      u1[] = 0.;
      u2[] = 0.;
      z += hloc[];
    }
  }
  h = hloc;
  restriction ({h});

  mgstats mg1 = solve (u1, _visc_op(u1), rhs[], tolerance = 1e-10 [*]);
  mgstats mg2 = solve_column (u2, _visc_op(u2), rhs[], tolerance = 1e-10 [*]);

  double emax = 0.;
  foreach (reduction(max:emax)) {
    double z = 0.;
    foreach_layer() {
      double zc = z + 0.5*h[];
      double e = fabs (u2[] - u_exact (x, zc));
      if (e > emax) emax = e;
      z += h[];
    }
  }

  *it_pt   = mg1.i; *res_pt  = mg1.resa;
  *it_col  = mg2.i; *res_col = mg2.resa;
  *err_col = emax;

  delete ({hloc, u1, u2, rhs});
}

int main()
{
  L0 = 1.;
  origin (0.);
  periodic (right);

  fprintf (stderr, "=== Anisotropy & stretching sweep (N=32, nl=16) ===\n");
  fprintf (stderr, "%-16s %10s %10s | %10s %10s %10s\n",
           "Case", "pt_it", "pt_res", "col_it", "col_res", "col_Linf");
  double Hs[4]   = { 1.0, 0.1, 0.01, 0.05 };
  double rmins[4] = { 1.0, 1.0, 1.0,  0.10 };
  const char * names[4] = { "H=1.0 unif", "H=0.1 unif", "H=0.01 unif", "H=0.05 rmin=.1" };
  for (int c = 0; c < 4; c++) {
    int it1, it2;
    double r1, r2, e2;
    run_bench (32, 16, Hs[c], rmins[c], &it1, &r1, &it2, &r2, &e2);
    fprintf (stderr, "%-16s %10d %10.2e | %10d %10.2e %10.3e\n",
             names[c], it1, r1, it2, r2, e2);
    assert (r2 < 1e-10);
    assert (it2 <= 15);
  }

  fprintf (stderr, "\n=== O(dx^2 + dz^2) convergence (H=0.1, uniform) ===\n");
  double prev_e = 0.;
  for (int k = 0; k < 3; k++) {
    int nx = 16 << k, nlay = 8 << k;
    int it1, it2;
    double r1, r2, e2;
    run_bench (nx, nlay, 0.1, 1.0, &it1, &r1, &it2, &r2, &e2);
    fprintf (stderr, "N=%2d nl=%2d  col_it=%2d  Linf=%.3e%s\n",
             nx, nlay, it2, e2, k ? "" : "");
    if (k > 0) {
      fprintf (stderr, "   ratio = %.2f\n", prev_e/e2);
      assert (prev_e/e2 > 3.8);
    }
    assert (r2 < 1e-10 && it2 <= 15);
    prev_e = e2;
  }
  return 0;
}
