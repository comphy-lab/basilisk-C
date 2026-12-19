/**
# Two-Phase 100:1 Couette Flow (Magnaudet et al., PRF 2025, Sec. III)

Verifies that harmonic dynamic-viscosity diffusion (`implicit_diffusion.h`
with `harmonic = true`) preserves the exact steady two-phase Couette
velocity profile across a flat fluid--fluid interface at $z = z_I$ to
machine precision, whereas non-harmonic (`harmonic = false`) averaging
introduces an $O(1)$ error in the shear-rate jump.

For two Newtonian fluids of constant viscosities $\mu_1$ ($0 \le z \le z_I$,
thickness $H_1$) and $\mu_2$ ($z_I \le z \le H_1 + H_2$, thickness $H_2$)
bounded by walls moving at $u(0) = -U_w$ and $u(H_1 + H_2) = +U_w$, steady
momentum balance $\partial_z(\mu\,\partial_z u) = 0$ imposes a uniform
shear stress $\tau_0 = \mu_1\beta_1 = \mu_2\beta_2$ across the interface:

$$
u(z) =
\begin{cases}
-U_w + \beta_1 z, & 0 \le z \le z_I, \\
u_I + \beta_2 (z - z_I), & z_I \le z \le H_1 + H_2,
\end{cases}
$$

with

$$
\tau_0 = \frac{2\,U_w}{\dfrac{H_1}{\mu_1} + \dfrac{H_2}{\mu_2}},
\qquad
\beta_1 = \frac{\tau_0}{\mu_1},
\qquad
\beta_2 = \frac{\tau_0}{\mu_2},
\qquad
u_I = -U_w + \beta_1 H_1.
$$
*/

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/two-phase.h"
#include "acastillo/layered/implicit_diffusion.h"

int main()
{
  L0 = 1. [1];
  G = 0. [1,-2];
  rigid = true;
  nl = 32;
  nl1 = 16;
  rho1 = 1.04 [0];
  rho2 = 1.00 [0];
  mu1 = 1.0 [2,-1];
  mu2 = 0.01 [2,-1]; // 100:1 viscosity contrast
  sigma12 = 0.;
  periodic (right);

  N = 64;
  run();
}

event init (i = 0)
{
  double H1 = 0.5 [1], H2 = 0.5 [1], zI = H1;
  double Uw = 1. [1,-1];
  double tau0 = 2.*Uw/(H1/mu1 + H2/mu2);
  double beta1 = tau0/mu1, beta2 = tau0/mu2;
  double uI = -Uw + beta1*H1;

  foreach() {
    zb[] = 0.;
    double z = 0.;
    foreach_layer() {
      h[] = (point.l < nl1) ? H1/nl1 : H2/(nl - nl1);
      double dz = z + 0.5*h[] - zI;
      u.x[] = uI + (point.l < nl1 ? beta1 : beta2)*dz;
      w[] = 0.;
      z += h[];
    }
  }
  hf = new face vector[nl];
  foreach_face()
    foreach_layer()
      hf.x[] = 0.5*(h[-1] + h[]);

  double dt_test = 0.5 [0,1];
  scalar u_harm = new scalar[nl], u_arith = new scalar[nl];
  foreach()
    foreach_layer()
      u_harm[] = u_arith[] = u.x[];

  TOLERANCE = 1e-12 [*];
  implicit_diffusion ({u_harm}, 0., 0., dt_test, NULL, NULL,
		      true, true, (scalar){-1}, (scalar){-1},
		      -Uw, 0., +Uw, 0.);
  implicit_diffusion ({u_arith}, 0., 0., dt_test, NULL, NULL,
		      true, false, (scalar){-1}, (scalar){-1},
		      -Uw, 0., +Uw, 0.);

  double err_harm = 0., err_arith = 0.;
  foreach (reduction(max:err_harm) reduction(max:err_arith)) {
    double z = 0.;
    foreach_layer() {
      double zc = z + 0.5*h[], dz = zc - zI;
      double uex = uI + (point.l < nl1 ? beta1 : beta2)*dz;
      err_harm  = max (err_harm,  fabs (u_harm[]  - uex));
      err_arith = max (err_arith, fabs (u_arith[] - uex));
      if (point.i == 2)
	printf ("%g %g %g %g\n", zc, uex, u_harm[], u_arith[]);
      z += h[];
    }
  }
  fprintf (stderr, "100:1 Couette flow (dt=0.5): harmonic_err = %.3e | non_harmonic_err = %.3e\n",
	   err_harm, err_arith);
  assert (err_harm < 1e-11);
  assert (err_arith > 1e-2);
  delete ((scalar *){u_harm, u_arith, hf});

  return 1;
}

/**
## Visual Confirmation

~~~gnuplot Velocity profile $u(z)$ across the 100:1 viscosity interface at $z = 0.5$
set xlabel 'u(z)'
set ylabel 'z'
set grid
set key top left
set arrow from -1.05, 0.5 to 1.05, 0.5 nohead lc rgb '#888888' dt 2
$exact << EOD
-1.0 0.0
-0.9801980198019802 0.5
1.0 1.0
EOD
plot $exact u 1:2 w l lw 2 lc rgb '#000000' t 'Exact (100:1 ratio)', \
     'out' u 3:1 w p pt 7 ps 0.85 lc rgb '#0072B2' t 'Harmonic (err = 1.1e-16)', \
     'out' u 4:1 w p pt 4 ps 0.85 lc rgb '#D55E00' t 'Non-harmonic (err = 3.8e-2)'
~~~

## References

~~~bib
@article{magnaudet2025,
  title = {Rational constitutive law for the viscous stress tensor in
           incompressible two-phase flows: Derivation and tests against a
           three-dimensional benchmark experiment},
  author = {Magnaudet, Jacques and Bruhier, Hadrien and Mer, Samuel and
            Bonometti, Thomas},
  journal = {Physical Review Fluids},
  volume = {10},
  number = {7},
  year = {2025},
  doi = {10.1103/9j1f-w77d}
}
~~~
*/
