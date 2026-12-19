/**
# Two-Phase Normal Viscous Stress Jump Under Pure Strain (Magnaudet et al., PRF 2025, Sec. III)

Checks $O(\Delta x^2)$ grid convergence of the interfacial normal viscous
pressure-gradient jump computed by `viscous_interface.h` across a 100:1
viscosity contrast, using the shear + strain flow of
[Magnaudet et al. (2025)](#magnaudet2025), Sec. III:

$$
u_i(x,z) = u_I + \beta_i (z - z_I) + \frac{\alpha_0}{k}\sin(kx), \qquad
w_i(x,z) = -\alpha_0 \cos(kx)\,(z - z_I), \qquad \mu_1 \beta_1 = \mu_2 \beta_2,
$$

whose exact acceleration jump is
$a_{\text{visc}}(x) = -\frac{2(\mu_1 - \mu_2)}{\rho_1}\alpha_0 k \sin(kx)$
in the lower phase ($z < z_I$) and zero in the upper phase ($z > z_I$). */

#include "grid/multigrid1D.h"
#include "acastillo/layered/hydro.h"
#include "acastillo/layered/nh.h"
#include "acastillo/layered/two-phase.h"

double alpha0 = 0.2 [0,-1];

int main()
{
  L0 = 1. [1];
  G = 0. [1,-2];
  DT = 1e-12 [0,1];
  rigid = true;
  linearised = true;
  nl = 16;
  nl1 = 8;
  rho1 = 1.04 [0];
  rho2 = 1.00 [0];
  mu1 = 1.0 [2,-1];
  mu2 = 0.01 [2,-1]; // 100:1 viscosity contrast
  sigma12 = 0.;
  periodic (right);

  for (N = 16; N <= 256; N *= 2)
    run();
}

event init (i = 0)
{
  double H1 = 0.5 [1], H2 = 0.5 [1], zI = H1;
  double Uw = 1. [1,-1];
  double tau0 = 2.*Uw/(H1/mu1 + H2/mu2);
  double beta1 = tau0/mu1, beta2 = tau0/mu2;
  double uI = -Uw + beta1*H1;
  double k = 2.*pi/L0;

  foreach() {
    zb[] = 0.;
    double z = 0.;
    foreach_layer() {
      h[] = (point.l < nl1) ? H1/nl1 : H2/(nl - nl1);
      double dz = z + 0.5*h[] - zI;
      u.x[] = uI + (point.l < nl1 ? beta1 : beta2)*dz + (alpha0/k)*sin (k*x);
      w[] = -alpha0*cos (k*x)*dz;
      z += h[];
    }
  }
}

/**
We check the interfacial acceleration `ha` produced by `viscous_interface.h`
right after `event acceleration`, before the pressure solve. */

event pressure (i = 0)
{
  double k = 2.*pi/L0;
  double err_pvi_lo = 0., err_pvi_hi = 0., max_a_ex = 0.;
  foreach_face (reduction(max:err_pvi_lo) reduction(max:err_pvi_hi) reduction(max:max_a_ex)) {
    double a_ex = -2.*(mu1 - mu2)/rho1*alpha0*k*sin (k*x);
    max_a_ex = max (max_a_ex, fabs (a_ex));
    foreach_layer() {
      double a_num = ha.x[]/hf.x[];
      if (point.l < nl1)
	err_pvi_lo = max (err_pvi_lo, fabs (a_num - a_ex));
      else
	err_pvi_hi = max (err_pvi_hi, fabs (a_num));
    }
  }
  static double prev_rel = 0.;
  double rel_pvi = err_pvi_lo/max_a_ex;
  double rate = prev_rel > 0. ? log (prev_rel/rel_pvi)/log (2.) : 0.;
  printf ("%d %g\n", N, rel_pvi);
  fprintf (stderr, "N=%3d: rel_err_lo = %.3e | order = %.2f | max_hi = %.3e\n",
	   N, rel_pvi, rate, err_pvi_hi);
  if (prev_rel > 0.)
    assert (rate > 1.95);
  prev_rel = rel_pvi;
  assert (err_pvi_hi == 0.);
  return 1;
}

/**
## Visual Confirmation

~~~gnuplot Second-order grid convergence of the normal viscous pressure-gradient jump
set logscale xy
set xlabel 'N'
set ylabel 'Relative L_{∞} error'
set grid
set format y '10^{%L}'
plot 'out' u 1:2 w p pt 7 ps 1.2 lc rgb '#0072B2' t 'viscous\_interface.h', \
     8.2/x**2 w l dt 2 lw 1.5 lc rgb '#000000' t 'O(N^{-2})'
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
