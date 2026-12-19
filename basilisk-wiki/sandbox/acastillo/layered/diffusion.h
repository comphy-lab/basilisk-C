#include "acastillo/solve/tridiagonal.h"

/**
# Vertical diffusion

We consider the vertical diffusion of a tracer $s$ with a diffusion
coefficient $D$ for the multilayer solver.

For stability, we discretise the vertical diffusion equation implicitly as
$$
\frac{(hs_l)^{n + 1} - (hs_l)^{\star}}{\Delta t} =
D \left( \frac{s_{l + 1} - s_l}{h_{l + 1 / 2}} -
\frac{s_l - s_{l - 1}}{h_{l - 1 / 2}} \right)^{n + 1}
$$
which can be expressed as the linear system
$$
\mathbf{Ms}^{n + 1} = \mathrm{rhs}
$$
where $\mathbf{M}$ is a 
[tridiagonal matrix](https://en.wikipedia.org/wiki/Tridiagonal_matrix). 
The lower, principal and upper diagonals are *a*, *b* and *c* respectively. 

Boundary conditions on the top and bottom layers need to be added to close the
system. We chose to impose a Neumann condition on the free-surface i.e.
$$
\partial_z s |_t = \dot{s}_t
$$
and a Navier slip condition on the bottom i.e.
$$
s|_b = s_b + \lambda_b \partial_z s|_b
$$ */

/**
Inter-layer diffusive conductance between layer `l - 1` and layer `l`.
Horizontal velocity `u` uses harmonic dynamic-viscosity weighting
(continuous tangential shear stress $\mu\partial_z u$); vertical velocity `w`
uses kinematic viscosity `nu_at()` (continuous $\partial_z w = -\nabla_h\cdot\mathbf{u}_h$,
with the normal-stress jump handled in [`viscous_interface.h`](viscous_interface.h)). */

static inline double _vdiff_coeff (Point point, scalar h, int l, int side,
				   double dt, double D, bool is_momentum,
				   bool harmonic)
{
  if (l <= 0 || l >= nl)
    return 0.;
  int dlm = l - 1 - point.l, dlp = l - point.l;
  if (is_momentum && harmonic && (mu.i >= 0 || rho.i >= 0)) {
    double mum = mu_at (point, l - 1);
    double mup = mu_at (point, l);
    double rside = rho_at (point, side);
    double den = h[0,0,dlm]*mup + h[0,0,dlp]*mum;
    return (den > 0. && rside > 0.) ? 2.*mum*mup*dt/(den*rside) : 0.;
  }
  double Dside = is_momentum ? nu_at (point, side) : D;
  return 2.*Dside*dt/(h[0,0,dlm] + h[0,0,dlp]);
}

static void _vertical_diffusion (Point point, scalar h, scalar s,
				 double dt, double D,
				 double dst, double s_b, double lambda_b,
				 bool is_momentum, bool harmonic,
				 scalar dtau_c,
				 double s_t, double lambda_t)
{
  double a[nl], b[nl], c[nl], rhs[nl];

  /**
  The *rhs* of the tridiagonal system is $h_l s_l$. */
      
  foreach_layer()
    rhs[point.l] = s[]*h[];

  /**
  The lower, principal and upper diagonals $a$, $b$ and $c$ are given by
  $$
  a_{l > 0} = - \left( \frac{D \Delta t}{h_{l - 1 / 2}} \right)^{n + 1}
  $$
  $$
  c_{l < \mathrm{nl} - 1} = - \left( \frac{D \Delta t}{h_{l + 1 / 2}}
  \right)^{n + 1}
  $$
  $$
  b_{0 < l < \mathrm{nl} - 1} = h_l^{n + 1} - a_l - c_l
  $$
  */

  for (int l = 1; l < nl - 1; l++) {
    a[l] = - _vdiff_coeff (point, h, l, l, dt, D, is_momentum, harmonic);
    c[l] = - _vdiff_coeff (point, h, l + 1, l, dt, D, is_momentum, harmonic);
    b[l] = h[0,0,l] - a[l] - c[l];
  }
    
  /**
  For the top layer the boundary conditions give the (ghost)
  boundary value
  $$
  s_{\mathrm{nl}} = s_{\mathrm{nl} - 1} + \dot{s}_t h_{\mathrm{nl} - 1},
  $$
  which gives the diagonal coefficient and right-hand-side
  $$
  b_{\mathrm{nl} - 1} = h_{\mathrm{nl} - 1}^{n + 1}
  - a_{\mathrm{nl} - 1}
  $$
  $$
  \mathrm{rhs}_{\mathrm{nl} - 1} = 
  (hs)_{\mathrm{nl} - 1}^{\star} + D \Delta t \dot{s}_t
  $$
  */

  double D_top = is_momentum ? nu_at (point, nl - 1) : D;
  double gt = _vdiff_coeff (point, h, nl - 1, nl - 1, dt, D, is_momentum, harmonic);
  if (lambda_t < HUGE && nl >= 2) {
    double ht = h[0,0,nl-1], hm = h[0,0,nl-2];
    double den_t = ht*sq(ht + hm)
      + 2.*lambda_t*(3.*ht*hm + 2.*sq(ht) + sq(hm));
    if (den_t > 0.) {
      b[nl-1] = ht + gt +
        2.*dt*D_top*(sq(hm) + 3.*ht*hm + 3.*sq(ht))/den_t;
      a[nl-1] = - gt - 2.*dt*D_top*sq(ht)/den_t;
      rhs[nl-1] += 2.*dt*D_top*s_t*(sq(hm) + 3.*ht*hm + 2.*sq(ht))/den_t;
    }
    else {
      b[nl-1] = ht + gt;
      a[nl-1] = - gt;
    }
  }
  else {
    a[nl-1] = - gt;
    b[nl-1] = h[0,0,nl-1] - a[nl-1];
    rhs[nl-1] += D_top*dt*dst;
  }

  /**
  For the bottom layer a third-order discretisation of the Navier slip
  condition gives
  $$
  \begin{aligned}
  b_0 & = h_0 + 2 \Delta t D \left( \frac{1}{h_0 + h_1} + \frac{h^2_1 + 3
  h_0 h_1 + 3 h^2_0}{\det} \right),\\
  c_0 & = - 2 \Delta t D \left( \frac{1}{h_0 + h_1} + \frac{h^2_0}{\det}
  \right),\\
  \text{rhs}_0 & = (hs_0)^{\star} + 2 \Delta t D s_b  \frac{h^2_1 + 3 h_0
  h_1 + 2 h^2_0}{\det},\\
  \det & = h_0 (h_0 + h_1)^2  + 2\lambda (3\,h_0 h_1 + 2\,h_0^2 + h_1^2),
  \end{aligned}
  $$
  */

  double d0 = is_momentum ? nu_at (point, 0) : D;
  double g01 = _vdiff_coeff (point, h, 1, 0, dt, D, is_momentum, harmonic);
  double den = h[]*sq(h[] + h[0,0,1]) 
    + 2.*lambda_b*(3.*h[]*h[0,0,1] + 2.*sq(h[]) + sq(h[0,0,1]));
  if (den > 0.) {
    b[0] = h[] + g01 +
      2.*dt*d0*(sq(h[0,0,1]) + 3.*h[]*h[0,0,1] + 3.*sq(h[]))/den;
    c[0] = - g01 - 2.*dt*d0*sq(h[])/den;
    rhs[0] += 2.*dt*d0*s_b*(sq(h[0,0,1]) + 3.*h[]*h[0,0,1] + 2.*sq(h[0]))/den;
  }
  else {
    b[0] = h[] + g01;
    c[0] = - g01;
  }

  if (nl == 1) {
    b[0] += c[0];
    rhs[0] += (- c[0]*h[] - d0*dt) * dst;
  }

  if (dtau_c.i >= 0) {
    for (int l = 0; l < nl - 1; l++) {
      double jump = dtau_c[0,0,l];
      if (jump != 0.) {
	double mum = mu_at (point, l);
	double mup = mu_at (point, l + 1);
	double den_j = h[0,0,l]*mup + h[0,0,l+1]*mum;
	if (den_j > 0.) {
	  double rl = rho_at (point, l);
	  double rp = rho_at (point, l + 1);
	  if (rl > 0.)
	    rhs[l] -= (h[0,0,l+1]*mum/den_j)*dt*jump/rl;
	  if (rp > 0.)
	    rhs[l + 1] -= (h[0,0,l]*mup/den_j)*dt*jump/rp;
	}
      }
    }
  }
    
  /**
  We solve the tridiagonal system using [`solve_tridiagonal()`](../solve/tridiagonal.h). */

  solve_tridiagonal (nl, a, b, c, rhs, a);
  for (int l = 0; l < nl; l++)
    s[0,0,l] = a[l];
}

void vertical_diffusion (Point point, scalar h, scalar s, double dt, double D,
			 double dst, double s_b, double lambda_b)
{
  _vertical_diffusion (point, h, s, dt, D, dst, s_b, lambda_b,
		       false, false, (scalar){-1}, 0., HUGE);
}

void vertical_diffusion_momentum (Point point, scalar h, scalar s, double dt,
				  double dst, double s_b, double lambda_b,
				  bool harmonic, scalar dtau_c,
				  double s_t = 0., double lambda_t = HUGE)
{
  _vertical_diffusion (point, h, s, dt, nu, dst, s_b, lambda_b,
		       true, harmonic, dtau_c, s_t, lambda_t);
}

/**
# Viscous friction between layers

By default the viscosity is zero and we impose free-slip on the
free-surface and no-slip on the bottom boundary
i.e. $\dot{\mathbf{u}}_t = 0$, $\mathbf{\lambda}_b = 0$, $\mathbf{u}_b
= 0$, $\mathbf{\lambda}_t = \infty$, $\mathbf{u}_t = 0$. Setting
$\mathbf{\lambda}_t = 0$ enforces a no-slip top boundary (e.g. a rigid lid). */

(const) vector lambda_b[] = {0,0,0}, dut[] = {0,0,0}, u_b[] = {0,0,0};
(const) vector lambda_t[] = {HUGE,HUGE,HUGE}, u_t[] = {0,0,0};

/**
In the [layered solver](hydro.h), vertical viscosity is applied to the
velocity field just after advection, but before the pressure
gradient/acceleration term is applied. To take the pressure gradient
into account, we first apply the acceleration of the previous
timestep, apply vertical viscosity and then substract the previous
acceleration. */

#define HAVE_UNSPLIT_DIFFUSION 1
bool unsplit_diffusion = false;
void (* unsplit_viscous_hook) (void) = NULL;

event viscous_term (i++,last)
{
  if (unsplit_diffusion) {
    if (unsplit_viscous_hook)
      unsplit_viscous_hook();
  }
  else if (has_viscosity()) {
    bool has_dtau = (dtau.x.i >= 0);
    foreach() {
      foreach_layer()
	foreach_dimension()
	  u.x[] += dt*(ha.x[] + ha.x[1])/(hf.x[] + hf.x[1] + dry);
      foreach_dimension()
	vertical_diffusion_momentum (point, h, u.x, dt,
				     dut.x[], u_b.x[], lambda_b.x[],
				     true, has_dtau ? dtau.x : (scalar){-1},
				     u_t.x[], lambda_t.x[]);
      foreach_layer()
	foreach_dimension()
	  u.x[] -= dt*(ha.x[] + ha.x[1])/(hf.x[] + hf.x[1] + dry);
    }
  }
}

/**
## Horizontal diffusion

This approximates
$$
h \partial_t s = D \nabla \cdot (h \nabla s)
$$
with $D$ the diffusion coefficient. Note that metric terms linked to
the slope of the layers are not taken into account. Note also that the
time discretisation is explicit so that the timestep must be limited
(manually) by $\min(\Delta^2/D)$. */

void horizontal_diffusion (scalar * list, double D, double dt)
{
  if (D > 0.) {
    scalar * d2sl = list_clone (list);
    foreach_layer() {
      foreach() {
	scalar s, d2s;
	for (s,d2s in list,d2sl) {
	  double a = 0.;
	  foreach_dimension()
	    a += (hf.x[]*fm.x[]/(cm[-1] + cm[])*(s[-1] - s[]) +
		  hf.x[1]*fm.x[1]/(cm[1] + cm[])*(s[1] - s[]));
	  d2s[] = 2.*a/(cm[]*sq(Delta));
        }
      }
      foreach()
	if (h[] > dry) {
	  scalar s, d2s;
	  for (s,d2s in list,d2sl)
	    s[] += dt*D*d2s[]/h[];
	}
    }
    delete (d2sl);
    free (d2sl);
  }
}

/**
### Time-implicit integration

When the timestep constraint due to explicit time integration is too
strong, one can use the time-implicit version below. The diffusion equation
$$
h \partial_t s = D \nabla \cdot (h \nabla s)
$$
is discretised implicitly as
$$
h \frac{s^{n + 1} - s^n}{\Delta t} = \nabla \cdot (Dh \nabla s^{n + 1})
$$
which can be reordered as
$$
\nabla \cdot (\Delta tDh \nabla s^{n + 1}) - hs^{n + 1} = - hs^n
$$
i.e. a Poisson--Helmoltz equation of the form
$$
\nabla \cdot (\alpha \nabla s^{n + 1}) + \lambda s^{n + 1} = b
$$
which is solved across all $N_l$ layers simultaneously by
[`horizontal_diffusion.h`](horizontal_diffusion.h) using [`solve()`](../solve/solve.h).

The function returns convergence statistics for the multigrid solver. */

#include "acastillo/layered/horizontal_diffusion.h"

/**
## References

~~~bib
@hal{popinet2020, hal-02365730}

@hal{devita2019, hal-02295398}
~~~
*/
