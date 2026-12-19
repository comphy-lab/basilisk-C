/**
# Time-implicit barotropic integration

This implements a semi-implicit scheme for the evolution of the
free-surface elevation $\eta$ of the [multilayer solver](README).
The scheme can be summarised as
$$
\begin{aligned}
\frac{\eta^{n + 1} - \eta^n}{\Delta t} & 
  = - \sum_k \nabla \cdot [\theta_H (hu)_k^{n + 1} + (1 - \theta_H)  (hu)^n_k] \\
\frac{(hu)^{n + 1}_k - (hu)_k^n}{\Delta t} &
  =  - \Delta tgh^{n + 1 / 2}_k  (\theta_H \nabla \eta^{n + 1} + 
                                  (1 - \theta_H) \nabla \eta^n)
\end{aligned}
$$
where $\theta_H$ is the "implicitness parameter" typically set to $1/2$. 

The resulting Poisson--Helmholtz equation for $\eta^{n+1}$ is solved
using the multigrid Poisson solver. The convergence statistics are
stored in `mgH`. */

#include "poisson.h"

mgstats mgH = { .minlevel = 1 };
double theta_H = 0.5;

#define IMPLICIT_H 1

/**
The scheme is unconditionally stable for gravity waves, so the gravity
wave CFL is set to $\infty$, if it has not already been set (typically
by the user). */

event defaults0 (i = 0)
{
  if (CFL_H == 1e40)
    CFL_H = HUGE;
  mgH.nrelax = 4;
}

/**
The free-surface can be replaced with a "rigid lid" by setting `rigid`
to `true` (declared in [`hydro.h`](hydro.h)). */

/**
The rigid lid condition $\partial_t\eta = 0$ implies
$$
\begin{aligned}
0 & = - \sum_k \nabla \cdot [\theta_H (hu)_k^{n + 1} + (1 - \theta_H)  (hu)^n_k] \\
\frac{(hu)^{n + 1}_k - (hu)_k^n}{\Delta t} &
  =  - \Delta tgh^{n + 1 / 2}_k  (\theta_H \nabla \eta_r^{n + 1} + 
                                  (1 - \theta_H) \nabla \eta_r^n)
\end{aligned}
$$
where $\eta_r$ is the equivalent free-surface height (i.e. pressure)
applied on the rigid lid. */

event defaults (i = 0)
{
  if (rigid) {
    eta_r = new scalar;
    // Set length dimension [1] before step 0 when baroclinic forcing is active.
    foreach()
      eta_r[] = 0. [1];
  }
}

/**
The relaxation and residual functions of the multigrid solver are
derived from the Poisson--Helmholtz equation for $\eta^{n+1}$ derived
from the equations above
$$
\begin{aligned}
  \beta\eta^{n + 1} + \nabla \cdot (\alpha \nabla \eta^{n + 1}) & = \beta\eta^n -
  \Delta t \sum_k \nabla \cdot (hu)_k^{\star}\\
  \alpha & \equiv - g (\theta \Delta t)^2  \sum_k h^{n + 1 / 2}_k\\
  (hu)_k^{\star} & \equiv (hu)_k^n - \Delta tgh^{n + 1 / 2}_k \theta (1 -
  \theta) \nabla \eta^n
\end{aligned}
$$
where $\beta = 1$ for a free surface and $\beta = 0$ for a rigid lid.
When variable density (`scalar rho`) is active, each
layer's barotropic acceleration and its contribution to $\alpha$ are
weighted by $\rho_0/\rho_f$ (`baro_ratio_f(h, rho, 0)`). */

trace
static void relax_hydro (scalar * ql, scalar * rhsl, int lev, void * data)
{
  scalar eta = ql[0], rhs_eta = rhsl[0];
  face vector alpha = *((vector *)data);
#if GAUSS_SEIDEL || _GPU || defined(HYDRO_TENSION_H)
  for (int _parity = 0; _parity < 2; _parity++) {
    if (_parity == 1)
      boundary_level ({eta}, lev);
    update_p_baro_level (eta, lev);
    foreach_level_or_leaf (lev, nowarning)
# if dimension == 1
      if (point.i == 0 || ((point.i + _parity) % 2))
# elif dimension == 2
      if (point.i == 0 || ((point.i + _parity) % 2) != (point.j % 2))
# elif dimension == 3
      if (point.i == 0 || ((point.i + point.j + point.k + _parity) % 2))
# endif
#else
  {
    update_p_baro_level (eta, lev);
    foreach_level_or_leaf (lev, nowarning)
#endif
      {
	double eta0 = eta[];
	double d = rigid ? 0. : - cm[]*Delta;
	double r = - cm[]*Delta*(rhs_eta[] - (rigid ? 0. : eta0));
	foreach_dimension() {
	  r += alpha.x[0]*a_baro_p (eta, 0) - alpha.x[1]*a_baro_p (eta, 1);
	  d += alpha.x[0]*s_baro (0) + alpha.x[1]*s_baro (1);
	}
	eta[] = eta0 + (d ? r/d : 0.);
      }
  }
}

trace
static double residual_hydro (scalar * ql, scalar * rhsl,
			      scalar * resl, void * data)
{
  scalar eta = ql[0], rhs_eta = rhsl[0], res_eta = resl[0];
  face vector alpha = *((vector *)data);
  double maxres = 0.;
  face vector g[];
  update_p_baro (eta);
  foreach_face()
    g.x[] = alpha.x[]*a_baro_p (eta, 0);
  
  foreach (reduction(max:maxres)) {
    res_eta[] = rhs_eta[] - (rigid ? 0. : eta[]);
    foreach_dimension()
      res_eta[] += (g.x[1] - g.x[])/(Delta*cm[]);
    if (fabs(res_eta[]) > maxres)
      maxres = fabs(res_eta[]);
  }

  return maxres;
}

/**
This can be used to optionally store the residual (for debugging). */

scalar res_eta = {-1};

scalar rhs_eta;
face vector alpha_eta;

/**
The semi-implicit update of the layer heights is done in two
steps. The first step is the explicit advection to time $t + (1 -
\theta_H)\Delta t$ of all tracers (including layer heights) i.e. 
$$
\begin{aligned}
h_k^{n + \theta} & = h_k^n - (1 - \theta_H) \Delta t \nabla \cdot (hu)^n_k
\end{aligned}
$$
*/

event half_advection (i++) {
  if (theta_H < 1.)
    advect (tracers, hu, hf, (1. - theta_H)*dt);
}

/**
The r.h.s. and $\alpha$ coefficients of the Poisson--Helmholtz
equation are computed using the flux values at the "half-timestep". */

event acceleration (i++)
{    
  face vector su[];
  alpha_eta = new face vector;
  double C = - sq(theta_H*dt);
  if (!rigid)
    update_p_baro (eta_r);
  foreach_face() {
    double ax = rigid ? 0. [1,-2] : theta_H*a_baro_p (eta_r, 0);
    su.x[] = 0., alpha_eta.x[] = 0.;
    foreach_layer() {
      double br = baro_ratio_f(h, rho, 0), axl = ax*br;
      double hl = h[-1] > dry ? h[-1] : 0.;
      double hr = h[] > dry ? h[] : 0.;
      double uf = hl > 0. || hr > 0. ? (hl*u.x[-1] + hr*u.x[])/(hl + hr) : 0.;
      hu.x[] = (1. - theta_H)*(hu.x[] + dt*hf.x[]*axl) + theta_H*hf.x[]*uf;
      hu.x[] += dt*(theta_H*ha.x[] - hf.x[]*axl);
      ha.x[] -= hf.x[]*axl;
      su.x[] += hu.x[];
      alpha_eta.x[] += hf.x[]*br;
    }
    alpha_eta.x[] *= C;
  }

  /**
  The r.h.s. is
  $$
  \text{rhs}_\eta = \beta\eta^n - \Delta t\sum_k\nabla\cdot(hu)^\star_k
  $$
  */
  
  rhs_eta = new scalar;
  foreach() {
    rhs_eta[] = rigid ? 0. : eta[];
    foreach_dimension()
      rhs_eta[] -= dt*(su.x[1] - su.x[])/(Delta*cm[]);
  }

  /**
  The fields used by the relaxation function above need to be
  restricted to all levels. */
  
  restriction ({cm, fm, alpha_eta});

  /**
  The restriction function for $\eta$, which has been modified by the
  [multilayer solver](hydro.h#defaults0), needs to be replaced by the
  (default) averaging function for the multigrid solver to work
  properly. */
  
#if TREE
  eta.restriction = restriction_average;
#endif
}

/**
In the second (implicit) step, the Poisson--Helmholtz equation for
$\eta^{n+1}$ is solved and the corresponding values for the fluxes
$(hu)^{n+1}$ are obtained by applying the corresponding pressure
gradient term. */

event pressure (i++)
{
  mgH = mg_solve ({eta_r}, {rhs_eta}, residual_hydro, relax_hydro, &alpha_eta,
		  res = res_eta.i >= 0 ? (scalar *){res_eta} : NULL,
		  nrelax = 4, minlevel = mgH.minlevel,
		  tolerance = TOLERANCE);
  delete ({rhs_eta, alpha_eta});

  /**
  The restriction function for $\eta$ is restored. */
  
#if TREE
  eta.restriction = restriction_eta;
#endif

  /**
  Note that what is stored in `hu` corresponds to
  $\theta_H(hu)^{n+1}$ since this is the flux which will be used in the
  [pressure event](hydro.h#pressure) to perform the "implicit" update of
  the tracers (including layer heights) i.e. 
  $$
  \begin{aligned}
  h_k^{n + 1} & = h_k^{n + \theta} - \Delta t \nabla \cdot \theta_H (hu)^{n+1}_k
  \end{aligned}
  $$
  */
  
  update_p_baro (eta_r);
  foreach_face() {
    double ax = theta_H*a_baro_p (eta_r, 0);
    foreach_layer() {
      ha.x[] += hf.x[]*ax*baro_ratio_f(h, rho, 0);
      double hl = h[-1] > dry ? h[-1] : 0.;
      double hr = h[] > dry ? h[] : 0.;
      double uf = hl > 0. || hr > 0. ? (hl*u.x[-1] + hr*u.x[])/(hl + hr) : 0.;
      hu.x[] = theta_H*(hf.x[]*uf + dt*ha.x[]) - dt*ha.x[];
    }
  }
}

/**
## References

~~~bib
@article{vitousek2013stability,
  title={Stability and consistency of nonhydrostatic free-surface models 
         using the semi-implicit $\theta$-method},
  author={Vitousek, Sean and Fringer, Oliver B},
  journal={International Journal for Numerical Methods in Fluids},
  volume={72},
  number={5},
  pages={550--582},
  year={2013},
  publisher={Wiley Online Library}
}
~~~
*/
