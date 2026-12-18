/**
# Viscous Free-Surface Boundary Conditions (`viscous_surface.h`)

Completes the linearized viscous free-surface stress and incompressibility
boundary conditions for the non-hydrostatic multilayer solver
(`layered/hydro-tension.h` + `layered/nh.h`).

## Allocation

The top-surface shear `dut` (used by `layered/diffusion.h`) and vertical
velocity gradient `dwt` (used by `layered/nh.h`) default to zero constants and
are allocated as fields here if not already provided by the caller. */

bool viscous_surface_bc = true;
static bool _own_dut = false, _own_dwt = false;
static vector _dut_const = {{-1}};
static scalar _dwt_const = {-1};

event init (i = 0)
{
  if (viscous_surface_bc) {
    if (is_constant (dut.x)) {
      _dut_const = dut;
      dut = new vector;
      _own_dut = true;
    }
    if (is_constant (dwt)) {
      _dwt_const = dwt;
      dwt = new scalar;
      _own_dwt = true;
    }
  }
}

/**
## Horizontal diffusion & free-surface tangential/continuity BCs

First, we apply implicit horizontal viscous diffusion to all velocity components
$\{\mathbf{u}_h, w\}$ across all $N_l$ layers using
[`horizontal_diffusion.h`](horizontal_diffusion.h).
*/

#include "horizontal_diffusion.h"

#ifndef rho_l
# define rho_l(l) (1. [0])
# define mu_l(l) (nu)
# define mu_at(pt, l) (nu)
# define face_rho(hh, rr, ii) (1. [0])
# define has_viscosity() (nu > 0.)
# define kinematic_viscosity(buf) ((void)(buf), (double *)NULL)
#endif

event viscous_term (i++)
{
  if (viscous_surface_bc && has_viscosity()) {
    double _nul[nl], * nul = kinematic_viscosity (_nul);
    implicit_horizontal_diffusion ((scalar *){u, w}, nu, dt, nul);

    /**
    Next, we evaluate the linearized free-surface Neumann conditions at the
    top surface ($z = \eta$, approximated from layer `nl - 1`) for the vertical
    diffusion step:

    - zero tangential viscous stress, $\mu(\partial_z \mathbf{u}_h + \nabla_h w)|_{z=\eta} = 0$,
      which sets the top-surface vertical shear `dut` in `layered/diffusion.h`:
    $$
    \displaystyle
    \left.\frac{\partial \mathbf{u}_h}{\partial z}\right|_{z=\eta}
    = -\nabla_h w|_{z=\eta}
    \approx -\nabla_h w_{N_l-1},
    $$
    - incompressibility, $(\nabla_h\!\cdot\!\mathbf{u}_h + \partial_z w)|_{z=\eta} = 0$,
      which sets the top-surface vertical gradient `dwt` in `layered/nh.h`
      (replacing its default `dwt = 0`, which otherwise double-counts half of
      the normal viscous damping):
    $$
    \displaystyle
    \left.\frac{\partial w}{\partial z}\right|_{z=\eta}
    = -\nabla_h\!\cdot\!\mathbf{u}_h|_{z=\eta}
    \approx -\nabla_h\!\cdot\!\mathbf{u}_{h,N_l-1}.
    $$ */
    foreach() {
      double div = 0.;
      foreach_dimension() {
        dut.x[] = -(w[1,0,nl-1] - w[-1,0,nl-1])/(2.*Delta);
        div += (u.x[1,0,nl-1] - u.x[-1,0,nl-1])/(2.*Delta);
      }
      dwt[] = -div;
    }
  }
}

/**
## Normal viscous stress at the free surface

The linearized normal viscous stress at $z = \eta$ contributes an effective
surface pressure
$$
\displaystyle
\frac{p_{\text{visc}}}{\rho}
= 2\nu\left.\frac{\partial w}{\partial z}\right|_\eta
= -2\nu\,\nabla_h\!\cdot\!\mathbf{u}_h|_\eta,
$$
whose horizontal gradient $-\nabla_h (p_{\text{visc}}/\rho)$ is added to the
layer acceleration `ha`. */

event acceleration (i++)
{
  bool has_top_mu = (mu_l(nl - 1) > 0.);
#ifdef cell_rho
  if (mu.i >= 0)
    has_top_mu = true;
#endif
  if (viscous_surface_bc && has_viscosity() && has_top_mu) {
    scalar pv[];
    foreach() {
      double mut = mu_at (point, nl - 1);
      double div = 0.;
      foreach_dimension()
        div += (u.x[1,0,nl-1] - u.x[-1,0,nl-1])/(2.*Delta);
      pv[] = -2.*mut*div;
    }
    foreach_face() {
      double ax = gmetric(0)*(pv[-1] - pv[])/Delta;
      foreach_block_inner()
        ha.x[] += hf.x[]*ax/face_rho (h, rho, 0);
    }
  }
}

/**
## Cleanup
Finally, we deallocate manually
*/
event cleanup (t = end)
{
  if (_own_dut) {
    delete ((scalar *){dut});
    dut = _dut_const;
    _own_dut = false;
  }
  if (_own_dwt) {
    delete ({dwt});
    dwt = _dwt_const;
    _own_dwt = false;
  }
}

/**
## See also

* [`horizontal_diffusion.h`](horizontal_diffusion.h) — multi-layer implicit
  horizontal diffusion.
* [`tests/faraday_kumar_1d.c`](tests/faraday_kumar_1d.c) — 1D viscous Faraday
  wave verification against Kumar (1996, Fig. 1).
* [`tests/viscous_lamb_1d.c`](tests/viscous_lamb_1d.c) — 1D viscous gravity
  wave dissipation against Lamb (1932).
*/
