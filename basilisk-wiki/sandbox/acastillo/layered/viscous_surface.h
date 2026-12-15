/**
# Viscous Free-Surface Boundary Conditions (`viscous_surface.h`)

Completes the linearized viscous free-surface stress and incompressibility
boundary conditions for the non-hydrostatic multilayer solver
(`layered/hydro-tension.h` + `layered/nh.h`).

## Allocation

The top-surface shear `dut` (used by `layered/diffusion.h`) and vertical
velocity gradient `dwt` (used by `layered/nh.h`) default to zero constants and
are allocated as fields here if not already provided by the caller. */

static bool _own_dut = false, _own_dwt = false;

event init (i = 0)
{
  if (is_constant (dut.x)) {
    dut = new vector;
    _own_dut = true;
  }
  if (is_constant (dwt)) {
    dwt = new scalar;
    _own_dwt = true;
  }
}

/**
## Horizontal diffusion & free-surface tangential/continuity BCs

First, we apply implicit horizontal viscous diffusion to all velocity components
$\{\mathbf{u}_h, w\}$ across all $N_l$ layers using
[`horizontal_diffusion.h`](horizontal_diffusion.h).
*/

#include "acastillo/layered/horizontal_diffusion.h"

event viscous_term (i++)
{
  if (nu > 0.) {

    implicit_horizontal_diffusion ((scalar *){u, w}, nu, dt);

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
  if (nu > 0.) {
    scalar pv[];
    foreach() {
      double div = 0.;
      foreach_dimension()
        div += (u.x[1,0,nl-1] - u.x[-1,0,nl-1])/(2.*Delta);
      pv[] = -2.*nu*div;
    }
    foreach_face() {
      double ax = gmetric(0)*(pv[-1] - pv[])/Delta;
      foreach_block_inner()
        ha.x[] += hf.x[]*ax;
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
    _own_dut = false;
  }
  if (_own_dwt) {
    delete ({dwt});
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
