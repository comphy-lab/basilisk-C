/**
# Viscous Internal-Interface Jump Conditions (`viscous_interface.h`)

Completes the linearized viscous tangential and normal stress continuity
conditions at every internal material interface (`!same_phase(l, l + 1)`) for
the non-hydrostatic multi-fluid multilayer solver, supporting both constant
per-layer (`rhol`, `mul`) and spatially varying (`scalar rho`, `scalar mu`)
properties.

At a flat, slightly perturbed interface $z = z_I$ separating a lower fluid
($-$) of viscosity $\mu_-$ from an upper fluid ($+$) of viscosity $\mu_+$,
continuity of the full viscous stress tensor $\mathbf{T}\cdot\mathbf{n}$ yields
two linearized jump conditions that are missing from a purely vertical
shear-stress discretization:

1. a tangential shear-stress jump proportional to $(\mu_- - \mu_+)\nabla_h w_I$,
2. a normal viscous pressure jump proportional to
   $-2(\mu_- - \mu_+)\nabla_h\!\cdot\!\mathbf{u}_{h,I}$.

## Allocation

The interfacial shear-stress jump field `dtau` (consumed by
[`diffusion.h`](diffusion.h)) defaults to unallocated (`{{-1}}`) and is
allocated here when at least one internal interface has a viscosity contrast
(or local `scalar mu` is active). Set `viscous_interface_jumps = false` before
`run()` to disable both jump terms. */

bool viscous_interface_jumps = true;
static bool _own_dtau = false;

static inline bool _has_viscous_interface (void)
{
  if (!viscous_interface_jumps || !phase)
    return false;
  if (mu.i >= 0) {
    for (int l = 0; l < nl - 1; l++)
      if (!same_phase(l, l + 1))
        return true;
    return false;
  }
  if (!mul)
    return false;
  for (int l = 0; l < nl - 1; l++)
    if (!same_phase(l, l + 1) && mu_l(l) != mu_l(l + 1))
      return true;
  return false;
}

event init (i = 0)
{
  if (dtau.x.i < 0 && _has_viscous_interface()) {
    dtau = new vector[nl];
    reset ((scalar *){dtau}, 0.);
    _own_dtau = true;
  }
}

/**
## Tangential shear-stress jump

Continuity of the total tangential viscous stress across $z = z_I$,
$$
\displaystyle
\left[\mu\left(\frac{\partial \mathbf{u}_h}{\partial z}
  + \nabla_h w\right)\right]_-^+ = 0,
$$
implies a jump in the vertical shear stress $\mu\,\partial_z \mathbf{u}_h$
across layer interface $l + 1/2$:
$$
\displaystyle
\Delta\boldsymbol{\tau}_{l+1/2}
= \left.\mu_+\frac{\partial \mathbf{u}_h}{\partial z}\right|_+
- \left.\mu_-\frac{\partial \mathbf{u}_h}{\partial z}\right|_-
= (\mu_- - \mu_+)\,\nabla_h w_I.
$$
The interfacial vertical velocity $w_I$ is obtained by linear interpolation
between the two layers straddling the interface,
$$
\displaystyle
w_I = \frac{h_{l+1} w_l + h_l w_{l+1}}{h_l + h_{l+1}},
$$
and the resulting jump $\Delta\boldsymbol{\tau}_{l+1/2}$ is stored in
`dtau.x[0,0,l]` for the implicit vertical diffusion step in
[`diffusion.h`](diffusion.h). */

event viscous_term (i++)
{
  if (dtau.x.i >= 0 && _has_viscous_interface()) {
    scalar wI[];
    for (int l = 0; l < nl - 1; l++) {
      if (!same_phase(l, l + 1)) {
        foreach() {
          double hm = h[0,0,l], hp = h[0,0,l+1];
          wI[] = (hm + hp > dry) ?
            (hp*w[0,0,l] + hm*w[0,0,l+1])/(hm + hp) : 0.;
        }
        foreach() {
          double dmu = mu_at (point, l) - mu_at (point, l + 1);
          foreach_dimension()
            dtau.x[0,0,l] = dmu*(wI[1] - wI[-1])/(2.*Delta);
        }
      }
    }
  }
}

/**
## Normal viscous stress jump

Continuity of the total normal stress across $z = z_I$,
$$
\displaystyle
\left[-p + 2\mu\frac{\partial w}{\partial z}\right]_-^+ = 0,
$$
together with incompressibility ($\partial_z w = -\nabla_h\!\cdot\!\mathbf{u}_h$
on both sides of the interface), produces an effective dynamic pressure jump
applied to every layer $m \le l$ below the interface:
$$
\displaystyle
\Delta p_{\text{visc}}
= p_- - p_+
= 2(\mu_- - \mu_+)\left.\frac{\partial w}{\partial z}\right|_{z_I}
= -2(\mu_- - \mu_+)\,\nabla_h\!\cdot\!\mathbf{u}_{h,I}.
$$
The interfacial horizontal velocity $\mathbf{u}_{h,I}$ is reconstructed by
stress-weighted (harmonic) interpolation across the viscosity jump,
$$
\displaystyle
\mathbf{u}_{h,I}
= \frac{h_{l+1}\mu_-\mathbf{u}_{h,l} + h_l\mu_+\mathbf{u}_{h,l+1}}
       {h_{l+1}\mu_- + h_l\mu_+},
$$
and the horizontal acceleration $-\frac{1}{\rho_f}\nabla_h \Delta p_{\text{visc}}$
is added to `ha` for all layers $0 \le m \le l$. */

event acceleration (i++)
{
  if (_has_viscous_interface()) {
    vector uI[];
    scalar pvi[];
    for (int l = 0; l < nl - 1; l++) {
      if (!same_phase(l, l + 1)) {
        foreach() {
          double mum = mu_at (point, l), mup = mu_at (point, l + 1);
          double hm = h[0,0,l], hp = h[0,0,l+1];
          double den = hp*mum + hm*mup;
          foreach_dimension()
            uI.x[] = den > 0. ?
              (hp*mum*u.x[0,0,l] + hm*mup*u.x[0,0,l+1])/den : 0.;
        }
        foreach() {
          double dmu = mu_at (point, l) - mu_at (point, l + 1);
          double div = 0.;
          foreach_dimension()
            div += (uI.x[1] - uI.x[-1])/(2.*Delta);
          pvi[] = -2.*dmu*div;
        }
        foreach_face() {
          double ax = gmetric(0)*(pvi[-1] - pvi[])/Delta;
          foreach_layer_range (0, l + 1)
            ha.x[] += hf.x[]*ax/face_rho (h, rho, 0);
        }
      }
    }
  }
}

/**
## Cleanup

Finally, we deallocate `dtau` if it was allocated by this module and reset it
to its unallocated sentinel so multiple `run()` calls remain clean. */

event cleanup (t = end)
{
  if (_own_dtau) {
    delete ((scalar *){dtau});
    dtau = (vector){{-1}};
    _own_dtau = false;
  }
}

/**
## See also

* [`viscous_surface.h`](viscous_surface.h) — viscous free-surface boundary
  conditions at $z = \eta$.
* [`multi-phase.h`](multi-phase.h) / [`two-phase.h`](two-phase.h) — immiscible
  multilayer extensions.
* [`tests/viscous_two_phase.c`](tests/viscous_two_phase.c) — two-fluid viscous
  baroclinic wave decay verification.
* [`tests/pb06_zigzag.c`](tests/pb06_zigzag.c),
  [`tests/pb06_varicose.c`](tests/pb06_varicose.c), and
  [`tests/kt94_faraday.c`](tests/kt94_faraday.c) — two-fluid Faraday
  instability verifications. */
