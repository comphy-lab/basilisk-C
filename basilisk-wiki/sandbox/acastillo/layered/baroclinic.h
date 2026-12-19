/**
# Non-Boussinesq Baroclinic Hydrostatic Pressure (`baroclinic.h`)

This is the non-Boussinesq counterpart of upstream
[`layered/dr.h`](/src/layered/dr.h). The momentum equation of the
[multilayer solver](hydro.h) becomes
$$
\begin{aligned}
  \partial_t \left( h \rho \mathbf{u} \right)_k
  + \mathbf{{\nabla}} \cdot \left( h \rho \mathbf{u} \mathbf{u} \right)_k
  & = - \rho_0 g h_k \mathbf{{\nabla}} (\eta)
  {\color{blue} - \mathbf{{\nabla}} (h q')_k + \left[ q'
  \mathbf{{\nabla}} z \right]_k}
\end{aligned}
$$
where the terms in blue have been added and $q'$ is the hydrostatic pressure
anomaly due to spatially varying density $\rho(x,y,l,t)$, which is advected
by the flow:
$$
\begin{aligned}
  \partial_t (h \rho)_k + \mathbf{{\nabla}} \cdot (h \mathbf{u} \rho)_k &= 0,\\
  q'(x,y,z) &= g \int_z^{\eta} \big(\rho(x,y,z') - \bar{\rho}(z')\big)\,dz'.
\end{aligned}
$$
Here $\bar{\rho}_l$ is the phase reference density (`rho_ref`, when
[`multi-phase.h`](multi-phase.h) or
[`multi-phase-implicit.h`](multi-phase-implicit.h) is active, avoiding
double-counting sharp immiscible phase jumps) and $\bar{\rho}_l = \rho_0$
otherwise.
*/

scalar rho_ref = {-1};
static bool _own_rho_ref = false;

event defaults (i = 0)
{
  init_local_rho (advect_rho = true);
#ifdef MULTI_PHASE_H
  if (rho_ref.i < 0) {
    rho_ref = new scalar[nl];
    _own_rho_ref = true;
    for (int k = 0; k < n_phases; k++) {
      double rk = multi_rho[k];
      int l0 = multi_l0[k], l1 = multi_l1[k];
      foreach()
        foreach_layer_range (l0, l1)
          rho_ref[] = rk;
    }
  }
#endif
}

event cleanup (t = end, last)
{
  if (_own_rho_ref && rho_ref.i >= 0) {
    delete ({rho_ref});
    rho_ref = (scalar){-1};
    _own_rho_ref = false;
  }
}

/**
The baroclinic pressure-gradient terms in blue are added to the face
acceleration field `ha` in `event baroclinic`, immediately before
[`implicit.h`](implicit.h)'s `event acceleration` so the semi-implicit
free-surface and multi-interface solvers see the baroclinic forcing in their
right-hand side. */

event baroclinic (i++)
{
  if (rho.i >= 0) {

    /**
    The hydrostatic pressure anomaly $q'$ is stored on the interfaces
    between layers (consistently with the Keller box scheme discretisation,
    see [Popinet, 2020](/Bibliography#popinet2020)). */

    scalar q = new scalar[nl];
    foreach() {
      double ph = 0.;
      for (point.l = nl - 1; point.l >= 0; point.l--) {
        double rref = rho_ref.i >= 0 ? rho_ref[] : rho0;
        ph += G*(rho[] - rref)*h[];
        q[] = ph;
      }
    }

    /**
    Once $q'$ is known, the horizontal baroclinic acceleration
    $-\frac{1}{\rho_f}\big(\mathbf{\nabla}(h q')_k - [q'\mathbf{\nabla} z]_k\big)$
    is added to `ha` using the
    [pressure-gradient macro](hydro.h#horizontal-pressure-gradient). */

    foreach_face()
      hpg (pg, q, 0,
           ha.x[] += pg);
    delete ({q});
  }
}

/**
## See also

* [`layered/dr.h`](/src/layered/dr.h) — upstream Boussinesq buoyancy module.
* [`properties.h`](properties.h) — local density (`rho`, `init_local_rho()`)
  and viscosity (`mu`) primitives.
* [`multi-phase.h`](multi-phase.h) /
  [`multi-phase-implicit.h`](multi-phase-implicit.h) — immiscible multi-fluid
  extensions that compose with `baroclinic.h` without double-counting.

## References

~~~bib
@article{popinet2020,
  title = {A vertically-Lagrangian, non-hydrostatic, multilayer model
           for multiscale free-surface flows},
  author = {Popinet, St\'ephane},
  journal = {Journal of Computational Physics},
  volume = {418},
  pages = {109609},
  year = {2020},
  doi = {10.1016/j.jcp.2020.109609}
}
  ~~~
*/
