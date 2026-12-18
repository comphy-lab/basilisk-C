# DESIGN.md — Basilisk layered solver (`$BASILISK/layered`)

> **Before compiling any code, load the dev environment:**
> `source ~/.bas_dev_git`
> This is mandatory: agents must never work on the non-dev_git environment.
> If `qcc` still resolves to `/home/jacqhugo/basilisk/src/qcc` after sourcing,
> **stop** — do not compile.

Design/workflow document for the vertically-Lagrangian multilayer solver
living in `src/layered`.
It is meant to be sufficient for a fresh agent to understand the specificities
of the code before reading or modifying it. Theoretical background:
Popinet (2020), hal-02365730 (see `layered/README`).

---

## 1. Big picture

The layered solver discretises a fluid column as `nl` stacked layers
(Lagrangian in the vertical: layer interfaces move with the flow). The
horizontal grid is a standard Basilisk grid (Cartesian quadtree/octree,
possibly MPI-parallel, optionally GPU). Each *field* is therefore a
**block of `nl` scalar fields**, one per layer.

Modules are composable headers, included in order of increasing complexity:

```
hydro.h  →  implicit.h  →  nh.h  (or nh-staggered.h)
        ↘  diffusion.h, remap.h, dr.h / isopycnal.h, coriolis.h,
           entrainment.h, conservation.h, hydro-tension.h, gotm.h, ...
```

A typical case does:

```c
#include "grid/multigrid1D.h"      // or quadtree/octree
#include "layered/hydro.h"
#include "layered/nh-staggered.h"  // replaces nh.h
#include "layered/remap.h"
#include "layered/dr.h"            // buoyancy
...
```

Physics covered: hydrostatic Saint-Venant → non-hydrostatic incompressible
Navier–Stokes with free surface, buoyancy (Boussinesq / isopycnal),
Coriolis, vertical viscosity/diffusion, diapycnal entrainment, surface
tension, GOTM turbulence interface.

---

## 2. Core data model (hydro.h)

Global fields and parameters declared by `hydro.h`:

| Symbol | Meaning |
|---|---|
| `scalar zb[]` | bathymetry (cell-centered) |
| `scalar eta` | free-surface height; `eta_r` is its implicit-solver alias |
| `scalar h` | **block field**: layer thicknesses `h[]` per layer |
| `vector u` | **block vector**: horizontal velocity per layer |
| `double G` | gravity (default 1) |
| `double dry` | dry-cell threshold (1e-12, or 1e-6 in single precision) |
| `double CFL_H` | gravity-wave CFL (default 1e40 → tuned later) |
| `double (*gradient)(double,double,double)` | slope limiter, default `minmod2` |
| `scalar *tracers` | NULL-terminated list of advected layer tracers (default: `u.x[,u.y,u.z]`, plus `w` if non-hydrostatic; empty if `linearised=true`) |
| `int nl` | number of layers (from `grid/layers.h`, default 1) |

Temporary face fields allocated per timestep: `face vector hu, hf, ha`
(face flux `h u`, face height `h_f`, height-weighted face acceleration `h a`).

Key derived quantities: `eta = zb + Σ_l h_l`; total depth `H = Σ h_l`;
layer interfaces `z` are implicit (cumulative sums of `h` over `zb`).

---

## 3. Timestep workflow (event pipeline)

Basilisk runs **events** (`event name (i++) {...}`). Events sharing the same
trigger run in **alphabetical order of their name** (`adapt` is alphabetically
first but runs last because it carries the `last` flag). The `last` in
`(i++, last)` does not mean "runs after the other events": it means the event
*also* executes once after the event loop terminates. The layered solver
plugs into these events; the per-timestep sequence is:

```
face_fields (i++, last)      → compute hu/hf/ha face fields + dt (CFL)
half_advection (i++, last)   → explicit: none; implicit.h: advect to t+(1-θ)dt
viscous_term (i++)           → diffusion.h / nh*.h / entrainment.h hooks
acceleration (i++, last)      → implicit.h builds rhs_eta/alpha_eta;
                               dr.h/coriolis.h add buoyancy/Coriolis
pressure (i++, last)         → hydro.h: apply ha to hu and u, advect tracers;
                               implicit.h: multigrid solve for η; nh.h: coupled
                               (φ, η) multigrid solve
update_eta (i++, last)       → recompute eta = zb + Σ h; free hu/hf
remap (i++, last)            → remap.h: vertical remapping to σ/beta grid
adapt (i++, last)            → TREE only: mesh adaptation
```

Details:

1. **`face_fields`** (`hydro.h`): per face and per layer, face velocity
   `hu = (h_L u_L + h_R u_R)/(h_L + h_R)` when `h_L > 0` or `h_R > 0`, else
   `hu = 0` (**dry guard** — this is where the `dry` threshold acts), face
   height `hf` via a BCG-scheme variant with `minmod2` limiting and a "step
   bathymetry" treatment for dry cells, and `ha = hf·a_baro` with
   `a_baro(eta,i) = G·gmetric(i)·(eta[i-1]-eta[i])/Delta`. The timestep is
   `dt = dtnext(dtmax)` with `dtmax` from a reduction over faces:
   `c = um/CFL + sqrt(G·H_eff)/CFL_H` (with `H_eff = H` hydrostatic,
   `Delta·tanh(H/Delta)` non-hydrostatic).
2. **`advect(tracers, hu, hf, dt)`** (`hydro.h`): CFL-limits `hu` to keep
   `h > 0` (merging excess flux into the layer above to conserve the
   barotropic flux), then a BCG-scheme flux update per tracer:
   `h^{n+1} = h^n + dt·∇·(hu)`, `s^{n+1} = (hs)^* / h^{n+1}`.
3. **`pressure`** (`hydro.h`): `hu += dt·ha`, `u += dt·(ha_L+ha_R)/(hf_L+hf_R)`,
   then `advect(...)`. In 2D, metric terms are added to `u`.
4. **Implicit free surface** (`implicit.h`): two-step θ-scheme
   (`theta_H = 0.5`). `half_advection` advects explicitly to `t+(1-θ)dt`;
   `acceleration` builds the Poisson–Helmholtz operator
   `βη^{n+1} + ∇·(α∇η^{n+1}) = rhs_eta` with `α = -g(θdt)² Σ hf`;
   `pressure` solves it with the multigrid Poisson solver (`mgH` stats),
   then reconstructs `hu = θ(hf·u + dt·ha) - dt·ha`. `rigid=true` gives a
   rigid-lid variant (`β=0`, `eta_r` = lid pressure). `CFL_H` defaults to
   `HUGE` here (unconditionally stable for gravity waves).
5. **Non-hydrostatic** (`nh.h` / `nh-staggered.h`): adds `scalar w, phi`
   (block fields) and solves the **coupled** system for `φ^{n+1}` and
   `η^{n+1}` with the multigrid solver (`mgp` stats). Per column, `φ` is a
   Hessenberg system (`box_matrix` + `solve_hessenberg` from `hessenberg.h`);
   `nh-staggered.h` is a rewritten variant with staggered `w` (layer
   centers) / `φ` (lower interfaces, `φ_nl = 0`), imposing continuity at the
   mid-step `n+θ`. After the solve: `hu += θdt·pg`, `ha += pg`, and
   `w^{n+1} = w* - dt·[φ]/h`, optionally limited by the `breaking`
   parameter (`w_max = breaking·sqrt(G·H)`).
6. **`vertical_diffusion`** (`diffusion.h`): implicit tridiagonal (Thomas
   algorithm) solve per column for vertical diffusion of any tracer;
   Neumann at the free surface (`dst`), Navier-slip at the bottom
   (`s_b`, `lambda_b`). `nu` is the vertical viscosity; horizontal diffusion
   is explicit (`horizontal_diffusion`) or implicit Poisson–Helmholtz
   (`implicit_horizontal_diffusion`).
7. **`vertical_remapping`** (`remap.h`): each timestep (if `nl>1`), layers
   are remapped onto a target distribution `beta[l]` (default uniform;
   `geometric_beta(rmin, top)` for geometric progression) using PPR
   reconstruction — either the Fortran PPR library (`USE_PPR`) or the
   pure-C99 `remapc.h` (default; parabola fits with Neumann/Robin BCs,
   optional monotonic limiting). `HALF` splits the column in two halves.
8. **Buoyancy** (`dr.h` / `isopycnal.h`): advect a tracer `T` (or per-layer
   `drho[l]`), integrate hydrostatic pressure deviation `q` downward from
   the surface (`q = ∫ g Δρ dz`), and add its horizontal gradient to `ha`
   via the `hpg(pg, phi, i, code)` macro (slope-limited interfaces,
   `max_slope = tan(30°)`).
9. **Coriolis/friction** (`coriolis.h`): analytic 2×2 implicit update with
   user macros `K0()` (linear friction), `F0()` (Coriolis), `alpha_H`.
10. **Entrainment** (`entrainment.h`): Hurlburt & Hogan (2000)
    entrainment/detrainment between layers with user parameters `omr`, `Cm`,
    `hmin[]`, `hmax[]`.
11. **Conservation** (`conservation.h`): keeps each layer's total volume
    constant via a uniform upwelling velocity; uses `tag.h` to keep only the
    largest connected basin at init.

Auxiliary modules: `check_eta.h` (consistency warning for implicit η),
`perfs.h` (performance log + gnuplot), `rpe.h` (reference potential energy),
`hydro-tension.h` (surface tension), `gotm.h` (GOTM turbulence interface),
`filter.h` / `engquist.h` (legacy noise filters, obsolete).

---

## 4. Basilisk C: the overload of standard C99

Basilisk C is **not plain C99**: source files are preprocessed by the `qcc`
AST compiler, which rewrites field accesses and loops. Specificities used
throughout `layered/`:

### 4.1 Fields are handles, not arrays
- `typedef struct { int i; } scalar;` — a `scalar` is an index into a
  global attribute/data table. `s[]` inside a loop is rewritten to the
  actual data value; `s[-1]`, `s[1]`, `s[0,0,1]` are stencil accesses
  (last index = layer offset).
- `vector` = struct of scalars per dimension (`v.x`, `v.y`, `v.z`);
  `face vector` = vector of face fields; `tensor` = struct of vectors.
- `coord` = `struct { double x, y, z; }` (plain doubles, for directions).
- **Block fields**: `h = new scalar[nl];` allocates `nl` contiguous scalar
  fields; `foreach_layer()` iterates them. Access combines two indices:
  outside loops use the global `_layer`; inside `foreach()` loops use
  `point.l` (see `grid/layers.h`). `scalar s` in a block context with
  offset: `s[0,0,1]` = layer `l+1`.

### 4.2 Loops
- `foreach() { ... }` — iterate over all (local) cells; provides `Point
  point`, `x, y, z`, `Delta`, `cm[]`, `fm.x[]`, `dv()` in scope.
- `foreach_face()` — iterate over faces (direction inferred from context;
  `face vector` fields indexed per face).
- `foreach_layer()` — iterate over the `nl` layers (alias of
  `foreach_block()`); `_layer` outside loops, `point.l` inside `foreach()`.
- `foreach_dimension()` — iterate over the `dimension` components of a
  vector/coord (`v.x` successively).
- `foreach_child()`, `foreach_level_or_leaf(lev)`, `foreach_segment(...)`,
  `foreach_serial` — tree/multigrid/segment variants.
- **Reductions**: `foreach (reduction(min:dtmax))` / `reduction(+:h1)` /
  `reduction(max:maxres)` — thread/MPI-safe reductions.

### 4.3 Events
- `event name (i = 0) {...}`, `event name (i++)`, `event name (i++, last)`,
  `event name (t = end, last)` — registered in `grid/events.h` and executed
  in a defined order each timestep / at end. Multiple headers can overload
  the same event name; they all run (in registration order).

### 4.4 Other overloads
- `macro` definitions with typed args and default args,
  e.g. `macro number max(number a, number b)`.
- Default argument values: `void f(double x = 0., scalar s = _s)`.
- **Dimensional analysis**: units in brackets after a value,
  e.g. `double G = 1. [1,-2]`-style annotations (`L0 = 1. [1]`,
  `strat = 2e-6 [0,-2]`); checked by qcc (`dimensional (...)`).
- `trace` on functions (logs calls), `NOT_UNUSED`, `[0]`/`[1]` unit tags.
- `new scalar`, `delete ({fields})`, `reset ({fields}, 0.)`,
  `list_append`, `list_len`, `list_copy`, `list_clone` for field lists.
- Limiters: `minmod`, `minmod2` (generalised minmod, `theta=1.3`),
  `superbee`, `sweby` (`utils.h`); assigned via `s.gradient = minmod2`.
- `foreach_dimension()` + `gmetric(i) = 2 fm.x[i]/(cm[i]+cm[i-1])` for
  metric terms.

---

## 5. Practical notes for working with the code

- **Running tests/examples — the makefile recipes.** Any `.c` file can be
  compiled and run with the Basilisk Makefile. The suffix of the target picks
  the backend (`$(BASILISK)/Makefile.defs` pattern rules):

  | Target | Backend | Log file |
  |---|---|---|
  | `make <t>.tst` | default CPU grid of the test (tree unless overridden) | `<t>/log` |
  | `make <t>.ctst` | CPU multigrid (`-grid=multigrid`) | `<t>/clog` |
  | `make <t>.gpu.tst` | GPU via OpenGL (`-grid=gpu/multigrid`) | `<t>.gpu/log` |
  | `make <t>.cuda.tst` | GPU via CUDA (`-grid=cuda/multigrid`) | `<t>.cuda/log` |
  | `make <t>.gpu3D.tst` | GPU OpenGL 3D (`-grid=gpu/multigrid3D`) | `<t>.gpu3D/log` |
  | `make <t>.cuda3D.tst` | GPU CUDA 3D (`-grid=cuda/multigrid3D`) | `<t>.cuda3D/log` |

  Example: `CFLAGS='-DGAUSS_SEIDEL=1' make breaking.tst`.
  A run passes only if: exit code 0, the run finishes without error, AND the
  last line of the log is `PASS`; a `pass` marker file is then created
  (`<t>/pass`, `<t>.gpu/pass`, …) — `runtest` compares the log against
  `<t>.ref`, or `<t>.gpu.ref` / `<t>.cuda.ref` if present (per-backend refs
  take precedence).

  **GPU specifics** (see also the note below — never compile with `BASILISK`
  pointing at the non-dev tree):
  - On Optimus laptops, prefix the make invocation with
    `__NV_PRIME_RENDER_OFFLOAD=1 __GLX_VENDOR_LIBRARY_NAME=nvidia`, and build
    the backend once with `make libgpu.a` in `src/grid/gpu`.
  - Bulk targets in `src/test`: `make gpu-tests`, `make cuda-tests`,
    `make gpu3D-tests`, … — they add `-DPRINTNSHADERS` themselves.
  - Extra flags for a single test go in `CFLAGS` BEFORE the make invocation,
    e.g. `CFLAGS='-DPRINTNSHADERS' make axi.gpu.tst`. Note: a command-line
    `CFLAGS` **replaces** the pattern-rule flags, so you must re-add the grid
    yourself, e.g. `CFLAGS='-grid=gpu/multigrid -DPRINTNSHADERS' make
    axi.gpu.tst`; `gpu-cpu` additionally needs `-cpu`.
  - **Stale `.tst` markers** (e.g. after editing a header every test depends
    on): run `make -k clean` — never `make -B`, and never delete markers by
    hand. To force-rebuild a single test, `touch <t>.c`.
- **Bug-folder test machinery:** each `bug_<slug>/` folder carries a small
  `Makefile` so its tests run with plain `make` from that folder (usually
  with `BASILISK=<repo>/src` passed on the command line):
  ```make
  CFLAGS += -I$(DOCUMENT_ROOT)/sandbox
  CFLAGS += -O2 -disable-dimensions

  include $(BASILISK)/Makefile.defs
  ```
  All the backend recipes of the table above work from there too
  (`make <name>.tst`, `.ctst`, `.gpu.tst`, `.cuda.tst`, …) with the same
  env vars and pass criteria. Note: a test that includes
  `grid/gpu/multigrid.h` verbatim always builds the gpu backend regardless
  of the target suffix — for a pure-CPU reference, swap the include to
  `grid/multigrid.h` (or `grid/quadtree.h` + `-DCPU`) in a scratch copy.
- **Include order matters**: `hydro.h` first (it includes `run.h` and
  `diffusion.h`), then extensions (`implicit.h` is pulled in by `nh.h` /
  `nh-staggered.h`), then physics modules. `nh.h` and `nh-staggered.h` are
  alternative non-hydrostatic extensions — use one, not both.
- **`nl`** must be > 0 (asserted in `defaults0`); set before `run()` via
  e.g. `nl = 5;` or command-line `N_layer` handling in the case file.
- **`linearised = true`** removes `u`/`w` from `tracers` (linear dynamics).
- GPU: see §6.3 — boundary/ghost handling on GPU has known pitfalls;
  `remapc.h` is pure C99 so it runs on GPU, unlike the Fortran PPR.
- TREE adaptation: `eta`/`h` have custom refine/restriction
  (`refine_eta`, `restriction_volume_average`); `conserve_elevation()`
  overloads them with `elevation.h` logic. `eta.restriction` is temporarily
  swapped to `restriction_average` during the multigrid solve.
- `cleanup` events free all `new`'d fields — extend them if you add fields.
- `perfs.h` expects `mgp` (NH) or `mgH` (implicit) to exist.
- Example cases: `$BASILISK/examples/{breaking,lee,shoal,tohoku-hydro,...}.c`;
  in this repo: `multilayer_stratified/ml_convection.c` (1D nh-staggered +
  remap + Boussinesq convection).

---

## 6. Boundary conditions and ghost cells (the pitfall area)

Ghost values are *not* guaranteed fresh. When they are read (stencil
accesses across a periodic or MPI seam, relaxation sweeps), what was last
written to them depends on the backend and on who last called the refresh
machinery. Two bugs found in this solver family live exactly here.

### 6.1 Who refreshes what

- `boundary ({fields})` — refresh ghosts of the given fields (default: all)
  on all levels. Internally it goes through `boundary_internal`
  (`grid/cartesian-common.h`), which **skips fields whose "dirty" flag is
  unset**.
- Dirty flags are set only by writes made inside translated
  `foreach`/`foreach_face` loops (the qcc rewrite marks the written fields).
  **Direct `Point`/`locate` accesses** — the typical pattern inside
  `relax()`, `residual()` and per-column solves — never dirty a field, so a
  following `boundary()` is a **silent no-op** for it. Such code must call
  `boundary_level (list, -1)` (all levels) or `boundary_level (list, lev)`
  explicitly.
- `boundary_flux`, `boundary_level` variants handle face vectors / a single
  level; `boundary_level (phil, lev)` inside a relaxation sweep is the
  canonical way to refresh just the solved fields on one level.

### 6.2 Ghost memory per backend (and consequences for the relaxation)

| backend | periodic ghost storage | consequence |
|---|---|---|
| TREE (quadtree/octree) | **memory-aliased** with the real cells on the other side (`assign_periodic`) | a write is instantly visible through ghost accesses; no refresh needed, ever |
| MULTIGRID (CPU) | separate ghost buffers | ghosts are stale until an explicit `boundary_level` |
| CUDA/GPU | device memory + host mirrors; host `boundary_level` writes the **mirrors only** | device ghosts refreshed by per-launch `apply_bc` chains (`grid/gpu/grid.h`), keyed to dirty flags — see §6.3 |

Two failure modes follow on multigrid/GPU (both invisible on tree, which is
why tests on the default tree grid do not catch them):

1. **Sequential sweep asymmetry.** The default CPU relaxation is
   *sequential in-place* Gauss–Seidel: cells are updated in storage order,
   so a cell at the periodic seam sees a neighbour that has (or has not)
   been updated depending on its position in the sweep. The sweep order is
   not translation-invariant, and a field that should be invariant along
   y (e.g. an x-propagating wave) picks up spurious `u.y` noise at the seam.
   Fix: red-black (checkerboard) ordering — `GAUSS_SEIDEL`. On a cycle,
   *no* sequential order can be translation-invariant, so red-black (or
   Jacobi) is the only systematic cure.
2. **Stale ghosts between colour passes.** `mg_cycle` (`poisson.h`)
   refreshes the solved fields' ghosts once *before* the `nrelax` relax
   calls; it never refreshes **between the two red-black colour passes**.
   On multigrid/GPU the second pass therefore reads pre-sweep ghosts across
   the seam. Beyond the symmetry error, this also lets the nullspace
   (the mean, on a purely periodic problem) drift — invisible to the
   residual-based convergence test, since a constant satisfies the
   operator. Fix: call `boundary_level (phil, lev)` between the two passes
   inside `relax`.

**Relaxation parity gates are inconsistent across files** (stock code) —
with `-DGAUSS_SEIDEL` on CPU, some solves become red-black and others stay
sequential:

| file | relaxer | red-black gate |
|---|---|---|
| `src/poisson.h` (~line 300) | generic `relax` | `GAUSS_SEIDEL \|\| _GPU` |
| `layered/nh.h` (~line 178) | `relax_nh` (Hessenberg) | `GAUSS_SEIDEL \|\| _GPU` |
| `layered/implicit.h` (~line 86) | `relax_hydro` (η) | `_GPU` only |
| `layered/nh-staggered.h` (~line 393) | `relax_nh` (Thomas) | **none — always sequential** |

### 6.3 GPU specifics

- The device-side ghost refresh is a chain of `apply_bc` launch wrappers
  (`grid/gpu/grid.h`) emitted after each translated loop, keyed to the
  fields' dirty flags. Fields **created dynamically by the solver** (the
  `da`/`res` clones of `mg_solve`) and fields written only by direct
  accesses are not (fully) covered: their device ghosts are not refreshed
  even when the host-side `boundary_level` runs (it only updates host
  mirrors, `gpu_boundary_level`, `grid/gpu/gpu.h`). This is an open,
  known bug: the periodic ghost values read back are zeros (see the
  self-contained test `bug_face_vector_gpu.c` in the sandbox).
- The dev branch (`~/basilisk_dev`) contains a partial GPU boundary patch
  (`apply_periodic_face_bc`), but it only fixes the *real* opposite-seam
  faces, not cell ghosts, and never fires for solver-internal loops.
- Practical rules for GPU work: never rely on `boundary()` after
  direct-access writes; check ghost values explicitly (read-back test)
  rather than trusting the host call; `remapc.h` and `foreach_layer`
  translated loops are GPU-safe.

---

## Appendix A — Deep dives

### A.1 `nh-staggered.h` — staggered non-hydrostatic extension


**Staggering.** Unlike `nh.h` (colocated `w`/`phi`, Keller box scheme),
`w_l` is stored at the **center** of layer `l` and `phi_l` at its **lower
interface**, with `phi_nl = 0` at the free surface. Vertical operators:
`(G_v phi)_l = (phi_{l+1}-phi_l)/h_l` and `(D_v G_v phi)_l = (G_v phi)_l -
(G_v phi)_{l-1}` (`(G_v phi)_{-1}=0`). Post-solve correction:
`w_l^{n+1} = w_l* - dt*(G_v phi)_l`.

**Mid-step continuity.** With `theta = theta_H`, mid-step pressure responses
are `w^{n+theta} = w* - theta*dt*G_v phi` and `Q^{n+theta} = Q* -
theta*dt*q_phi + theta^2*dt*q_eta` (the `theta^2` appears because
`implicit.h` stores the theta-weighted end-of-step flux in `hu`).
Incompressibility is imposed at `n+theta`: `D_v w + D_h Q = 0`, giving
`L_phi = -D_v G_v phi - D_h q_phi + theta*D_h q_eta` with
`rhs_phi = -S/(theta*dt)`, `S = D_v w* + D_h Q*`. `theta=1/2` is centered in
time for constant coefficients; `theta=1` is backward Euler.

**Geometric coefficients.** Per vertical face, limited interface slopes
`s_b, s_t` define four coefficients per layer (macro `nh_face_coefficients`):
`Cb=(-h_L+s_b)/(2 hbar dx)`, `Ct=(-h_L-s_t)/(2 hbar dx)`, `Db=(h_R+s_b)/(2 hbar
dx)`, `Dt=(h_R-s_t)/(2 hbar dx)`. Face pressure flux:
`q_{phi,l} = hf_l*(Cb*phi_{L,l} + Db*phi_{R,l} + Ct*phi_{L,l+1} +
Dt*phi_{R,l+1})`; dual horizontal divergence `(D_h q)_l = -C^R_b q_{R,l} -
D^L_b q_{L,l} - C^R_t q_{R,l-1} - D^L_t q_{L,l-1}`. The **same coefficients**
appear in `hpg`, the residual and the relaxation, so the operator is exactly
dual-consistent.

**Coupled solve** (all in `event pressure (i++)`): build `rhs_phi` from
`w` and `hu`; `restriction ({zb, h, hf, alpha_eta})`; then
`mg_solve ({phi, eta_r}, {rhs, rhs_eta}, residual_nh, relax_nh, &alpha_eta,
..., tolerance = TOLERANCE*(hbar/dt)^2)` with `hbar = Σ h·dv / Σ dv`.
`relax_nh` solves the local column exactly with neighbors frozen: the phi
block is tridiagonal (vertical `1/h` terms + C/D horizontal couplings; dry
layers get diagonal 1, `p=0`), eta is a scalar Schur complement — one Thomas
factorization (`nh_thomas_solve`, with non-zero-pivot asserts) is reused for
two right-hand sides (`p0` and unit-eta response `pc`), then
`eta = (rhs_eta - b_eta - r^T p0)/(d - r^T pc)`, `p = p0 - eta*pc`.
Afterwards `ha += pg`, `hu += theta*dt*pg` via `hpg`, `w -= dt*(phi_{l+1}-
phi_l)/h_l` (clipped by `breaking*sqrt(G*H)` if set), and a small
`rhs_eta` correction is passed to the second `implicit.h` pass.

### A.2 `poisson.h` — the multigrid engine

Solves `∇·(alpha ∇a) + lambda a = b`. The layered solver uses the generic
`mg_solve(a, b, residual, relax, data, nrelax, res, minlevel, tolerance)`:
classic linear multigrid on the **correction** — clone `da`/`res` fields, set
`da` boundary conditions to the homogeneous versions of `a`'s, compute the
initial residual, then loop `mg_cycle` until `resa <= tolerance` or
`NITERMAX` (100; at least `NITERMIN=1` cycle). `nrelax` is auto-tuned within
2–100: increased by 1 when a cycle reduces the residual by less than a
factor 1.2, decreased by 1 when by more than a factor 10. Returns
`mgstats {i, resb, resa, sum, nrelax, minlevel}` (the `mgH`/`mgp` of
`perfs.h`). `mg_cycle` is a V-cycle: restrict the residual, sweep levels
`minlevel→maxlevel` (zero guess at the coarsest, bilinear prolongation of the
coarser correction otherwise), `nrelax` relaxations per level with
`boundary_level` between, then `a += da` on the finest grid. The generic
`relax` is pointwise Gauss–Seidel (Jacobi under `JACOBI`, red/black under
`GAUSS_SEIDEL` or `_GPU` — see §6.2 for the per-file gates and the
ghost-refresh pitfalls); `residual` uses face gradients (conservative 2nd
order on TREE). `implicit.h` hand-rolls `relax_hydro`/`residual_hydro` for the
eta equation `beta*eta + ∇·(alpha_eta ∇eta) = rhs_eta` with
`alpha_eta = -g*(theta*dt)^2 Σ_l hf_l` and `beta = 1` (free surface) or
`0` (rigid lid), using `a_baro(eta,i)` as the face gradient.

### A.3 `hessenberg.h` — Hessenberg column solve (used by `nh.h`)

Per column, the Keller box discretisation gives an upper Hessenberg matrix
(upper triangular + one subdiagonal), stored row-major in `double H[nl*nl]`
(assembled by `box_matrix` in `nh.h` from `h`, `zb` slopes, `hf`, eta
coupling). `solve_hessenberg(H, x)` solves `H x = b` in O(nl²) with Givens
rotations ("shifted Hessenberg solve", Henry 1994): read the subdiagonal
into `v`, sweep `k = nl-1…1` annihilating `H[k][k-1]` against `v[k]` while
updating `x` and `v`, then back-substitute the triangular remainder.

### A.4 Vertical diffusion tridiagonal solver (`layered/diffusion.h`)

`vertical_diffusion(point, h, s, dt, D, dst, s_b, lambda_b)` discretises
vertical diffusion implicitly per column as `M s^{n+1} = rhs`:
rhs `= h_l s_l` (+ `D*dt*dst` in the top layer, from the free-surface Neumann
condition `s_nl = s_{nl-1} + dst*h_{nl-1}`); interior `a_l =
-2Ddt/(h_{l-1}+h_l)`, `c_l = -2Ddt/(h_l+h_{l+1})`, `b_l = h_l - a_l - c_l`;
bottom layer uses a **third-order Navier-slip** closure (`det = h_0(h_0+h_1)^2
+ 2λ(3h_0h_1+2h_0^2+h_1^2)`; `nl==1` folds `c_0` into `b_0`). Solved in O(nl)
by the **Thomas algorithm** (forward elimination of `a`, back-substitution).
`nh-staggered.h`'s `nh_thomas_solve` reuses the same pattern for the pressure
column. `event viscous_term` applies this to `u.x` (adding then removing the
pressure acceleration so viscosity sees the accelerated velocity) and, in
`nh*.h`, to `w` with `dwt[]=0`. Horizontal diffusion is separate: explicit
(`horizontal_diffusion`) or implicit Poisson–Helmholtz
(`implicit_horizontal_diffusion` via `poisson()`).

### A.5 `remapc.h` — pure-C99 piecewise-parabolic remapping

`remap_c(npos, nnew, xpos, xnew, nvar, fdat, fnew, f_b, lambda_b, df_b, f_t,
lambda_t, df_t, limiter)` remaps `nvar` fields between two layer grids on the
same interval (asserted). Per old layer `k`:
- **Interface values** (`right_value`): 4th-order polynomial through the
  integrals of the 4 surrounding layers (4×4 moment matrix inverted with
  `smatrix_inverse`); bottom/top layers close it with Neumann (`df != 0`) or
  Robin (`P(0) = f_b + lambda_b P'(0)`) conditions (`remap_neumann` /
  `remap_robin`, explicit 3×3 solutions).
- **Parabola per layer** (`remap_central`): from interface values `s_l, s_r`
  and cell average `f_k`: `C0=s_l, C1=6f_k-2s_r-4s_l, C2=3(s_r+s_l-2f_k)`.
- **Monotonic limiting**: `minmodremap` on slopes plus an extremum check
  (`s_r = 3f_k - 2s_l` etc.); with Neumann-zero BCs the top/bottom layer is
  forced constant, guaranteeing boundedness.
- **Integration**: sweep new intervals, integrating the old parabola piecewise
  in **normalized** coordinates (`a=(x-xk)/dx`, `b=(xe-xk)/dx`) to limit
  round-off on GPU/single precision: `fnew += C[i]/(i+1)*(b^{i+1}-a^{i+1})*dx1`.

`remap.h` calls it every timestep (`nl>1`) with `xpos` = cumulative old `h`,
`xnew` = target `beta[l]*H` (uniform default, `geometric_beta` optional,
`HALF` splits the column), Neumann-zero top/bottom, `cell_lim` toggling the
limiter; thicknesses are re-closed as `znew[l+1]-znew[l]` so `Σ h` matches
exactly. `USE_PPR` switches to the Fortran PPR library; `remapc.h` is the
default because it is C99 and GPU-safe.
