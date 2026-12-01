/**
# Subcritical transition in 2D viscoelastic Kolmogorov flow

This program integrates the two-dimensional Oldroyd-B (or FENE-P) equations
with Kolmogorov forcing,
$$
\rho(\partial_t \mathbf{u} + \mathbf{u}\cdot\nabla\mathbf{u}) = -\nabla p
+ \eta_s \nabla^2 \mathbf{u} + \nabla\cdot\boldsymbol{\tau}_p
+ \eta_0 K^2 \sin(Ky)\,\mathbf{e}_x, \qquad \nabla\cdot\mathbf{u} = 0,
$$
$$
\boldsymbol{\tau}_p + \lambda\,\overset{\nabla}{\boldsymbol{\tau}}_p
= \mu_p (\nabla\mathbf{u} + \nabla\mathbf{u}^T)
+ \lambda\kappa\nabla^2\boldsymbol{\tau}_p,
$$
using the [log-conformation](/src/log-conform.h) scheme and an implicit
polymer stress diffusion $\kappa$ (the $\kappa\nabla^2\mathbf{A}$ term of
Sureshkumar & Beris 1995, as in Lewy & Kerswell 2025). It starts from the
**exact laminar state** plus a controlled, divergence-free perturbation of
given amplitude, shape and seed, on a fixed uniform grid. It is the code used
for the study of the subcritical transition and of the effect of $\kappa$ and
grid resolution (see the [README](README)).

Box: $L_y = 2\pi$, $L_x = N_X\, 2\pi$, both periodic; forcing wavenumber $K$.
Dimensionless groups, with $U_0 = 1$ the Newtonian laminar amplitude:
$$
Re = \frac{\rho U_0}{\eta_0 K}, \qquad Wi = \lambda U_0 K, \qquad
\beta = \frac{\eta_s}{\eta_0}.
$$

## Default run: linear growth rate

Run without arguments, the program reproduces one point of the linear
stability analysis: Re = 0.5, $\beta$ = 0.95, K = 2, $\kappa = 10^{-3}$,
Wi = 20, box $4\pi\times 2\pi$, $256\times 128$ cells, random perturbation
of rms amplitude $A_0 = 10^{-2}$ (about 45 minutes on one core). A
Fourier-Galerkin eigenvalue solver for the same linearised equations gives
a leading growth rate $\sigma = 0.03185$ at $k_x = 1/2$.

This unstable mode has zero average over $y$, so it does not show in the
$y$-averaged diagnostic $|v_1|$ (the $k_x = 1/2$ mode of $v$). Its quadratic
self-interaction does: the $k_x = 1$ diagnostic $|v_2|$ grows at
$2\sigma = 0.06371$ once the initial transient has decayed.

## Usage

    ./kpert Wi beta A0 SEED LEVEL TEND

Environment variables (all optional):

    PERT_RE     Reynolds number                          (default 0.5)
    PERT_K      forcing wavenumber K                     (default 2)
    PERT_NX     box length Lx = NX 2 pi                  (default 2)
    PERT_KAPPA  polymer stress diffusion kappa           (default 1e-3)
    PERT_L2     FENE-P L^2 (unset or <= 0: Oldroyd-B)
    PERT_MODE   noise (default): random divergence-free velocity field,
                                 Fourier modes 0 < |k| <= PERT_KMAX
                mode:            single streamfunction mode
                                 psi = cos(PERT_KX x) cos(PERT_KY y)
                tau:             random perturbation of tau_p.xy
                                 (amplitude A0 in units of mu_p/lambda)
    PERT_KMAX (default 8)   PERT_KX (default 1)   PERT_KY (default 0)
                (wavenumbers as integers per box)
    PERT_LIMIT=1  minmod2 slopes on the log-conformation
    PERT_DT     maximum time step                        (default 1e-3)
    PERT_DTF    frame interval (unset: no frames)
    PERT_TOL    Poisson/projection tolerance             (default 1e-6;
                Basilisk's 1e-3 leaves a velocity floor of about 3e-5)
    PERT_CHECKPOINT=1  write `restart` every 5 time units and at the end,
                and resume from an existing `restart` (e.g. to quench a
                saturated state to a new Wi: the laminar reference is then
                recomputed at the new Wi)

`A0` is the rms velocity of the perturbation relative to $U_0$. `A0 = 0` is
the control run: anything that grows there is numerical.

The diffusion is exact for Oldroyd-B, where $\boldsymbol{\tau}_p$ is linear
in $\mathbf{A}$; with FENE-P, tr A is recomputed from $\boldsymbol{\tau}_p$.

## Output

`scan.dat` (every 10 steps), columns

    t dt KE Ev Etyy Du2 Dtau2 |v1| |v2| |v3| |v4| max|v| max(trA) c1 s1 c2 s2 c3 s3 c4 s4

* `Ev` = $\langle v^2\rangle$ and `Etyy` = $\langle\tau_{yy}^2\rangle$ vanish
  in the laminar state;
* `Du2`, `Dtau2`: distance to the laminar state;
* `|vk|`: amplitude of the $k_x = 2\pi k/L_x$ Fourier mode of $v$, with
  complex coefficients `ck sk`; phase $= \arctan(-s_k/c_k)$, phase speed
  $= -\dot\phi/k_x$.

With `PERT_DTF`, frames of vorticity and tr$\,\boldsymbol{\tau}_p$ are
written to `frames/` with `output_matrix()`. */

#include "grid/multigrid.h"
#include "navier-stokes/centered.h"
#include "log-conform.h"
#include "diffusion.h"

double L2 = 1e30;
static void fenep (double trA, double * nu, double * eta) {
  *eta = 1;
  *nu = 1./(1. - trA/L2);
}
event defaults (i = 0) {
  f_s = fenep;
  f_r = fenep;
}

double RE = 0.5, WI = 20., BETA = 0.95, K = 2., A0 = 1e-2, TEND = 150.;
int LEVEL = 7, NX = 2, SEED = 1, KMAX = 8, KX = 1, KY = 0;
double DTF = 0.;
double KAPPA = 1e-3;
bool CHECKPOINT = false, restored = false;
char MODE[16] = "noise";

scalar lam[], mupd[];
face vector muv[], av[];
scalar ub[], txxb[], txyb[];      // laminar base state (for deviations)
double tnext_frame = 0.;
int iframe = 0;

#define ETA0 (1./(RE*K))
#define NKX 4

int main (int argc, char * argv[])
{
  if (argc > 1) WI    = atof (argv[1]);
  if (argc > 2) BETA  = atof (argv[2]);
  if (argc > 3) A0    = atof (argv[3]);
  if (argc > 4) SEED  = atoi (argv[4]);
  if (argc > 5) LEVEL = atoi (argv[5]);
  if (argc > 6) TEND  = atof (argv[6]);
  char * e;
  if ((e = getenv ("PERT_RE")))   RE   = atof (e);
  if ((e = getenv ("PERT_K")))    K    = atof (e);
  if ((e = getenv ("PERT_NX")))   NX   = atoi (e);
  if ((e = getenv ("PERT_KMAX"))) KMAX = atoi (e);
  if ((e = getenv ("PERT_KX")))   KX   = atoi (e);
  if ((e = getenv ("PERT_KY")))   KY   = atoi (e);
  if ((e = getenv ("PERT_DTF")))  DTF  = atof (e);
  if ((e = getenv ("PERT_KAPPA"))) KAPPA = atof (e);
  if ((e = getenv ("PERT_MODE"))) { strncpy (MODE, e, 15); MODE[15] = '\0'; }
  L2 = ((e = getenv ("PERT_L2")) && atof (e) > 0.) ? atof (e) : 1e30;
  CHECKPOINT = (e = getenv ("PERT_CHECKPOINT")) && atoi (e);

  dimensions (nx = NX, ny = 1);
  L0 = NX*2.*pi;
  origin (-L0/2., -pi);
  periodic (right);
  periodic (top);

  mu = muv;
  a = av;
  lambda = lam;
  mup = mupd;
  DT = (e = getenv ("PERT_DT")) ? atof (e) : 1e-3;

  init_grid (NX*(1 << LEVEL));     // NX*2^LEVEL cells along x, 2^LEVEL along y
  run();
}

/** Barrier-safe dump: write to a temporary file, then rename. */
void safe_dump (const char * file)
{
  char tmp[200];
  sprintf (tmp, "%s.tmp", file);
  dump (file = tmp, unbuffered = true);
#if _MPI
  MPI_Barrier (MPI_COMM_WORLD);
#endif
  if (pid() == 0)
    rename (tmp, file);
#if _MPI
  MPI_Barrier (MPI_COMM_WORLD);
#endif
}

/** Deterministic RNG, identical on every rank (decomposition independent). */
static unsigned long long rs = 88172645463325252ULL;
static double urand (void) {     // uniform in [0,1)
  rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
  return (rs >> 11)*(1./9007199254740992.);
}

/** ## Exact laminar state

Steady simple shear of this FENE-P (relaxation nu A - I, nu = 1/(1-trA/L2))
at local rate g, with W = lambda g:
    L2 nu^3 - (L2+2) nu^2 - 2 W^2 = 0,
    tau_xy = (mu_p/lambda) W/nu,  tau_xx = (mu_p/lambda) 2 W^2/nu^2, tau_yy = 0,
    trA = (2 + 2 W^2/nu^2)/nu.
Momentum (x-independent): eta_s g + tau_xy(g) = eta0 K cos(K y). */

static double nu_of_W (double W)
{
  if (L2 > 1e20) return 1.;
  double n = 1. + cbrt (2.*W*W/L2);
  for (int it = 0; it < 100; it++) {
    double f = L2*n*n*n - (L2 + 2.)*n*n - 2.*W*W;
    double df = 3.*L2*n*n - 2.*(L2 + 2.)*n;
    double dn = f/df;
    n -= dn;
    if (fabs (dn) < 1e-15*n) break;
  }
  return n;
}

#define NT 8192
static double tb_u[NT], tb_txx[NT], tb_txy[NT], tb_tr[NT];

static void build_base (void)
{
  double lam0 = WI/K, mup0 = (1. - BETA)*ETA0, etas = BETA*ETA0;
  double per = 2.*pi/K, h = per/NT, g[NT];
  for (int j = 0; j < NT; j++) {
    double y = j*h, R = ETA0*K*cos(K*y);
    if (WI <= 0.) { g[j] = R/ETA0; }
    else {
      double lo = 0., hi = fabs(R)/etas, s = R >= 0. ? 1. : -1.;
      for (int it = 0; it < 80; it++) {      // bisection: residual is monotone in g
	double gm = 0.5*(lo + hi), W = lam0*gm;
	double res = etas*gm + mup0/lam0*W/nu_of_W (W) - fabs(R);
	if (res > 0.) hi = gm; else lo = gm;
      }
      g[j] = s*0.5*(lo + hi);
    }
    double W = lam0*g[j], n = nu_of_W (W);
    tb_txy[j] = WI > 0. ? mup0/lam0*W/n : 0.;
    tb_txx[j] = WI > 0. ? mup0/lam0*2.*W*W/(n*n) : 0.;
    tb_tr[j]  = (2. + 2.*W*W/(n*n))/n;
  }
  // u(y) = integral of g (trapezoid), zero mean; u is odd about y = 0
  tb_u[0] = 0.;
  for (int j = 1; j < NT; j++)
    tb_u[j] = tb_u[j-1] + 0.5*h*(g[j-1] + g[j]);
  double m = 0.;
  for (int j = 0; j < NT; j++) m += tb_u[j];
  m /= NT;
  for (int j = 0; j < NT; j++) tb_u[j] -= m;
  double umax = 0.;
  for (int j = 0; j < NT; j++) umax = max (umax, fabs (tb_u[j]));
  fprintf (stderr, "# laminar amplitude max|U| = %.6f (Newtonian: 1)\n", umax);
}

static double interp (const double * tb, double y)
{
  double per = 2.*pi/K, s = fmod (y, per);
  if (s < 0.) s += per;
  double q = s/per*NT;
  int j = (int) q;
  double w = q - j;
  return (1. - w)*tb[j % NT] + w*tb[(j + 1) % NT];
}

event init (i = 0)
{
  char * e;
  if ((e = getenv ("PERT_LIMIT")) && atoi (e)) {
    tau_p.x.x.gradient = tau_p.x.y.gradient = tau_p.y.y.gradient = minmod2;
    fprintf (stderr, "# limiter: minmod2 on log-conformation\n");
  }
  if (pid() == 0) system ("mkdir -p frames");
#if _MPI
  MPI_Barrier (MPI_COMM_WORLD);
#endif

  TOLERANCE = (e = getenv ("PERT_TOL")) ? atof (e) : 1e-6;
  fprintf (stderr, "# TOLERANCE = %g\n", TOLERANCE);
  if (CHECKPOINT && restore ("restart")) {
    restored = true;
    build_base();                         // laminar reference at the current Wi
    foreach() {
      ub[] = interp (tb_u, y);
      txxb[] = interp (tb_txx, y);
      txyb[] = interp (tb_txy, y);
    }
    // trA is not carried through dump/restore: recompute it from tau_p
    scalar tA = trA;
    double lam0 = WI/K, mup0 = (1. - BETA)*ETA0;
    foreach() {
      double trM = dimension + (WI > 0. ? lam0/mup0*(tau_p.x.x[] + tau_p.y.y[]) : 0.);
      tA[] = trM/(1. + trM/L2);
    }
    FILE * fp = fopen ("frames/times.txt", "r");
    if (fp) { int c; while ((c = fgetc (fp)) != EOF) if (c == '\n') iframe++; fclose (fp); }
    fprintf (stderr, "# restarted (frame %d)\n", iframe);
  }
  else {
    build_base();
    scalar tA = trA;
    foreach() {
      ub[] = interp (tb_u, y);
      txxb[] = interp (tb_txx, y);
      txyb[] = interp (tb_txy, y);
      u.x[] = ub[];
      u.y[] = 0.;
      tau_p.x.x[] = txxb[];
      tau_p.x.y[] = txyb[];
      tau_p.y.y[] = 0.;
      if (!is_constant (trA)) tA[] = interp (tb_tr, y);
    }

    /* Perturbation shape (unit rms after normalisation). Wavenumbers are
       integers per box: kx -> 2π kx/Lx, ky -> ky (Ly = 2π). */
    rs ^= 0x9E3779B97F4A7C15ULL*(unsigned long long) SEED;
    for (int k = 0; k < 10; k++) urand();
    vector up[];
    scalar sp[];
    foreach() { up.x[] = up.y[] = sp[] = 0.; }
    bool tau_mode = !strcmp (MODE, "tau");
    if (!strcmp (MODE, "mode")) {
      double kx = 2.*pi*KX/L0, ky = KY;
      foreach() {          // psi = cos(kx x) cos(ky y); u = psi_y, v = -psi_x
	up.x[] = - ky*cos(kx*x)*sin(ky*y);
	up.y[] =   kx*sin(kx*x)*cos(ky*y);
      }
    }
    else {                 // random phases, flat velocity spectrum, 0 < |k| <= KMAX
      for (int i = 0; i <= KMAX*NX; i++)
	for (int j = -KMAX; j <= KMAX; j++) {
	  double kx = 2.*pi*i/L0, ky = j, kk = sqrt (kx*kx + ky*ky);
	  if ((i == 0 && j <= 0) || kk > KMAX + 1e-9) continue;
	  double c = 2.*urand() - 1., ph = 2.*pi*urand();
	  foreach() {
	    double s = sin(kx*x + ky*y + ph);
	    if (tau_mode)
	      sp[] += c*cos(kx*x + ky*y + ph);
	    else {         // psi = c cos(k.x + ph)/|k|
	      up.x[] += - c*ky/kk*s;
	      up.y[] +=   c*kx/kk*s;
	    }
	  }
	}
    }
    double s2 = 0., vol = 0.;
    foreach (reduction(+:s2) reduction(+:vol)) {
      s2 += (tau_mode ? sq(sp[]) : sq(up.x[]) + sq(up.y[]))*dv();
      vol += dv();
    }
    double fac = s2 > 0. ? A0/sqrt (s2/vol) : 0.;
    double tscale = WI > 0. ? (1. - BETA)*ETA0/(WI/K) : 0.;
    foreach() {
      if (tau_mode)
	tau_p.x.y[] += fac*tscale*sp[];
      else
	foreach_dimension()
	  u.x[] += fac*up.x[];
    }
    fprintf (stderr, "# perturbation: mode %s A0 %g seed %d (kmax %d, kx %d, ky %d)\n",
	     MODE, A0, SEED, KMAX, KX, KY);
  }

  if (pid() == 0) {
    FILE * fp = fopen ("params.txt", "w");
    fprintf (fp, "Re %g\nWi %g\nbeta %g\nL2 %g\nK %g\nNX %d\nA0 %g\nseed %d\n"
	     "mode %s\nkmax %d\nkx %d\nky %d\nLEVEL %d\nTEND %g\nDT %g\nkappa %g\n",
	     RE, WI, BETA, L2, K, NX, A0, SEED, MODE, KMAX, KX, KY, LEVEL, TEND, DT, KAPPA);
    fclose (fp);
  }
  fprintf (stderr, "# Re %g Wi %g beta %g L2 %g K %g NX %d LEVEL %d TEND %g DT %g KAPPA %g\n",
	   RE, WI, BETA, L2, K, NX, LEVEL, TEND, DT, KAPPA);
  tnext_frame = t;
}

event properties (i++)
{
  double etas = (WI > 0. ? BETA : 1.)*ETA0;
  foreach_face()
    muv.x[] = fm.x[]*etas;
  foreach() {
    lam[]  = WI > 0. ? WI/K : 0.;
    mupd[] = WI > 0. ? (1. - BETA)*ETA0 : 0.;
  }
}

/** Polymer stress diffusion (PERT_KAPPA > 0). Runs after log-conform's
tracer_advection, so tau_p is up to date; log-conform rebuilds log(A)
from tau_p at the next step, so the diffused stress is carried on. */
event tracer_diffusion (i++)
{
  if (KAPPA <= 0. || WI <= 0.)
    return 0;
  face vector kap[];
  foreach_face()
    kap.x[] = fm.x[]*KAPPA;
  diffusion (tau_p.x.x, dt, kap);
  diffusion (tau_p.x.y, dt, kap);
  diffusion (tau_p.y.y, dt, kap);
  if (L2 < 1e29) {                 // FENE-P: keep trA consistent with tau_p
    scalar tA = trA;
    double lam0 = WI/K, mup0 = (1. - BETA)*ETA0;
    foreach() {
      double trM = dimension + lam0/mup0*(tau_p.x.x[] + tau_p.y.y[]);
      tA[] = trM/(1. + trM/L2);
    }
  }
}

event acceleration (i++)
{
  foreach_face(x)
    av.x[] += ETA0*K*K*sin(K*y);
}

event logfile (i += 10)
{
  double s[7 + 2*NKX];
  for (int k = 0; k < 7 + 2*NKX; k++) s[k] = 0.;
  double vmax = 0., trmax = 0.;
  foreach (serial) {
    double w = dv();
    s[0] += 0.5*(sq(u.x[]) + sq(u.y[]))*w;
    s[1] += sq(u.y[])*w;
    s[2] += sq(tau_p.y.y[])*w;
    s[3] += (sq(u.x[] - ub[]) + sq(u.y[]))*w;
    s[4] += (sq(tau_p.x.x[] - txxb[]) + 2.*sq(tau_p.x.y[] - txyb[]) + sq(tau_p.y.y[]))*w;
    s[5] += w;
    for (int k = 1; k <= NKX; k++) {
      double kx = 2.*pi*k/L0;
      s[5 + 2*k - 1] += u.y[]*cos(kx*x)*w;
      s[5 + 2*k]     += u.y[]*sin(kx*x)*w;
    }
    vmax = max (vmax, fabs (u.y[]));
    if (!is_constant (trA)) { scalar tA = trA; trmax = max (trmax, tA[]); }
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, s, 7 + 2*NKX, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, &vmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, &trmax, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);
#endif
  double V = s[5];
  if (pid() == 0) {
    static FILE * fp = NULL;
    if (!fp) {
      bool fresh = !restored || access ("scan.dat", F_OK) != 0;
      fp = fopen ("scan.dat", fresh ? "w" : "a");
      if (fresh)
	fprintf (fp, "# t dt KE Ev Etyy Du2 Dtau2 v1 v2 v3 v4 vmax trAmax c1 s1 c2 s2 c3 s3 c4 s4\n");
    }
    fprintf (fp, "%.6f %.3e %.10e %.6e %.6e %.6e %.6e", t, dt,
	     s[0]/V, s[1]/V, s[2]/V, s[3]/V, s[4]/V);
    for (int k = 1; k <= NKX; k++)
      fprintf (fp, " %.6e", 2.*sqrt (sq(s[5 + 2*k - 1]) + sq(s[5 + 2*k]))/V);
    fprintf (fp, " %.6e %.6e", vmax, trmax);
    for (int k = 1; k <= NKX; k++)
      fprintf (fp, " %.6e %.6e", 2.*s[5 + 2*k - 1]/V, 2.*s[5 + 2*k]/V);
    fputc ('\n', fp);
    fflush (fp);
  }
  if (s[0] != s[0]) {
    fprintf (stderr, "# NaN detected at t = %g, stopping\n", t);
    return 1;
  }
}

event frames (i++)
{
  if (DTF > 0. && tnext_frame < t - DTF) tnext_frame = t;   // after restore() the init-time t reads 0
  if (DTF <= 0. || t < tnext_frame - 1e-9)
    return 0;
  tnext_frame += DTF;
  scalar omega[], trt[];
  vorticity (u, omega);
  foreach()
    trt[] = tau_p.x.x[] + tau_p.y.y[];
  char name[80];
  int n = NX*(1 << LEVEL);
  sprintf (name, "frames/omega-%05d.bin", iframe);
  output_matrix (omega, n = n, linear = true, file = name);
  sprintf (name, "frames/trtau-%05d.bin", iframe);
  output_matrix (trt, n = n, linear = true, file = name);
  if (pid() == 0) {
    FILE * fp = fopen ("frames/times.txt", "a");
    fprintf (fp, "%d %g 0\n", iframe, t);
    fclose (fp);
  }
  iframe++;
}

event checkpoint (t += 5.)
{
  if (CHECKPOINT && t > 0.)
    safe_dump ("restart");
}

event end (t = TEND)
{
  if (CHECKPOINT)
    safe_dump ("restart");
  fprintf (stderr, "# reached TEND = %g\n", t);
}

/**
## Results

After the decaying transient ($t \lesssim 50$), $|v_2|$ grows at the
rate predicted by linear stability. With this grid the fitted rate is
within 1 % of $2\sigma$; on a $128\times 64$ grid (`./kpert 20 0.95 1e-2 1 6 150`)
the error is up to 11 %, because the diffusive stress layer
$\sqrt{\kappa\lambda}$ is then only about one cell wide.

~~~gnuplot Growth of the $k_x = 1$ mode of $v$
set logscale y
set format y '10^{%T}'
set xlabel 't'
set ylabel '|v_2|'
set key bottom right
f(x) = exp(b + s*x)
b = -20.; s = 0.06
fit [80:150] f(x) 'scan.dat' u 1:9 via b, s
plot 'scan.dat' u 1:9 w l lw 2 t 'Basilisk', \
     [80:150] f(x) w l dt 2 lw 2 t sprintf('fit: rate %.5f', s), \
     [80:150] exp(b + 0.06371*(x - 115.) + s*115.) w l dt 3 lw 2 t '2 sigma = 0.06371 (linear stability)'
~~~

## References

~~~bib
@article{lewy2025,
  author  = {Lewy, T. and Kerswell, R. R.},
  title   = {Revisiting two-dimensional viscoelastic {Kolmogorov} flow:
             a centre-mode-driven transition},
  journal = {J. Fluid Mech.},
  volume  = {1007},
  pages   = {A55},
  year    = {2025},
  doi     = {10.1017/jfm.2025.119}
}

@article{sureshkumar1995,
  author  = {Sureshkumar, R. and Beris, A. N.},
  title   = {Effect of artificial stress diffusivity on the stability of
             numerical calculations and the flow dynamics of time-dependent
             viscoelastic flows},
  journal = {J. Non-Newtonian Fluid Mech.},
  volume  = {60},
  pages   = {53--80},
  year    = {1995}
}
~~~
*/
