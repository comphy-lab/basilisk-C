/**
# Elastic instability in a periodic serpentine channel

A dilute polymer solution flows at vanishing inertia through a
two-dimensional channel made of semicircular half-rings of alternating
curvature. Streamline curvature and polymer stretching make the steady
flow unstable above a critical Weissenberg number; at high Wi the flow
becomes unsteady and irregular ("elastic turbulence"). This page computes
that flow at **Wi = 20** and makes two movies of it: the polymer stress
field and passive tracer particles.

*Movies (coming soon): the polymer stress field (principal stress
difference, proportional to the flow birefringence) and passive tracers
released across the channel at the first bend, coloured by their release
position, at Wi = 20. They are made by this code on 48 MPI processes and
will be linked here.*

The movies are computed on a cluster (see [Running](#running)):
the flow needs several polymer relaxation times $\lambda$ (here
$\lambda = 50$ time units) to develop, which is far beyond what the
Basilisk server can run. The code below is exactly the one used.

## Geometry and units

The channel is a row of $N = 10$ half-rings of inner radius
$R_i = 0.125$ and outer radius $R_o = 0.625$ (width $w = 0.5$), lower and
upper half-rings alternating along $y = 0$. The domain is periodic in
$x$ with period $L = 20 R_c = 7.5$, $R_c = (R_i + R_o)/2$, so the walls
are those of an infinitely long serpentine (the experimental channels of
Souliès et al., Phys. Fluids 29, 083102, 2017, have $R_i/R_o = 0.2$, with
$R_i$ = 50 µm). The walls are [embedded boundaries](/src/embed.h) defined
by the exact level set `channel_level_set()`.

The fluid has unit density and unit total viscosity $\eta_0 = \eta_s +
\eta_p$ with viscosity ratio $\beta = \eta_s/\eta_0 = 0.768$. The flow
rate per unit depth $Q$ is held fixed by a body force (see [flow-rate
control](#flow-rate-control)), and

$$
Re = \frac{\rho Q}{\eta_0} = 0.1, \qquad
Wi = \frac{\lambda Q}{w^2} = \frac{\lambda \bar U}{w},
$$

with $\bar U = Q/w$ the mean velocity. The body force needed to keep $Q$
constant measures the flow resistance.

## Constitutive model and numerics

The polymer is described by the
[log-conformation](log-conform-wallgrad.h) formulation of the
Oldroyd-B model, written as a Giesekus model with a negligible mobility
$\alpha = 2.6\times 10^{-7}$ (so effectively Oldroyd-B; the Giesekus
relaxation step is solved exactly, see
[giesekus_relaxation.h](giesekus_relaxation.h)). The solver is the
[centered Navier--Stokes solver](/src/navier-stokes/centered.h) on a
quadtree, uniformly refined to level 10 in the fluid
($\Delta = L/1024 = 7.3\times 10^{-3}$, 68 cells across the channel).

Three changes to the standard embedded-boundary treatment, described in
[wall_fix.h](wall_fix.h), are needed for long, stable runs at high Wi:

1. the velocity gradient that stretches the polymers is computed in cut
   cells and next to the wall by a quadratic least-squares fit through the
   fluid velocities and the no-slip wall, instead of centred differences
   which use the (meaningless) velocities inside the solid;
2. the polymer force is computed from stress differences taken only
   between connected fluid cells;
3. the time step obeys an elastic CFL condition,
   $\Delta t \leq 0.5\,\Delta/\sqrt{\sigma_1 + G}$, with $\sigma_1$ the
   largest principal polymer stress and $G = \eta_p/\lambda$ the modulus;
   the Poisson tolerance is $10^{-9}$.

## Outputs

* `log`: one line every 0.1 time units: time, fluid area, mean velocity,
  maximum speed, maximum stress, smallest eigenvalue of the conformation
  tensor (must stay positive), number of fluid cells, Re, Wi, body force
  (flow resistance), time steps.
* `probes.csv`: velocity and stress at the middle of each half-ring, on
  the centreline and near the inner wall, every time step.
* `stress.mp4` and `particles.mp4`: the two movies (one frame every
  `movie_dt`). Without `ffmpeg`, Basilisk writes raw PPM streams
  (`stress.mp4.ppm`...) which can be converted with
  `ffmpeg -i stress.mp4.ppm stress.mp4`.
* `restart_tXXXX.XXX.dump` (and `.state`): restart files, every time unit.
* optional VTU snapshots (`SERPENTINE_VTU=1`).

## Running

The default case is Wi = 20 from rest up to t = 300 (6 relaxation
times):

~~~bash
qcc -O2 -disable-dimensions serpentine.c -o serpentine \
    -L$BASILISK/gl -lglutils -lfb_tiny -lm
./serpentine [Wi] [END_TIME] 2> log
~~~

It takes about three days on 48 MPI processes (one node):

~~~bash
CC99='mpicc -std=c99 -D_GNU_SOURCE=1' qcc -D_MPI=1 -O2 -disable-dimensions \
    serpentine.c -o serpentine -L$BASILISK/gl -lglutils -lfb_tiny -lm
mpirun -np 48 ./serpentine 20 300 2> log
~~~

With MPI, processes on one node are about three times faster than the
same number of OpenMP threads; more nodes do not help at this resolution.

Other settings are read from environment variables:

| variable | default | meaning |
|---|---|---|
| `SERPENTINE_RESTART` | | restart from this dump (with its `.state` file) |
| `SERPENTINE_STRESS_SCALE` | 1 | multiply the restored polymer stress (see [restarts](#restarts)) |
| `SERPENTINE_MOVIE_DT` | 0.25 | interval between movie frames (0: no movies) |
| `SERPENTINE_STRESS_RANGE` | | min,max of $\log_{10}(\sigma_1-\sigma_2)/G$ in the stress movie |
| `SERPENTINE_VTU` | 0 | 1: write VTU snapshots every `SERPENTINE_SNAPSHOT_DT` (0.5) |
| `SERPENTINE_CHECKPOINT_DT` | 1 | interval between restart dumps |
| `SERPENTINE_WALL_LEVEL` | 10 | refinement level in the fluid |
| `SERPENTINE_PERTURB` | | amplitude of a random stress perturbation added after a restart |
| `SERPENTINE_SHIFT_X` | 0 | shift of the geometry along $x$, in level-10 cells |

The wall treatment can be switched back to the standard one for
comparison with `SERPENTINE_WALL_STRETCH=0`,
`SERPENTINE_EMBED_STRESS_GRADIENT=0`, `SERPENTINE_ELASTIC_CFL=0` and
`SERPENTINE_TOLERANCE=1e-6`.

## Code
*/

#include "grid/quadtree.h"
#include "embed.h"
#include "navier-stokes/centered.h"
#include "log-conform-wallgrad.h"
#include "wall_fix.h"

#include <errno.h>
#include <stdlib.h>
#include <string.h>

/** Geometry (the code length unit is 400 µm, so that $R_i$ = 50 µm). */

enum { BEND_COUNT = 10 };
static const double inner_radius = 0.125, outer_radius = 0.625;
static double centre_radius, length;
static double shift_x = 0.;

/** Fluid: the viscosities give $\beta = 0.768$; the Giesekus mobility is
negligible. */

static const double fitted_solvent = 0.162, fitted_polymer = 0.0488230942;
static double solvent = 0.5, polymer = 0.5;
static const double mobility = 2.55890317e-7;
static const double target_re = 0.1;
static double target_wi = 20.;

/** Flow-rate control (see below): the body force `drive` and its
integral part, with the value at rest as initial guess. */

static double drive_integral = 11.8, drive = 11.8;

/** Run control and output. */

static double end_time = 300.;
static const char * output_directory = ".";
static double checkpoint_dt = 1., snapshot_interval = 0.5;
static bool write_snapshots = false;
static int frame;

/** Mesh: a band of `wall_band_cells` cells on each side of the walls is
kept at `wall_level`; with the default (100 cells, wider than the
channel) the whole fluid is at that level. */

enum { BASE_LEVEL = 6, INITIAL_LEVEL = 8 };
static int wall_level = 10;
#define WALL_LEVEL wall_level
static double wall_band_cells = 100.;
static const double minimum_cut_fraction = 0.01;
static scalar wall_marker[];
static int max_level = INITIAL_LEVEL + 1;
static face vector solvent_face_viscosity[], forcing[];

/** No-slip walls. */

u.n[embed] = dirichlet(0.);
u.t[embed] = dirichlet(0.);

static double parse_number (const char * input)
{
  char * end;
  errno = 0;
  double value = strtod (input, &end);
  if (errno || end == input || *end || !isfinite(value)) {
    fprintf (stderr, "Invalid number: %s\n", input);
    exit (EXIT_FAILURE);
  }
  return value;
}

static double env_number (const char * name, double value)
{
  const char * s = getenv (name);
  return s ? parse_number (s) : value;
}

/** ## Parameters

Usage: `serpentine [Wi] [END_TIME]`, or `serpentine --wi30 DIRECTORY
END_TIME` (Wi from `SERPENTINE_WI`, outputs in DIRECTORY), the form used by
our batch scripts. The wall treatment defaults to the corrected one. */

int main (int argc, char ** argv)
{
  target_wi = env_number ("SERPENTINE_WI", target_wi);
  if (argc > 1 && !strcmp (argv[1], "--wi30")) {
    if (argc != 4) {
      fprintf (stderr, "Usage: %s --wi30 DIRECTORY END_TIME\n", argv[0]);
      return EXIT_FAILURE;
    }
    output_directory = argv[2];
    end_time = parse_number (argv[3]);
  }
  else {
    if (argc > 1) target_wi = parse_number (argv[1]);
    if (argc > 2) end_time = parse_number (argv[2]);
  }
  if (target_wi <= 0. || end_time <= 0.) {
    fprintf (stderr, "Usage: %s [Wi > 0] [END_TIME > 0]\n", argv[0]);
    return EXIT_FAILURE;
  }
  setenv ("SERPENTINE_WALL_STRETCH", "1", 0);
  setenv ("SERPENTINE_EMBED_STRESS_GRADIENT", "1", 0);
  setenv ("SERPENTINE_TOLERANCE", "1e-9", 0);
  setenv ("SERPENTINE_ELASTIC_CFL", "0.5", 0);

  snapshot_interval = env_number ("SERPENTINE_SNAPSHOT_DT", snapshot_interval);
  write_snapshots = env_number ("SERPENTINE_VTU", 0) == 1;
  checkpoint_dt = env_number ("SERPENTINE_CHECKPOINT_DT", checkpoint_dt);
  wall_band_cells = env_number ("SERPENTINE_WALL_BAND", wall_band_cells);
  wall_level = env_number ("SERPENTINE_WALL_LEVEL", wall_level);
  if (wall_level < INITIAL_LEVEL + 1 || wall_level > 13) {
    fputs ("SERPENTINE_WALL_LEVEL must be in 9..13.\n", stderr);
    return EXIT_FAILURE;
  }

  /** The relaxation time follows from Wi = $\lambda Q/w^2$ with $Q = Re$
  (unit density and viscosity). */

  const double width = outer_radius - inner_radius;
  solvent = fitted_solvent/(fitted_solvent + fitted_polymer);
  polymer = 1. - solvent;
  const double relaxation = target_wi*sq(width)/target_re;
  fprintf (stderr, "# target Wi = %g, Re = %g\n", target_wi, target_re);

  giesekus_mobility = mobility;
  const char * wall_stress = getenv ("SERPENTINE_EMBED_STRESS_GRADIENT");
  giesekus_embed_stress_gradient = wall_stress && !strcmp (wall_stress, "1");
  const scalar liquid_relaxation[] = relaxation;
  const scalar liquid_polymer_viscosity[] = polymer;
  lambda = liquid_relaxation;
  mup = liquid_polymer_viscosity;

  centre_radius = (inner_radius + outer_radius)/2.;
  length = 2.*BEND_COUNT*centre_radius;
  size (length);
  origin (0., -length/2.);
  periodic (right);
  init_grid (1 << INITIAL_LEVEL);

  mu = solvent_face_viscosity;
  a = forcing;
  DT = 0.025;
  TOLERANCE = 1e-6;
  wall_fix_settings ();
  fprintf (stderr, "# wall band half-width: %g cells at level %d\n",
	   wall_band_cells, WALL_LEVEL);
  if (getenv ("SERPENTINE_SHIFT_X")) {
    shift_x = parse_number (getenv ("SERPENTINE_SHIFT_X"))*length/(1 << WALL_LEVEL);
    fprintf (stderr, "# geometry shifted by %g along x (%s cells at level %d)\n",
	     shift_x, getenv ("SERPENTINE_SHIFT_X"), WALL_LEVEL);
  }
  run();
}

/** ## Geometry

Lower and upper half-rings alternate along $y = 0$; neighbouring
half-rings share a tangent where they meet, including across the periodic
boundary. The level set is positive in the fluid. */

static double channel_level_set (double x, double y)
{
  const double centre_offset = y > 0. ? 3.*centre_radius : centre_radius;
  const double dx = remainder (x - shift_x - centre_offset, 4.*centre_radius);
  const double r = hypot (dx, y);
  return min (r - inner_radius, outer_radius - r);
}

/** The cells within `wall_band_cells` level-10 cells of a wall are
marked; the zero prolongation of the marker makes every marked child
require refinement down to `WALL_LEVEL` in
[adapt_wavelet_wall()](adapt_wavelet_wall.h). */

static bool wall_band (double x, double y)
{
  return fabs (channel_level_set (x, y)) < wall_band_cells*length/(1 << WALL_LEVEL);
}

#include "adapt_wavelet_wall.h"

static void refine_wall_marker (Point point, scalar s)
{
  foreach_child()
    s[] = wall_band (x, y);
}

static void predict_wall_marker (Point point, scalar s)
{
  foreach_child()
    s[] = 0.;
}

/** ## Optional perturbation

`SERPENTINE_PERTURB=eps` (with `SERPENTINE_PERTURB_SEED=n`) adds, after a
restart, a smooth random field of amplitude $\epsilon G$ to each polymer
stress component: 12 Fourier modes per component, periodic in $x$, with
random wavenumbers and phases. It breaks the symmetry between half-rings
and is used to measure the stability of a developed flow. */

static void apply_perturbation (void)
{
  const char * e = getenv ("SERPENTINE_PERTURB");
  if (!e) return;
  double eps = atof (e);
  long seed = getenv ("SERPENTINE_PERTURB_SEED") ?
    atol (getenv ("SERPENTINE_PERTURB_SEED")) : 1;
  srand48 (seed);
  enum { M = 12 };
  double kx[3][M], ky[3][M], ph[3][M];
  for (int c = 0; c < 3; c++)
    for (int m = 0; m < M; m++) {
      int n = 2 + (int)(drand48()*39.);                 // wavelength L/2 .. L/40
      kx[c][m] = (drand48() < 0.5 ? -1. : 1.)*2.*pi*n/length;
      ky[c][m] = 2.*pi/(0.2 + 1.3*drand48());            // 0.2 .. 1.5
      ph[c][m] = 2.*pi*drand48();
    }
  double modulus = 0.;
  foreach (reduction(max:modulus))
    modulus = max (modulus, mup[]/lambda[]);
  double amp = eps*modulus*sqrt(2./M);
  foreach()
    if (cs[] > 0.) {
      double r[3] = {0., 0., 0.};
      for (int c = 0; c < 3; c++)
	for (int m = 0; m < M; m++)
	  r[c] += cos (kx[c][m]*x + ky[c][m]*y + ph[c][m]);
      tau_p.x.x[] += amp*r[0];
      tau_p.x.y[] += amp*r[1];
      tau_p.y.y[] += amp*r[2];
    }
  fprintf (stderr, "# perturbation: eps=%g (x G=%g) seed=%ld, %d modes/component\n",
	   eps, modulus, seed, M);
}

/** ## Initial conditions and restarts

From rest, the mesh is refined down to `WALL_LEVEL` in the wall band and
the embedded boundary is built from the level set. Cut cells with a fluid
fraction below 1 % are removed.

### Restarts

`dump()` does not save face fields, so after `restore()` the fractions
`cs` and `fs` are rebuilt from the exact level set. The `.state` file
holds the flow-rate controller state. A restart at a different Wi changes
$\lambda$ and keeps the polymer stress $\tau_p$, i.e. the conformation
$\mathbf{A} = \mathbf{I} + (\lambda/\eta_p)\tau_p$ is multiplied by
$\lambda_{new}/\lambda_{old}$ about the identity. For a step up in Wi this
can make $\mathbf{A}$ lose positive definiteness (the logarithm then
fails); `SERPENTINE_STRESS_SCALE` $=\lambda_{old}/\lambda_{new}$ keeps
$\mathbf{A}$ instead. */

static bool restarted = false;

event init (i = 0)
{
  const char * restart = getenv ("SERPENTINE_RESTART");
  if (restart) {
    wall_marker.refine = refine_wall_marker;
    wall_marker.prolongation = predict_wall_marker;
    if (!restore (file = restart)) {
      fprintf (stderr, "cannot restore %s\n", restart);
      exit (EXIT_FAILURE);
    }
    char path[4096];
    snprintf (path, sizeof path, "%s.state", restart);
    FILE * fp = fopen (path, "r");
    if (!fp || fscanf (fp, "%lf %lf %d", &drive_integral, &drive, &frame) != 3) {
      fprintf (stderr, "cannot read %s\n", path);
      exit (EXIT_FAILURE);
    }
    fclose (fp);
    solid (cs, fs, channel_level_set (x, y));
    foreach()
      if (cs[] < minimum_cut_fraction)
	cs[] = 0.;
    fractions_cleanup (cs, fs);
    CFL = 0.5;
    if (getenv ("SERPENTINE_STRESS_SCALE")) {
      double s = atof (getenv ("SERPENTINE_STRESS_SCALE"));
      foreach() {
	tau_p.x.x[] *= s; tau_p.x.y[] *= s; tau_p.y.y[] *= s;
      }
      fprintf (stderr, "# restored polymer stress scaled by %g\n", s);
    }
    apply_perturbation ();
    restarted = true;
    fprintf (stderr, "# restarted from %s at t=%g (drive_integral=%g frame=%d)\n",
	     restart, t, drive_integral, frame);
  }
  else {
    CFL = 0.5;
    refine (level < WALL_LEVEL &&
	    (wall_band (x, y) || fabs (channel_level_set (x, y)) < Delta));
    wall_marker.refine = refine_wall_marker;
    wall_marker.prolongation = predict_wall_marker;
    foreach()
      wall_marker[] = wall_band (x, y);
    solid (cs, fs, channel_level_set (x, y));
    foreach()
      if (cs[] < minimum_cut_fraction)
	cs[] = 0.;
    fractions_cleanup (cs, fs);
  }
  fprintf (stderr, "t,area,mean_ux,max_speed,max_stress,min_eigenvalue,"
	   "fluid_cells,Re,Wi,drive,dt,elastic_dt,lsq_failures\n");
}

/** The solvent viscosity is weighted by the face fractions. */

event properties (i++)
{
  foreach_face()
    solvent_face_viscosity.x[] = solvent*fs.x[];
}

/** ## Flow-rate control

After each time step, a proportional-integral controller adjusts the
uniform body force so that the flow rate $Q = \int u_x\,dV/L$ stays at
$Re = 0.1$. The body force is the pressure drop per unit length needed to
push the fluid at constant flow rate: it measures the flow resistance.
The run stops if the time step collapses. */

event end_timestep (i++)
{
  static int collapsed_steps;
  collapsed_steps = dt < 1e-6 ? collapsed_steps + 1 : 0;
  if (!isfinite(dt) || collapsed_steps >= 20) {
    fprintf (stderr, "Invalid flow state at t=%.10g: timestep collapsed (dt=%.10g)\n",
	     t, dt);
    exit (EXIT_FAILURE);
  }
  double integral_ux = 0.;
  foreach (reduction(+:integral_ux))
    integral_ux += dv()*u.x[];
  const double error = target_re - integral_ux/length;
  drive_integral = clamp (drive_integral + 400.*dt*error, 0., 40.);
  drive = clamp (drive_integral + 30.*error, 0., 40.);
}

event acceleration (i++)
{
  foreach_face(x)
    forcing.x[] += drive;
}

/** ## Mesh adaptation

Every four steps, the mesh follows the wall band (which keeps the fluid
at `WALL_LEVEL` with the default band) and the wavelet error of the
velocity and stress fields. */

event adapt (i++)
{
  if (i % 4 == 0)
    adapt_wavelet_wall ({wall_marker,cs,u.x,u.y,tau_p.x.x,tau_p.x.y,tau_p.y.y},
			(double[]){0.5,0.01,0.0008,0.0008,0.0015,0.0015,0.0015},
			max_level, BASE_LEVEL);
}

/** ## Diagnostics

The run stops if the stress or velocity is not finite or if the
conformation tensor loses positive definiteness. */

event diagnostics (t += 0.1; t <= end_time)
{
  double area = 0., flow = 0., speed = 0., stress = 0., eigenmin = HUGE;
  int bad = 0, cells = 0;
  foreach (reduction(+:area) reduction(+:flow) reduction(max:speed)
	   reduction(max:stress) reduction(min:eigenmin) reduction(+:bad)
	   reduction(+:cells))
    if (cs[] > 0.) {
      cells++;
      area += dv();
      flow += dv()*u.x[];
      const double norm_u = hypot (u.x[], u.y[]);
      const double txx = tau_p.x.x[], tyy = tau_p.y.y[], txy = tau_p.x.y[];
      const double norm_stress = hypot (hypot (txx, tyy), sqrt(2.)*txy);
      const double smallest =
	1. + lambda[]/mup[]*(0.5*(txx + tyy) - hypot (0.5*(txx - tyy), txy));
      bad += !isfinite(norm_u) || !isfinite(norm_stress) ||
	!isfinite(smallest) || smallest <= 0.;
      speed = max (speed, norm_u);
      stress = max (stress, norm_stress);
      eigenmin = min (eigenmin, smallest);
    }
  if (bad || !(area > 0.)) {
    fprintf (stderr, "Invalid flow state at t=%g (%d cells)\n", t, bad);
    exit (EXIT_FAILURE);
  }
  const double reynolds = flow/(length*(solvent + polymer));
  const double width = outer_radius - inner_radius;
  double wi = HUGE;
  foreach (reduction(min:wi))
    if (cs[] > 0.)
      wi = min (wi, lambda[]*reynolds*(solvent + polymer)/sq(width));
  fprintf (stderr, "%.8g,%.10g,%.8g,%.8g,%.8g,%.8g,%d,%.8g,%.8g,%.8g,%.6g,%.6g,%d\n",
	   t, area, flow/area, speed, stress, eigenmin, cells, reynolds, wi, drive,
	   dt, elastic_dt, lsq_failures);
}

/** ## Snapshots and restart files */

#include "write_vtu.h"

event snapshot (t += snapshot_interval; t < end_time)
{
  if (write_snapshots)
    write_vtu (output_directory, frame++, t);
}

/** Probes: velocity and stress at the middle of each half-ring, on the
centreline ($r = R_c$) and near the inner wall ($r = R_i + 0.05$), every
time step. In a flow with identical half-rings these values are the same
in all half-rings (up to the mirror symmetry); their discrete Fourier
transform over the ten half-rings measures how the flow breaks this
symmetry. `interpolate()` is collective with MPI: it is called on every
process and process 0 writes. */

static FILE * probe_fp;

event probes (i++)
{
  const double radii[2] = {centre_radius, inner_radius + 0.05};
  if (!probe_fp) {
    char path[4096];
    snprintf (path, sizeof path, "%s/probes.csv", output_directory);
    probe_fp = pid() == 0 ? fopen (path, restarted ? "a" : "w") :
      fopen ("/dev/null", "w");
    if (!probe_fp) { perror (path); exit (EXIT_FAILURE); }
    fseek (probe_fp, 0, SEEK_END);
    if (ftell (probe_fp) == 0) {
      fputs ("t", probe_fp);
      for (int k = 0; k < BEND_COUNT; k++)
	for (int j = 0; j < 2; j++) {
	  const char * w = j ? "in" : "c";
	  fprintf (probe_fp, ",ux_b%d_%s,uy_b%d_%s,txx_b%d_%s,txy_b%d_%s,tyy_b%d_%s",
		   k, w, k, w, k, w, k, w, k, w);
	}
      fputc ('\n', probe_fp);
    }
  }
  fprintf (probe_fp, "%.10g", t);
  for (int k = 0; k < BEND_COUNT; k++)
    for (int j = 0; j < 2; j++) {
      /* even k: lower half-ring, probe below its centre; odd k: upper */
      const double cx = (k % 2 ? 3.*centre_radius : centre_radius) +
	4.*centre_radius*(k/2);
      const double px = cx + shift_x, py = k % 2 ? radii[j] : -radii[j];
      fprintf (probe_fp, ",%.8g,%.8g,%.8g,%.8g,%.8g",
	       interpolate (u.x, px, py), interpolate (u.y, px, py),
	       interpolate (tau_p.x.x, px, py), interpolate (tau_p.x.y, px, py),
	       interpolate (tau_p.y.y, px, py));
    }
  fputc ('\n', probe_fp);
  if (i % 100 == 0)
    fflush (probe_fp);
}

event checkpoint (t = checkpoint_dt; t += checkpoint_dt; t < end_time)
{
  char path[4096];
  snprintf (path, sizeof path, "%s/restart_t%08.3f.dump", output_directory, t);
  dump (file = path);
  char spath[4200];
  snprintf (spath, sizeof spath, "%s.state", path);
  FILE * fp = pid() == 0 ? fopen (spath, "w") : NULL;
  if (fp) {
    fprintf (fp, "%.17g %.17g %d\n", drive_integral, drive, frame);
    fclose (fp);
  }
}

/** ## Movies

Both movies show the whole spatial period (ten half-rings). The stress
movie shows $\log_{10}[(\sigma_1 - \sigma_2)/G]$, with $\sigma_1 -
\sigma_2 = \sqrt{(\tau_{xx}-\tau_{yy})^2 + 4\tau_{xy}^2}$ the principal
stress difference, which is proportional to the birefringence seen in
experiments. The default colour range spans three decades around
$Wi^2$. Frames are triggered by the iteration count, so they do not
change the solver time step. */

#include "tracers.h"

void inferno (double cmap[NCMAP][3])
{
  static double c[9][3] = {
    {0.0015, 0.0005, 0.0139}, {0.1293, 0.0473, 0.2908}, {0.3415, 0.0623, 0.4294},
    {0.5409, 0.1347, 0.4151}, {0.7357, 0.2159, 0.3302}, {0.8943, 0.3534, 0.1936},
    {0.9784, 0.5579, 0.0349}, {0.9746, 0.7977, 0.2063}, {0.9884, 0.9984, 0.6449}
  };
  for (int i = 0; i < NCMAP; i++) {
    double v = 8.*i/(NCMAP - 1.);
    int k = min (7, (int) v);
    double f = v - k;
    for (int j = 0; j < 3; j++)
      cmap[i][j] = (1. - f)*c[k][j] + f*c[k + 1][j];
  }
}

static double movie_dt = 0.25, movie_next = -1.;
static double stress_min = 0., stress_max = 0.;

static void frame_view (float bg[3])
{
  view (fov = 5.3, tx = -0.5, ty = 0., width = 2000, height = 500,
	samples = 2, bg = bg);
}

event movies (i++)
{
  if (movie_next < 0.) {
    movie_dt = env_number ("SERPENTINE_MOVIE_DT", movie_dt);
    stress_min = 2.*log10 (target_wi) - 1.3;
    stress_max = stress_min + 3.;
    const char * s = getenv ("SERPENTINE_STRESS_RANGE");
    if (s && sscanf (s, "%lf,%lf", &stress_min, &stress_max) != 2) {
      fputs ("SERPENTINE_STRESS_RANGE must be min,max\n", stderr);
      exit (EXIT_FAILURE);
    }
    movie_next = t;
  }
  if (movie_dt <= 0. || t < movie_next - 1e-9)
    return 0;
  while (movie_next <= t + 1e-9)
    movie_next += movie_dt;

  char label[80];
  double lam = target_wi*sq(outer_radius - inner_radius)/target_re;
  snprintf (label, sizeof label, "Wi = %g   t/lambda = %.2f", target_wi, t/lam);

  scalar stress[];
  foreach() {
    double d = hypot (tau_p.x.x[] - tau_p.y.y[], 2.*tau_p.x.y[])*lambda[]/mup[];
    stress[] = cs[] > 0. ? log10 (max (d, 1e-30)) : nodata;
  }

  float dark[3] = {0.04, 0.04, 0.06};
  frame_view (dark);
  clear();
  squares ("stress", min = stress_min, max = stress_max, map = inferno);
  draw_vof ("cs", "fs", filled = -1, fc = {0.04, 0.04, 0.06});
  draw_vof ("cs", "fs", lw = 1.5, lc = {0.6, 0.6, 0.65});
  draw_string (label, pos = 1, size = 60, lc = {0.9, 0.9, 0.9});
  colorbar (map = inferno, size = 40, pos = {0.3, -0.8}, horizontal = true,
	    label = "log10[(s1 - s2)/G]", min = stress_min, max = stress_max,
	    lc = {0.9, 0.9, 0.9}, lw = 1.5, fsize = 60, format = "%.1f");
  char name[4096];
  snprintf (name, sizeof name, "%s/stress.mp4", output_directory);
  save (name);

  float white[3] = {1., 1., 1.};
  frame_view (white);
  clear();
  draw_vof ("cs", "fs", filled = -1, fc = {0.82, 0.82, 0.84});
  draw_vof ("cs", "fs", lw = 1.5, lc = {0.3, 0.3, 0.3});
  draw_tracers (size = 2.5);
  draw_string (label, pos = 1, size = 60, lc = {0.1, 0.1, 0.1});
  snprintf (name, sizeof name, "%s/particles.mp4", output_directory);
  save (name);
}

event stop (t = end_time)
{
  if (write_snapshots)
    write_vtu (output_directory, frame++, t);
  return 1;
}

/**
## See also

* [log-conform-wallgrad.h](log-conform-wallgrad.h): the log-conformation
  solver with the wall corrections and the Giesekus relaxation.
* [wall_fix.h](wall_fix.h): least-squares wall velocity gradient and
  elastic CFL condition.
* [tracers.h](tracers.h): passive tracers and their drawing.
* [Viscoelastic Kolmogorov flow](../README): the same constitutive solver
  in a periodic box without walls.
*/
