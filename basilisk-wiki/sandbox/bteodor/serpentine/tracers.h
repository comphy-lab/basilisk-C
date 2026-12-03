/**
# Passive tracers for the serpentine channel

Massless particles are released continuously across one channel
cross-section and advected with the instantaneous velocity field. They
show how fluid from different parts of the cross-section is stretched,
folded and mixed by the elastic instability.

* Release line: the cross-section $y = 0$, $x_s - w/2 < x < x_s + w/2$,
  where the first (lower) bend joins the second (upper) one.
  `tracer_count` particles, evenly spaced across the channel width, are
  released every `tracer_release_dt`.
* Each particle keeps its release position $s \in [0,1]$ (0 at the inner
  wall of the first bend, 1 at its outer wall), used as its colour.
* A particle is removed once it has travelled one spatial period (ten
  half-bends) or after `tracer_lifetime`, whichever comes first.

## Time integration

The particles do not follow the solver time step, which is limited by the
elastic CFL condition and is far smaller than needed for tracer advection.
They are advanced, with a second-order (midpoint) Runge--Kutta step in the
current velocity field, each time the solver time passes a multiple of
`tracer_dt`. The event is triggered by the iteration count, so it never
changes the solver time step (time-based events would force the solver to
land on them).

## Interpolation and MPI

Velocities are bilinearly interpolated at the particle positions.
All particle positions are known on every process. Each process
interpolates the points that lie in its own subdomain, the others are set
to `nodata`, and a single `MPI_Allreduce(MIN)` per Runge--Kutta stage
gathers all values (Basilisk's `interpolate_array()` would do one
reduction per particle). */

typedef struct {
  double x, y;      // position
  double s;         // release position across the channel, in [0,1]
  double dist;      // distance travelled along x
  double age;       // time since release
} Tracer;

static Tracer * tracer = NULL;
static int tracer_n = 0, tracer_max = 0;

int tracer_count = 60;               // particles per release
double tracer_release_dt = 0.2;      // release interval
double tracer_dt = 0.01;             // tracer time step
double tracer_lifetime = 200.;       // maximum age
double tracer_release_x = 0.75, tracer_half_width = 0.25;  // release line

/** The channel level set (positive in the fluid) is defined in the main
file. A particle step which would cross a wall is rejected: the particle
stays where it is (the velocity vanishes at the wall anyway). */

static double channel_level_set (double x, double y);

static void tracers_add (double t0)
{
  if (tracer_n + tracer_count > tracer_max) {
    tracer_max = 2*(tracer_n + tracer_count);
    tracer = realloc (tracer, tracer_max*sizeof (Tracer));
  }
  for (int k = 0; k < tracer_count; k++) {
    double s = (k + 0.5)/tracer_count;
    tracer[tracer_n++] = (Tracer){
      tracer_release_x - tracer_half_width + 2.*tracer_half_width*s, 0.,
      s, 0., 0.};
  }
}

/** Bilinear interpolation of both velocity components at *n* points. */

static void tracers_velocity (const double * px, const double * py, int n,
			      double * vx, double * vy)
{
  for (int k = 0; k < n; k++) {
    vx[k] = vy[k] = nodata;
    Point point = locate (px[k], py[k]);
    if (point.level >= 0) {
      vx[k] = interpolate_linear (point, u.x, px[k], py[k], 0.);
      vy[k] = interpolate_linear (point, u.y, px[k], py[k], 0.);
    }
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, vx, n, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
  MPI_Allreduce (MPI_IN_PLACE, vy, n, MPI_DOUBLE, MPI_MIN, MPI_COMM_WORLD);
#endif
  for (int k = 0; k < n; k++)
    if (vx[k] == nodata)
      vx[k] = vy[k] = 0.;
}

static double wrap_x (double x)
{
  return X0 + x - L0*floor ((x - X0)/L0);
}

/** One midpoint step of length *h* for all particles. */

static void tracers_step (double h)
{
  int n = tracer_n;
  if (!n) return;
  double * px = malloc (6*n*sizeof (double)), * py = px + n,
    * vx = py + n, * vy = vx + n, * mx = vy + n, * my = mx + n;
  for (int k = 0; k < n; k++)
    px[k] = tracer[k].x, py[k] = tracer[k].y;
  tracers_velocity (px, py, n, vx, vy);
  for (int k = 0; k < n; k++) {
    mx[k] = wrap_x (px[k] + 0.5*h*vx[k]);
    my[k] = py[k] + 0.5*h*vy[k];
  }
  tracers_velocity (mx, my, n, vx, vy);
  for (int k = 0; k < n; k++) {
    double dx = h*vx[k], x = tracer[k].x + dx, y = tracer[k].y + h*vy[k];
    if (channel_level_set (x, y) > 0.) {
      tracer[k].x = wrap_x (x), tracer[k].y = y;
      tracer[k].dist += dx;
    }
    tracer[k].age += h;
  }
  free (px);

  /* remove the particles which completed one period or are too old */
  int m = 0;
  for (int k = 0; k < tracer_n; k++)
    if (tracer[k].dist < L0 && tracer[k].age < tracer_lifetime)
      tracer[m++] = tracer[k];
  tracer_n = m;
}

/** The tracer event: releases and advances the particles, without
touching the solver time step. */

static double tracer_t = -1., tracer_next_release = 0.;

event tracers (i++)
{
  if (tracer_t < 0.)               // first call (also after a restart)
    tracer_t = t, tracer_next_release = t;
  while (t - tracer_t >= tracer_dt - 1e-12) {
    if (tracer_t >= tracer_next_release - 1e-12) {
      tracers_add (tracer_t);
      tracer_next_release += tracer_release_dt;
    }
    tracers_step (tracer_dt);
    tracer_t += tracer_dt;
  }
}

/** ## Drawing

`draw_tracers()` draws the particles as points coloured by their release
position, for use with [view.h](/src/view.h). */

#include "view.h"

void draw_tracers (float size = 3., Colormap colors = cool_warm)
{
  bview * view = draw();
  glTranslatef (0., 0., view->lc*view->fov/24.);  // above the fields
  double cmap[NCMAP][3];
  (* colors) (cmap);
  glPointSize (size*view->samples);
  glBegin (GL_POINTS);
  for (int k = 0; k < tracer_n; k++) {
    Color c = colormap_color (cmap, tracer[k].s, 0., 1.);
    glColor3f (c.r/255., c.g/255., c.b/255.);
    glvertex2d (view, tracer[k].x, tracer[k].y);
  }
  glEnd();
  view->ni++;
}
