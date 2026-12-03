/* Wall fixes verified in serpentine/couette_check (all off by default):
   SERPENTINE_WALL_STRETCH=1   velocity gradient for polymer stretching in
                               cells at the wall: quadratic least squares from
                               fluid cell-centre velocities and the (no-slip)
                               wall, evaluated at the fluid centroid of cut cells
   SERPENTINE_EMBED_STRESS_GRADIENT=1  alternative stress force (existing switch)
   SERPENTINE_TOLERANCE=1e-9   Poisson tolerance (default 1e-6)
   SERPENTINE_ELASTIC_CFL=0.5  dt <= C*Delta/sqrt(max principal stress + mup/lambda)
   Include after log-conform-wallgrad.h. */
static int wall_stretch = 0;
static double elastic_cfl = 0., elastic_dt = HUGE;
static int lsq_failures = 0;
vector wall_centroid[], wall_point[];
scalar wall_cut[];

static void wall_fix_settings (void)
{
  const char *s;
  wall_stretch = (s = getenv("SERPENTINE_WALL_STRETCH")) && atoi(s) == 1;
  elastic_cfl = (s = getenv("SERPENTINE_ELASTIC_CFL")) ? atof(s) : 0.;
  if ((s = getenv("SERPENTINE_TOLERANCE")))
    TOLERANCE = atof(s);
  fprintf (stderr, "# wall fixes: stretch=%d embed_stress_gradient=%d tolerance=%g elastic_cfl=%g\n",
           wall_stretch, giesekus_embed_stress_gradient, TOLERANCE, elastic_cfl);
}

#define NB 6
static bool solve_ls (int n, double M[NB][NB], double b[NB][2])
{
  for (int k = 0; k < n; k++) {
    int p = k;
    for (int i = k + 1; i < n; i++) if (fabs(M[i][k]) > fabs(M[p][k])) p = i;
    if (fabs(M[p][k]) < 1e-9) return false;
    if (p != k) {
      for (int j = 0; j < n; j++) { double q = M[k][j]; M[k][j] = M[p][j]; M[p][j] = q; }
      for (int j = 0; j < 2; j++) { double q = b[k][j]; b[k][j] = b[p][j]; b[p][j] = q; }
    }
    for (int i = 0; i < n; i++) if (i != k) {
      const double f = M[i][k]/M[k][k];
      for (int j = k; j < n; j++) M[i][j] -= f*M[k][j];
      for (int j = 0; j < 2; j++) b[i][j] -= f*b[k][j];
    }
  }
  for (int i = 0; i < n; i++) for (int j = 0; j < 2; j++) b[i][j] /= M[i][i];
  return true;
}

static inline void add_sample (double X, double Y, double w, double vx, double vy,
                               double M[NB][NB], double b[NB][2])
{
  const double p[NB] = {1., X, Y, X*X, X*Y, Y*Y};
  for (int i = 0; i < NB; i++) {
    for (int j = 0; j < NB; j++) M[i][j] += w*p[i]*p[j];
    b[i][0] += w*p[i]*vx; b[i][1] += w*p[i]*vy;
  }
}

/* gradient (in units of 1/Delta) at the point (x + ox, y + oy) */
static bool wall_gradient (Point point, double ox, double oy, double g[2][2])
{
  const double x0 = x + ox, y0 = y + oy, h = Delta;
  double M[NB][NB] = {{0.}}, b[NB][2] = {{0.}};
  foreach_neighbor(2) {
    if (cs[] > 0.) {
      const double X = (x - x0)/h, Y = (y - y0)/h;
      add_sample (X, Y, cs[]/(1. + sq(X) + sq(Y)), u.x[], u.y[], M, b);
    }
    if (wall_cut[] > 0.) {
      const double X = (wall_point.x[] - x0)/h, Y = (wall_point.y[] - y0)/h;
      add_sample (X, Y, 2./(1. + sq(X) + sq(Y)), 0., 0., M, b);
    }
  }
  if (!solve_ls (NB, M, b)) return false;
  const double tr = 0.5*(b[1][0] + b[2][1]);
  g[0][0] = b[1][0] - tr; g[0][1] = b[2][0]; g[1][0] = b[1][1]; g[1][1] = b[2][1] - tr;
  return true;
}

/* called by log-conform-wallgrad.h: G = 2*Delta*grad(u) */
void velocity_gradient (tensor G)
{
  if (wall_stretch)
    foreach() {
      wall_cut[] = 0.;
      wall_centroid.x[] = wall_centroid.y[] = wall_point.x[] = wall_point.y[] = 0.;
      if (cs[] > 0. && cs[] < 1.) {
        coord b, n;
        if (embed_geometry (point, &b, &n) > 0.) {
          wall_cut[] = 1.; wall_point.x[] = x + b.x*Delta; wall_point.y[] = y + b.y*Delta;
          coord m = facet_normal (point, cs, fs), c;
          plane_center (m, plane_alpha (cs[], m), cs[], &c);
          wall_centroid.x[] = c.x*Delta; wall_centroid.y[] = c.y*Delta;
        }
      }
    }
  int nf = 0;
  foreach (reduction(+:nf)) {
    const bool near = wall_stretch && cs[] > 0. &&
      (cs[] < 1. || cs[1] <= 0. || cs[-1] <= 0. || cs[0,1] <= 0. || cs[0,-1] <= 0.);
    double g[2][2];
    if (near && wall_gradient (point, wall_centroid.x[], wall_centroid.y[], g)) {
      G.x.x[] = 2.*g[0][0]; G.x.y[] = 2.*g[0][1];
      G.y.x[] = 2.*g[1][0]; G.y.y[] = 2.*g[1][1];
    }
    else {
      nf += near;
      G.x.x[] = u.x[1] - u.x[-1];     G.x.y[] = u.x[0,1] - u.x[0,-1];
      G.y.x[] = u.y[1] - u.y[-1];     G.y.y[] = u.y[0,1] - u.y[0,-1];
    }
  }
  lsq_failures += nf;
}

/* runs before centered.h's stability event and lowers dtmax */
event stability (i++)
{
  elastic_dt = HUGE;
  if (elastic_cfl <= 0.) return 0;
  double dmin = HUGE;
  foreach (reduction(min:dmin))
    if (cs[] > 0.) {
      const double e = 0.5*(tau_p.x.x[] + tau_p.y.y[]) +
        hypot (0.5*(tau_p.x.x[] - tau_p.y.y[]), tau_p.x.y[]);
      dmin = min(dmin, elastic_cfl*Delta/sqrt(max(e, 0.) + mup[]/lambda[]));
    }
  elastic_dt = dmin;
  if (dmin < dtmax) dtmax = dmin;
}
