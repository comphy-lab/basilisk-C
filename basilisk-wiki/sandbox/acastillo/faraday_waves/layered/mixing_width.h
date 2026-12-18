/**
# Integral Mixing-Layer Width (`mixing_width.h`)

Computes the exact volume-averaged integral mixing-layer width for a sharp
immiscible interface $z_{\text{int}}(x)$:
$$
L = \int 6\,\bar{c}(1 - \bar{c})\,dz,
$$
where $\bar{c}(z)$ is the horizontally averaged volume fraction of the lower
fluid. Sorting the $N$ cell elevations $z_{(0)} \le \dots \le z_{(N-1)}$ gives
$\bar{c}$ as an exact piecewise-constant function between consecutive sorted
values, avoiding any vertical quadrature error.
*/

static int _mw_cmp_double (const void * a, const void * b)
{
  double da = *(const double *) a;
  double db = *(const double *) b;
  return (da > db) - (da < db);
}

double mixing_width (scalar zint)
{
  double L = 0.;
  double * zbuf = calloc (N, sizeof(double));
  foreach() {
    int idx = (int) floor ((x - X0)/L0*N);
    if (idx >= 0 && idx < N)
      zbuf[idx] = zint[];
  }
#if _MPI
  MPI_Allreduce (MPI_IN_PLACE, zbuf, N, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#endif
  if (pid() == 0) {
    qsort (zbuf, N, sizeof(double), _mw_cmp_double);
    for (int k = 0; k < N - 1; k++) {
      double dz = zbuf[k + 1] - zbuf[k];
      double cb = (double)(N - 1 - k)/N;
      L += 6.*cb*(1. - cb)*dz;
    }
  }
  free (zbuf);
  return L;
}
