/**
# Region Sampling and Reflection

Shared helpers for `pod.h`, `dmd.h`, and `modal_pipe.h` to sample Basilisk
scalar fields onto a regular Cartesian box or slice `(nx x ny x nz)` (across
AMR and MPI) and apply discrete reflection symmetries:

- `region_resolve_box()`: defaults to the full domain and clamps degenerate
  slice axes slightly inside domain walls so `locate()` always succeeds.
- `region_resolve_dims()`: resolves per-axis sample counts `(nx, ny, nz)`.
- `sample_region_scalars()`: samples fields via `foreach_region()` and gathers
  them onto rank 0 (`MPI_Reduce` with a `-HUGE [*]` sentinel).
- `attribute { ivec parity; }` & `modal_field_parity()`: reflection sign
  (`+1` even, `-1` odd) inferred from vector components `s.v` or user override.
- `modal_reflect_frame()`: reflects a sampled `(nfields, nx, ny, nz)` frame
  along axis `0/1/2` (`x`/`y`/`z`) with per-field parity signs.
*/

#ifndef MODAL_SAMPLE_H
#define MODAL_SAMPLE_H

attribute {
  ivec parity; // Reflection sign under (R_x, R_y[, R_z]): +1 even, -1 odd, 0 = auto from s.v
}

static double modal_field_parity (scalar s, int axis)
{
  int p = 0, d = 0;
  bool is_comp = false;
  foreach_dimension() {
    if (d == axis) {
      p = s.parity.x;
      is_comp = (s.v.x.i == s.i);
    }
    d++;
  }
  if (p != 0)
    return p < 0 ? -1. : 1.;
  return is_comp ? -1. : 1.;
}

static inline void modal_reflect_frame (const double * src, double * dst,
                                 int nfields, int nx, int ny, int nz,
                                 int axis, const double * signs)
{
  size_t npts = (size_t)nx*(size_t)ny*(size_t)nz;
  for (int fi = 0; fi < nfields; fi++) {
    double sgn = signs[fi];
    const double * src_f = src + (size_t)fi*npts;
    double * dst_f = dst + (size_t)fi*npts;
    for (int ix = 0; ix < nx; ix++) {
      int jx = (axis == 0) ? (nx - 1 - ix) : ix;
      for (int iy = 0; iy < ny; iy++) {
        int jy = (axis == 1) ? (ny - 1 - iy) : iy;
        for (int iz = 0; iz < nz; iz++) {
          int jz = (axis == 2) ? (nz - 1 - iz) : iz;
          dst_f[((size_t)jx*(size_t)ny + (size_t)jy)*(size_t)nz + (size_t)jz] =
            sgn*src_f[((size_t)ix*(size_t)ny + (size_t)iy)*(size_t)nz + (size_t)iz];
        }
      }
    }
  }
}

static void region_resolve_box (coord box[2], coord b[2])
{
  coord dom[2] = {{X0, Y0, Z0}, {X0, Y0, Z0}};
  double Lbase = L0/Dimensions.x;
  bool has_box = false;
  foreach_dimension() {
    dom[1].x = dom[0].x + Lbase*Dimensions.x;
    if (box[1].x > box[0].x)
      has_box = true;
  }

  b[0] = has_box ? box[0] : dom[0];
  b[1] = has_box ? box[1] : dom[1];

  double eps = 1e-9*L0;
  foreach_dimension()
    if (b[0].x == b[1].x)
      b[0].x = b[1].x = clamp (b[0].x, dom[0].x + eps, dom[1].x - eps);
}

static void region_resolve_dims (coord b[2], coord n, int * nx, int * ny, int * nz)
{
  int base = N/Dimensions.x;
  coord res = {1, 1, 1};
  foreach_dimension()
    res.x = (b[0].x == b[1].x) ? 1 : ((int)n.x > 0 ? (int)n.x : base*Dimensions.x);
  *nx = (int)res.x;
  *ny = (int)res.y;
  *nz = (int)res.z;
}

static void sample_region_scalars (scalar * list,
                                   coord b[2],
                                   int nx, int ny, int nz,
                                   double * buf,
                                   bool linear,
                                   scalar mask)
{
  int nfields = list_len (list);
  size_t npts = (size_t)nx*(size_t)ny*(size_t)nz;
  size_t total = (size_t)nfields*npts;

  if (linear) {
    boundary (list);
    if (mask.i >= 0)
      boundary ({mask});
  }

  double sentinel = -HUGE [*];
  for (size_t k = 0; k < total; k++)
    buf[k] = sentinel;

  coord cn = {nx, ny, nz}, p = {0};
  foreach_region (p, b, cn, cpu) {
    coord ip = {0, 0, 0};
    foreach_dimension()
      if (cn.x > 1)
        ip.x = clamp ((int)((p.x - b[0].x)/(b[1].x - b[0].x)*cn.x), 0, (int)cn.x - 1);

    size_t idx = ((size_t)ip.x*(size_t)ny + (size_t)ip.y)*(size_t)nz + (size_t)ip.z;
    bool masked = false;
    if (mask.i >= 0) {
      double mv = linear ? interpolate_linear (point, mask, p.x, p.y, p.z) : mask[];
      if (mv < 0.)
        masked = true;
    }

    double * alias = buf; // local alias for qcc stencil checker
    int fi = 0;
    for (scalar s in list) {
      double v = 0. [*];
      if (!masked) {
        v = linear ? interpolate_linear (point, s, p.x, p.y, p.z) : s[];
        if (v == nodata)
          v = 0. [*];
      }
      alias[(size_t)fi*npts + idx] = v;
      fi++;
    }
  }

#if _MPI
  if (pid() == 0)
    MPI_Reduce (MPI_IN_PLACE, buf, (int)total, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
  else
    MPI_Reduce (buf, NULL, (int)total, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
#endif

  if (pid() == 0)
    for (size_t k = 0; k < total; k++)
      if (buf[k] <= 0.5*sentinel)
        buf[k] = 0.;
}

#endif // MODAL_SAMPLE_H
