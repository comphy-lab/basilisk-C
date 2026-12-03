/**
# Streaming Proper Orthogonal Decomposition

Proper Orthogonal Decomposition (POD) splits a time-varying flow field into a
time-averaged mean plus a small set of orthogonal spatial patterns (modes)
ranked by how much fluctuation energy they capture, together with their
time-varying amplitudes. Standard POD requires saving every snapshot to disk and
computing a large offline SVD afterwards. Instead, this module uses Streaming
POD (also known as Incremental PCA; [Ross et al. (2008)](#ross2008), [Brand
(2002)](#brand2002)).

As the simulation runs, it samples any list of Basilisk scalar fields onto a
uniform Cartesian box or slice and updates the leading modes in small batches
using fixed memory. Typical usage has two phases:

- Fit (`project = false`) to extract the mean and top $k$ POD modes.
- Project (`project = true`) to obtain the corresponding modal amplitudes.

The idea is to obtain converged modes and modal coefficients with a fine sampling 
frequency, without having to store anything in disk.
*/

#ifndef POD_H
#define POD_H

#include "modal_sample.h"
#include "pod_utils.h"

/**
### *output_pod()*: Stream a Snapshot to Fit or Project

* `list`: Basilisk `scalar *` fields forming the POD state vector (e.g. `{u.x, u.y}`).
* `file`: output stem (writes `<file>.pod`, `<file>.vti`, `<file>_spectrum.asc`, `<file>_coeffs.asc`).
* `box`, `n`: sampling region and Cartesian resolution (defaults to full domain).
* `n_components`, `batch_size`: target POD rank $k$ and mini-batch size $b$.
* `linear`, `mask`: bilinear/trilinear interpolation and optional `mask < 0` zeroing.
* `project`: `false` accumulates & fits; `true` freezes the basis and projects online.
* `reflect`: fit-only symmetry axes (e.g. `"y"`, `"xy"`, `"yz"`); uses `s.parity` or `s.v`.
* `load`: optional `.pod` checkpoint path to start directly in frozen projection mode.
* `vti`: write ParaView `<file>.vti` spatial modes on save (default `true`).
*/

trace
void output_pod (scalar * list,
                 const char * file,
                 coord box[2] = {{0, 0, 0}, {0, 0, 0}},
                 coord n = {0, 0, 0},
                 int n_components = 10,
                 int batch_size = 16,
                 bool linear = false,
                 bool project = false,
                 const char * reflect = NULL,
                 const char * load = NULL,
                 scalar mask = {-1},
                 bool vti = true)
{
  int nfields = list_len (list);
  if (nfields <= 0 || !file)
    return;

  // Resolve sampling box and uniform Cartesian grid dimensions
  coord b[2];
  int nx, ny, nz;
  region_resolve_box (box, b);
  region_resolve_dims (b, n, &nx, &ny, &nz);

  // Sample scalar fields across AMR/MPI ranks and gather onto rank 0
  size_t total = (size_t)nfields*(size_t)nx*(size_t)ny*(size_t)nz;
  double * buf = qmalloc (total, double);
  sample_region_scalars (list, b, nx, ny, nz, buf, linear, mask);

  if (pid() == 0) {
    // Look up or lazily initialize the POD state on first call
    PodState * st = _pod_find (file);
    if (!st) {
      const char ** names = qmalloc (nfields, const char *);
      int fi = 0;
      for (scalar s in list)
        names[fi++] = s.name ? s.name : "s";
      coord b_dimless[2] = {{0, 0, 0}, {0, 0, 0}};
      memcpy (b_dimless, b, sizeof (b_dimless));
      st = pod_state_create (file, dimension, nx, ny, nz, nfields, names,
                             b_dimless, n_components, batch_size);
      st->write_vti = vti;
      free (names);

      // Register requested reflection symmetries and per-field parities
      if (reflect && reflect[0]) {
        double * signs = qmalloc (nfields, double);
        for (const char * rp = reflect; *rp; rp++) {
          int ax = (*rp == 'x') ? 0 : (*rp == 'y' && dimension > 1) ? 1
                 : (*rp == 'z' && dimension > 2) ? 2 : -1;
          if (ax >= 0) {
            int i = 0;
            for (scalar s in list)
              signs[i++] = modal_field_parity (s, ax);
            pod_state_add_reflect (st, ax, signs);
          }
        }
        free (signs);
      }

      // Optionally reload a previously saved .pod basis for projection
      if (load && load[0] && !pod_load (st, load))
        fprintf (stderr, "output_pod: warning: failed to load '%s'\n", load);
      _pod_register (st);
    }

    // Strip Basilisk physical dimensions at the linear-algebra boundary:
    // qcc tracks units across calls and would reject dimensionless thresholds
    // or mixed-dimension scalar lists inside the pure-C SVD/Jacobi core.
    double * frame = qmalloc (total, double);
    memcpy (frame, buf, total*sizeof (double));
    double tval = 0.;
    memcpy (&tval, &t, sizeof (double));

    // Either freeze-and-project online or ingest snapshot into fit buffer
    if (project) {
      if (!st->frozen) {
        pod_state_flush (st);
        st->frozen = true;
        pod_save (st);
      }
      if (st->k_cur > 0) {
        double * a = qmalloc (st->k_cur, double);
        double rel_e = pod_state_project (st, frame, a);
        pod_append_coeffs (st, tval, iter, a, rel_e);
        free (a);
      }
    }
    else
      pod_state_fit (st, frame);

    free (frame);
  }

  free (buf);
}

#endif // POD_H

/**

# References

~~~bib

@inproceedings{brand2002,
  title={Incremental singular value decomposition of uncertain data with missing values},
  author={Brand, Matthew},
  booktitle={European Conference on Computer Vision (ECCV)},
  pages={707--720},
  year={2002},
  publisher={Springer},
  doi={10.1007/3-540-47969-4_47}
}

@article{ross2008,
  title={Incremental learning for robust visual tracking},
  author={Ross, David A. and Lim, Jongwoo and Lin, Ruei-Sung and Yang, Ming-Hsuan},
  journal={International Journal of Computer Vision},
  volume={77},
  number={1--3},
  pages={125--141},
  year={2008},
  publisher={Springer},
  doi={10.1007/s11263-007-0075-7}
}

~~~
*/
