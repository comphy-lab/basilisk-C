/**
# Streaming Dynamic Mode Decomposition

Dynamic Mode Decomposition (DMD; [Schmid (2010)](#schmid2010)) extracts spatial
flow structures that oscillate at a single frequency $f_j$ with a single
exponential growth or decay rate $\sigma_j$. Standard DMD requires storing the
entire snapshot sequence on disk before computing an offline SVD. Instead, this
module uses Streaming DMD ([Hemati et al. (2014)](#hemati2014)) with Exact DMD
modes ([Tu et al. (2014)](#tu2014)).

As the simulation runs, it samples any list of Basilisk scalar fields at
uniform $\Delta t$ onto a Cartesian box or slice and updates compact subspaces
in fixed $O(N r_{\text{sub}})$ memory. Typical usage has two phases:

- Fit (`project = false`) to extract the DMD eigenvalues, frequencies, growth
  rates, and spatial modes.
- Project (`project = true`) to track online modal amplitudes and evaluate
  both projection and autonomous linear forecast errors.
*/

#ifndef DMD_H
#define DMD_H

#include "modal_sample.h"
#include "dmd_utils.h"

/**
### *output_dmd()*: Stream Uniform-$\Delta t$ Snapshots to Fit or Evaluate

* `list`: Basilisk `scalar *` fields forming the DMD state vector (e.g. `{u.x, u.y}`).
* `file`: output stem (writes `<file>.dmd`, `<file>.vti`, `<file>_spectrum.asc`, `<file>_coeffs.asc`).
* `box`, `n`: sampling region and Cartesian resolution (defaults to full domain).
* `rank`: target DMD rank $r$ (default `9`).
* `max_rank`: streaming subspace cap $r_{\text{sub}}$ (`0` = auto `2*rank + 6` oversampling).
* `rho`: exponential forgetting factor in `(0, 1]` (default `1.0`).
* `linear`, `mask`: bilinear/trilinear interpolation and optional `mask < 0` zeroing.
* `project`: `false` accumulates pairs; `true` freezes the DMD model and logs projected coefficients + errors.
* `reflect`: fit-only pair reflection axes (e.g. `"y"`, `"xy"`); uses `s.parity` or `s.v`.
* `load`: optional `.dmd` checkpoint path to start directly in frozen projection/forecast mode.
* `vti`: write ParaView `<file>.vti` spatial modes on save (default `true`).
* `delays`: number of stacked time-delay frames $q \ge 1$ for Hankel DMD
  ([Arbabi & Mezić (2017)](#arbabi2017)); `1` (default) is standard DMD.
*/

trace
void output_dmd (scalar * list,
                 const char * file,
                 coord box[2] = {{0, 0, 0}, {0, 0, 0}},
                 coord n = {0, 0, 0},
                 int rank = 9,
                 int max_rank = 0,
                 double rho = 1.,
                 bool linear = false,
                 bool project = false,
                 const char * reflect = NULL,
                 const char * load = NULL,
                 scalar mask = {-1},
                 bool vti = true,
                 int delays = 1)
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
    // Look up or lazily initialize the DMD state on first call
    DmdState * st = _dmd_find (file);
    if (!st) {
      const char ** names = qmalloc (nfields, const char *);
      int fi = 0;
      for (scalar s in list)
        names[fi++] = s.name ? s.name : "s";
      coord b_dimless[2] = {{0, 0, 0}, {0, 0, 0}};
      memcpy (b_dimless, b, sizeof (b_dimless));
      st = dmd_state_create (file, dimension, nx, ny, nz, nfields, names,
                             b_dimless, rank, max_rank, rho, delays);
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
            dmd_state_add_reflect (st, ax, signs);
          }
        }
        free (signs);
      }

      // Optionally reload a previously saved .dmd model for projection/forecast
      if (load && load[0] && !dmd_load (st, load))
        fprintf (stderr, "output_dmd: warning: failed to load '%s'\n", load);
      _dmd_register (st);
    }

    // Strip Basilisk physical dimensions at the linear-algebra boundary:
    // qcc tracks units across calls and would reject dimensionless thresholds
    // or mixed-dimension scalar lists inside the DMD/GSL core.
    double * frame = qmalloc (total, double);
    memcpy (frame, buf, total*sizeof (double));
    double tval = 0.;
    memcpy (&tval, &t, sizeof (double));

    // Either freeze-and-evaluate online or ingest snapshot pair into fit state
    if (project) {
      if (!st->frozen) {
        dmd_state_freeze (st);
        dmd_save (st);
      }
      if (st->n_modes > 0) {
        double * cr = qcalloc (st->n_modes, double);
        double * ci = qcalloc (st->n_modes, double);
        double pe = 0., fe = 0.;
        dmd_state_eval (st, tval, frame, cr, ci, &pe, &fe);
        dmd_append_coeffs (st, tval, iter, cr, ci, pe, fe);
        free (cr); free (ci);
      }
    }
    else
      dmd_state_fit (st, tval, frame);

    free (frame);
  }

  free (buf);
}

#endif // DMD_H

/**

# References

~~~bib

@article{arbabi2017,
  title={Ergodic theory, dynamic mode decomposition, and computation of spectral properties of the Koopman operator},
  author={Arbabi, Hassan and Mezi{\'c}, Igor},
  journal={SIAM Journal on Applied Dynamical Systems},
  volume={16},
  number={4},
  pages={2096--2126},
  year={2017},
  publisher={SIAM},
  doi={10.1137/17M1125236}
}

@article{hemati2014,
  title={Dynamic mode decomposition for large and streaming datasets},
  author={Hemati, Maziar S. and Williams, Matthew O. and Rowley, Clarence W.},
  journal={Physics of Fluids},
  volume={26},
  number={11},
  pages={111701},
  year={2014},
  publisher={AIP Publishing},
  doi={10.1063/1.4898015}
}

@article{schmid2010,
  title={Dynamic mode decomposition of numerical and experimental data},
  author={Schmid, Peter J.},
  journal={Journal of Fluid Mechanics},
  volume={656},
  pages={5--28},
  year={2010},
  publisher={Cambridge University Press},
  doi={10.1017/S0022112010001217}
}

@article{tu2014,
  title={On dynamic mode decomposition: theory and applications},
  author={Tu, Jonathan H. and Rowley, Clarence W. and Luchtenburg, Dirk M. and Brunton, Steven L. and Kutz, J. Nathan},
  journal={Journal of Computational Dynamics},
  volume={1},
  number={2},
  pages={391--421},
  year={2014},
  doi={10.3934/jcd.2014.1.391}
}

~~~
*/
