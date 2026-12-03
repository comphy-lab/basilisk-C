/**
# Streaming DMD Input/Output

Handles all rank-0 file input and output for `DmdState`:

- `<prefix>.vti`: ParaView `VTKImageData` file containing deduplicated DMD
  modes ($\operatorname{Im}(\mu) \ge 0$, written as `re`/`im` pairs for
  complex-conjugate modes).
- `<prefix>_spectrum.asc`: ASCII table of Ritz eigenvalues $\mu_j$, growth
  rates $\sigma_j$, frequencies $f_j$, and initial modal amplitudes.
- `<prefix>.dmd`: compact binary checkpoint (`BSKDMDM1`) that can be reloaded
  with `load = ...` to project or forecast new runs.
- `<prefix>_coeffs.asc`: streaming ASCII time series of deduplicated projected
  coefficients alongside projection and autonomous linear forecast errors.
*/

#ifndef DMD_IO_H
#define DMD_IO_H

#include "dmd_core.h"
#include "modal_vti.h"

// Keep one representative per complex-conjugate pair (Im(mu) >= 0)
static bool _dmd_mode_kept (double mu_im) { return mu_im >= -1e-12; }
static bool _dmd_mode_cplx (double mu_im) { return fabs (mu_im) > 1e-12; }

// Export deduplicated real/complex DMD spatial modes to a ParaView .vti file
static void dmd_write_vti (const DmdState * st)
{
  if (st->n_modes <= 0)
    return;

  // Count total scalar arrays (1 per real mode, 2 per complex-conjugate pair)
  int n_arr = 0;
  for (int j = 0; j < st->n_modes; j++) {
    if (!_dmd_mode_kept (st->mu_im[j])) continue;
    n_arr += (_dmd_mode_cplx (st->mu_im[j]) ? 2 : 1)*st->nfields;
  }
  if (n_arr <= 0)
    return;

  char ** names = qmalloc (n_arr, char *);
  const double ** ptrs = qmalloc (n_arr, const double *);
  size_t plane = (size_t)st->nx*(size_t)st->ny*(size_t)st->nz;

  int a = 0, oi = 0;
  for (int j = 0; j < st->n_modes; j++) {
    if (!_dmd_mode_kept (st->mu_im[j])) continue;
    bool cplx = _dmd_mode_cplx (st->mu_im[j]);
    const double * phr = st->phi_re + (size_t)j*st->N;
    const double * phi = st->phi_im + (size_t)j*st->N;
    for (int f = 0; f < st->nfields; f++) {
      size_t fl = strlen (st->field_names[f]) + 24;
      if (cplx) {
        names[a] = qmalloc (fl, char);
        snprintf (names[a], fl, "mode_%02d_re_%s", oi, st->field_names[f]);
        ptrs[a++] = phr + (size_t)f*plane;
        names[a] = qmalloc (fl, char);
        snprintf (names[a], fl, "mode_%02d_im_%s", oi, st->field_names[f]);
        ptrs[a++] = phi + (size_t)f*plane;
      }
      else {
        names[a] = qmalloc (fl, char);
        snprintf (names[a], fl, "mode_%02d_%s", oi, st->field_names[f]);
        ptrs[a++] = phr + (size_t)f*plane;
      }
    }
    oi++;
  }

  modal_vti_write (st->prefix, st->nx, st->ny, st->nz, st->box, n_arr, names, ptrs);
  for (int i = 0; i < n_arr; i++)
    free (names[i]);
  free (names);
  free (ptrs);
}

// Write Ritz eigenvalues, growth rates, frequencies, and amplitudes to _spectrum.asc
static void dmd_write_spectrum (const DmdState * st)
{
  if (st->n_modes <= 0)
    return;
  size_t plen = strlen (st->prefix);
  char * path = qmalloc (plen + 24, char);
  snprintf (path, plen + 24, "%s_spectrum.asc", st->prefix);
  FILE * fp = fopen (path, "w");
  if (fp) {
    fprintf (fp, "# mode mu_re mu_im abs_mu sigma freq amp\n");
    for (int j = 0; j < st->n_modes; j++)
      fprintf (fp, "%d %.12g %.12g %.12g %.12g %.12g %.12g\n",
               j, st->mu_re[j], st->mu_im[j], hypot (st->mu_re[j], st->mu_im[j]),
               st->sig[j], st->freq[j], hypot (st->amp_re[j], st->amp_im[j]));
    fclose (fp);
  }
  free (path);
}

// Atomically save the .dmd binary checkpoint, spectrum table, and .vti modes
static void dmd_save (const DmdState * st)
{
  if (st->n_modes <= 0)
    return;

  size_t plen = strlen (st->prefix);
  char * path = qmalloc (plen + 16, char);
  char * tmp  = qmalloc (plen + 20, char);
  snprintf (path, plen + 16, "%s.dmd", st->prefix);
  snprintf (tmp,  plen + 20, "%s.tmp.dmd", st->prefix);

  FILE * fp = fopen (tmp, "wb");
  if (fp) {
    const char magic[8] = {'B','S','K','D','M','D','M','1'};
    int32_t ihdr[6] = { st->ndim, st->nx, st->ny, st->nz, st->nfields, st->n_modes };
    double bmin[3] = {st->box[0].x, st->box[0].y, st->box[0].z};
    double bmax[3] = {st->box[1].x, st->box[1].y, st->box[1].z};
    double thdr[2] = { st->dt, st->t0 };
    fwrite (magic, 1, 8, fp);
    fwrite (ihdr, sizeof (int32_t), 6, fp);
    fwrite (&st->n_pairs, sizeof (int64_t), 1, fp);
    fwrite (bmin, sizeof (double), 3, fp);
    fwrite (bmax, sizeof (double), 3, fp);
    fwrite (thdr, sizeof (double), 2, fp);
    fwrite (st->mu_re,  sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->mu_im,  sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->sig,    sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->freq,   sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->amp_re, sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->amp_im, sizeof (double), (size_t)st->n_modes, fp);
    fwrite (st->phi_re, sizeof (double), (size_t)st->n_modes*st->N, fp);
    fwrite (st->phi_im, sizeof (double), (size_t)st->n_modes*st->N, fp);
    fclose (fp);
    rename (tmp, path);
  }
  free (path); free (tmp);

  dmd_write_spectrum (st);
  if (st->write_vti)
    dmd_write_vti (st);
}

// Reload a saved .dmd checkpoint into `st` and mark the model as frozen
static bool dmd_load (DmdState * st, const char * path)
{
  FILE * fp = fopen (path, "rb");
  if (!fp)
    return false;

  // Validate magic string and grid dimensions against the current state
  char magic[8];
  int32_t ihdr[6];
  int64_t npairs = 0;
  double bmin[3], bmax[3], thdr[2];
  bool ok = fread (magic, 1, 8, fp) == 8 && !memcmp (magic, "BSKDMDM1", 8) &&
            fread (ihdr, sizeof (int32_t), 6, fp) == 6 &&
            fread (&npairs, sizeof (int64_t), 1, fp) == 1 &&
            fread (bmin, sizeof (double), 3, fp) == 3 &&
            fread (bmax, sizeof (double), 3, fp) == 3 &&
            fread (thdr, sizeof (double), 2, fp) == 2 &&
            ihdr[1] == st->nx && ihdr[2] == st->ny &&
            ihdr[3] == st->nz && ihdr[4] == st->nfields && ihdr[5] > 0;
  if (!ok) {
    fclose (fp);
    return false;
  }

  // Allocate and read eigenvalues, frequencies, amplitudes, and spatial modes
  int r = ihdr[5];
  st->n_pairs = npairs;
  st->dt = thdr[0]; st->t0 = thdr[1];
  st->n_modes = r;
  free (st->mu_re);  st->mu_re  = qmalloc (r, double);
  free (st->mu_im);  st->mu_im  = qmalloc (r, double);
  free (st->sig);    st->sig    = qmalloc (r, double);
  free (st->freq);   st->freq   = qmalloc (r, double);
  free (st->amp_re); st->amp_re = qmalloc (r, double);
  free (st->amp_im); st->amp_im = qmalloc (r, double);
  free (st->phi_re); st->phi_re = qmalloc ((size_t)r*st->N, double);
  free (st->phi_im); st->phi_im = qmalloc ((size_t)r*st->N, double);

  ok = fread (st->mu_re,  sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->mu_im,  sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->sig,    sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->freq,   sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->amp_re, sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->amp_im, sizeof (double), (size_t)r, fp) == (size_t)r &&
       fread (st->phi_re, sizeof (double), (size_t)r*st->N, fp) == (size_t)r*st->N &&
       fread (st->phi_im, sizeof (double), (size_t)r*st->N, fp) == (size_t)r*st->N;
  fclose (fp);
  if (ok) {
    st->frozen = true;
    _dmd_free_stream_bufs (st);
  }
  return ok;
}

// Append one row of deduplicated projected coefficients and errors to _coeffs.asc
static void dmd_append_coeffs (DmdState * st, double tval, int iter,
                               const double * cr, const double * ci,
                               double proj_err, double fcst_err)
{
  if (!st->coeffs_fp) {
    size_t plen = strlen (st->prefix);
    char * path = qmalloc (plen + 24, char);
    snprintf (path, plen + 24, "%s_coeffs.asc", st->prefix);
    st->coeffs_fp = fopen (path, "w");
    free (path);
    if (!st->coeffs_fp) return;
    fprintf (st->coeffs_fp, "# t iter");
    int oi = 0;
    for (int j = 0; j < st->n_modes; j++) {
      if (!_dmd_mode_kept (st->mu_im[j])) continue;
      if (_dmd_mode_cplx (st->mu_im[j]))
        fprintf (st->coeffs_fp, " c%d_re c%d_im", oi, oi);
      else
        fprintf (st->coeffs_fp, " c%d", oi);
      oi++;
    }
    fprintf (st->coeffs_fp, " proj_rel_err forecast_rel_err\n");
  }
  fprintf (st->coeffs_fp, "%.12g %d", tval, iter);
  for (int j = 0; j < st->n_modes; j++) {
    if (!_dmd_mode_kept (st->mu_im[j])) continue;
    if (_dmd_mode_cplx (st->mu_im[j]))
      fprintf (st->coeffs_fp, " %.12g %.12g", cr[j], ci[j]);
    else
      fprintf (st->coeffs_fp, " %.12g", cr[j]);
  }
  fprintf (st->coeffs_fp, " %.12g %.12g\n", proj_err, fcst_err);
  fflush (st->coeffs_fp);
}

#endif // DMD_IO_H
