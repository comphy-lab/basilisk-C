/**
# Streaming POD Input/Output

Handles all rank-0 file input and output for `PodState`:

- `<prefix>.vti`: ParaView `VTKImageData` file containing the mean field and
  spatial POD modes.
- `<prefix>_spectrum.asc`: ASCII table of singular values, eigenvalues,
  energy ratios, and cumulative energy.
- `<prefix>.pod`: compact binary checkpoint (`BSKPODM1`) that can be reloaded
  with `load = ...` to project new runs onto a previously computed basis.
- `<prefix>_coeffs.asc`: streaming ASCII time series of projected modal
  amplitudes $a_j(t)$ and relative reconstruction error.
*/

#ifndef POD_IO_H
#define POD_IO_H

#include "pod_core.h"
#include "modal_vti.h"

// Export the mean field and each spatial POD mode to a ParaView .vti file
static void pod_write_vti (const PodState * st)
{
  if (st->k_cur <= 0)
    return;
  int n_arr = (1 + st->k_cur)*st->nfields;
  char ** names = qmalloc (n_arr, char *);
  const double ** ptrs = qmalloc (n_arr, const double *);
  size_t plane = (size_t)st->nx*(size_t)st->ny*(size_t)st->nz;

  // Collect array names and pointers for mean and modes
  int a = 0;
  for (int f = 0; f < st->nfields; f++, a++) {
    names[a] = qmalloc (strlen (st->field_names[f]) + 16, char);
    snprintf (names[a], strlen (st->field_names[f]) + 16, "mean_%s", st->field_names[f]);
    ptrs[a] = st->mean + (size_t)f*plane;
  }
  for (int m = 0; m < st->k_cur; m++)
    for (int f = 0; f < st->nfields; f++, a++) {
      names[a] = qmalloc (strlen (st->field_names[f]) + 20, char);
      snprintf (names[a], strlen (st->field_names[f]) + 20, "mode%02d_%s", m, st->field_names[f]);
      ptrs[a] = st->V + (size_t)m*st->N + (size_t)f*plane;
    }

  modal_vti_write (st->prefix, st->nx, st->ny, st->nz, st->box, n_arr, names, ptrs);
  for (int i = 0; i < n_arr; i++)
    free (names[i]);
  free (names);
  free (ptrs);
}

// Write the decreasing POD eigenvalue spectrum to <prefix>_spectrum.asc
static void pod_write_spectrum (const PodState * st)
{
  if (st->k_cur <= 0)
    return;
  size_t plen = strlen (st->prefix);
  char * path = qmalloc (plen + 20, char);
  snprintf (path, plen + 20, "%s_spectrum.asc", st->prefix);
  FILE * fp = fopen (path, "w");
  free (path);
  if (!fp)
    return;

  fprintf (fp, "# mode singular_value eigenvalue energy_ratio cumulative_energy\n");
  double cum = 0.;
  for (int j = 0; j < st->k_cur; j++) {
    double s2 = sq (st->S[j]);
    double ev  = (st->n_seen > 1) ? s2/(double)(st->n_seen - 1) : 0.;
    double evr = (st->total_ss > 0.) ? s2/st->total_ss : 0.;
    cum += evr;
    fprintf (fp, "%d %.12g %.12g %.12g %.12g\n", j, st->S[j], ev, evr, cum);
  }
  fclose (fp);
}

// Atomically save the .pod binary checkpoint, spectrum table, and .vti modes
static void pod_save (const PodState * st)
{
  if (st->k_cur <= 0)
    return;

  size_t plen = strlen (st->prefix);
  char * path = qmalloc (plen + 16, char);
  char * tmp  = qmalloc (plen + 20, char);
  snprintf (path, plen + 16, "%s.pod", st->prefix);
  snprintf (tmp,  plen + 20, "%s.tmp.pod", st->prefix);

  FILE * fp = fopen (tmp, "wb");
  if (fp) {
    // Pack header metadata and compute modal eigenvalues / energy ratios
    const char magic[8] = {'B','S','K','P','O','D','M','1'};
    int32_t ihdr[6] = { st->ndim, st->nx, st->ny, st->nz, st->nfields, st->k_cur };
    int64_t nseen = st->n_seen;
    double bmin[3] = {st->box[0].x, st->box[0].y, st->box[0].z};
    double bmax[3] = {st->box[1].x, st->box[1].y, st->box[1].z};
    size_t nlen = 0;
    for (int f = 0; f < st->nfields; f++)
      nlen += strlen (st->field_names[f]) + 1;
    int32_t nlen32 = (int32_t)nlen;

    double * ev  = qmalloc (st->k_cur, double);
    double * evr = qmalloc (st->k_cur, double);
    for (int j = 0; j < st->k_cur; j++) {
      double s2 = sq (st->S[j]);
      ev[j]  = (st->n_seen > 1) ? s2/(double)(st->n_seen - 1) : 0.;
      evr[j] = (st->total_ss > 0.) ? s2/st->total_ss : 0.;
    }

    // Write binary payload and atomically replace target file
    fwrite (magic, 1, 8, fp);
    fwrite (ihdr, sizeof (int32_t), 6, fp);
    fwrite (&nseen, sizeof (int64_t), 1, fp);
    fwrite (bmin, sizeof (double), 3, fp);
    fwrite (bmax, sizeof (double), 3, fp);
    fwrite (&st->total_ss, sizeof (double), 1, fp);
    fwrite (&nlen32, sizeof (int32_t), 1, fp);
    for (int f = 0; f < st->nfields; f++)
      fwrite (st->field_names[f], 1, strlen (st->field_names[f]) + 1, fp);
    fwrite (st->mean, sizeof (double), st->N, fp);
    fwrite (st->S,    sizeof (double), (size_t)st->k_cur, fp);
    fwrite (ev,       sizeof (double), (size_t)st->k_cur, fp);
    fwrite (evr,      sizeof (double), (size_t)st->k_cur, fp);
    fwrite (st->V,    sizeof (double), (size_t)st->k_cur*st->N, fp);
    fclose (fp);
    rename (tmp, path);
    free (ev); free (evr);
  }
  free (path); free (tmp);

  pod_write_spectrum (st);
  if (st->write_vti)
    pod_write_vti (st);
}

// Reload a saved .pod checkpoint into `st` and mark the basis as frozen
static bool pod_load (PodState * st, const char * path)
{
  FILE * fp = fopen (path, "rb");
  if (!fp)
    return false;

  // Validate magic string and grid dimensions against the current state
  char magic[8];
  int32_t ihdr[6], nlen32 = 0;
  int64_t nseen = 0;
  double bmin[3], bmax[3], tss = 0.;

  bool ok = (fread (magic, 1, 8, fp) == 8 && !memcmp (magic, "BSKPODM1", 8) &&
             fread (ihdr, sizeof (int32_t), 6, fp) == 6 &&
             fread (&nseen, sizeof (int64_t), 1, fp) == 1 &&
             fread (bmin, sizeof (double), 3, fp) == 3 &&
             fread (bmax, sizeof (double), 3, fp) == 3 &&
             fread (&tss, sizeof (double), 1, fp) == 1 &&
             fread (&nlen32, sizeof (int32_t), 1, fp) == 1);
  if (ok && (ihdr[1] != st->nx || ihdr[2] != st->ny || ihdr[3] != st->nz ||
             ihdr[4] != st->nfields))
    ok = false;

  // Read mean, singular values, and spatial modes (skipping derived ev/evr)
  if (ok) {
    if (nlen32 > 0) fseek (fp, nlen32, SEEK_CUR);
    int k = ihdr[5];
    if (k > st->k_target) {
      free (st->V); free (st->S);
      st->k_target = k;
      st->V = qcalloc ((size_t)k*st->N, double);
      st->S = qcalloc (k, double);
    }
    st->k_cur = k; st->n_seen = nseen; st->total_ss = tss;
    ok = (fread (st->mean, sizeof (double), st->N, fp) == st->N &&
          fread (st->S,    sizeof (double), (size_t)k, fp) == (size_t)k);
    if (ok) fseek (fp, 2L*(long)k*(long)sizeof (double), SEEK_CUR);
    if (ok) ok = (fread (st->V, sizeof (double), (size_t)k*st->N, fp) == (size_t)k*st->N);
    if (ok) st->frozen = true;
  }
  fclose (fp);
  return ok;
}

// Append one row of projected modal amplitudes and relative residual to _coeffs.asc
static void pod_append_coeffs (PodState * st, double t_val, int it_val,
                               const double * a, double rel_e)
{
  if (!st->coeffs_fp) {
    size_t plen = strlen (st->prefix);
    char * cpath = qmalloc (plen + 20, char);
    snprintf (cpath, plen + 20, "%s_coeffs.asc", st->prefix);
    st->coeffs_fp = fopen (cpath, "w");
    free (cpath);
    if (st->coeffs_fp) {
      fprintf (st->coeffs_fp, "# t iter");
      for (int j = 0; j < st->k_cur; j++)
        fprintf (st->coeffs_fp, " a%d", j);
      fprintf (st->coeffs_fp, " rel_err\n");
    }
  }
  if (st->coeffs_fp) {
    fprintf (st->coeffs_fp, "%.12g %d", t_val, it_val);
    for (int j = 0; j < st->k_cur; j++)
      fprintf (st->coeffs_fp, " %.12g", a[j]);
    fprintf (st->coeffs_fp, " %.12g\n", rel_e);
    fflush (st->coeffs_fp);
  }
}

#endif // POD_IO_H
