/**
# Streaming DMD Core

Given a sequence of uniform-$\Delta t$ snapshot pairs
$(\mathbf{x}_k, \mathbf{y}_k) = (\mathbf{x}(t_k), \mathbf{x}(t_k + \Delta t))$
stacked as columns of $X, Y \in \mathbb{R}^{N \times m}$, Dynamic Mode
Decomposition ([Schmid (2010)](#schmid2010)) seeks the eigendecomposition of
the best-fit linear operator $Y \approx A_{\text{op}} X$.

Rather than storing $X$ and $Y$, this core implements the $O(N r_{\text{sub}})$
Streaming DMD algorithm of [Hemati et al. (2014)](#hemati2014) with Exact DMD
modes ([Tu et al. (2014)](#tu2014)): it maintains compact orthonormal bases
$Q_X, Q_Y$ and small Gram / cross-Gram matrices $(G_X, G_Y, A)$ in fixed memory
and releases all streaming work buffers upon freezing.
*/

#ifndef DMD_CORE_H
#define DMD_CORE_H

#include "modal_linalg.h"
#include "modal_sample.h"
#include "dmd_delay.h"

typedef struct {
  // Output metadata and Cartesian grid geometry
  char * file;
  char * prefix;
  int ndim, nx, ny, nz, nfields;
  size_t N;
  char ** field_names;
  coord box[2];

  // Target DMD rank, oversampled subspace cap, forgetting factor, freeze flag
  int rank, max_rank, cap;
  double rho, eps;
  bool frozen;

  // Streaming subspaces and small Gram matrices (released once frozen)
  int rx, ry;
  double * Qx, * Qy;
  double ** Gx, ** Gy, ** A;
  int64_t n_pairs;

  // Reflection symmetries and (q + 1)-slot time-delay sliding window
  int n_reflect, orbit_size;
  int reflect_axis[3];
  double * reflect_signs[3];
  DmdDelayWindow delay;

  // Sampling clock and initial snapshot x0 (used for modal amplitudes)
  double t0, t_prev, dt_sum, dt;
  int n_dt;
  double * x0;

  // Extracted Exact DMD model (allocated on freeze or dmd_load)
  int n_modes;
  double * mu_re, * mu_im;
  double * sig, * freq;
  double * amp_re, * amp_im;
  double * phi_re, * phi_im;

  bool write_vti;
  FILE * coeffs_fp;
} DmdState;

static void _dmd_strip_ext (const char * file, char * out, size_t len)
{
  snprintf (out, len, "%s", file);
  char * dot = strrchr (out, '.');
  if (dot && (!strcmp (dot, ".dmd") || !strcmp (dot, ".sdmd") ||
              !strcmp (dot, ".vti") || !strcmp (dot, ".npz")))
    *dot = '\0';
}

// Free streaming work buffers once the DMD model has been frozen or loaded
static void _dmd_free_stream_bufs (DmdState * st)
{
  free (st->Qx); st->Qx = NULL;
  free (st->Qy); st->Qy = NULL;
  if (st->Gx) { matrix_free (st->Gx); st->Gx = NULL; }
  if (st->Gy) { matrix_free (st->Gy); st->Gy = NULL; }
  if (st->A)  { matrix_free (st->A);  st->A  = NULL; }
  dmd_delay_free (&st->delay);
  free (st->x0);         st->x0         = NULL;
  st->rx = st->ry = 0;
}

static DmdState * dmd_state_create (const char * file, int ndim,
                                    int nx, int ny, int nz, int nfields,
                                    const char ** names, coord box[2],
                                    int rank, int max_rank, double rho,
                                    int delays)
{
  DmdState * st = qcalloc (1, DmdState);
  st->write_vti = true;
  st->file = strdup (file);
  size_t flen = strlen (file) + 8;
  st->prefix = qmalloc (flen, char);
  _dmd_strip_ext (file, st->prefix, flen);

  st->ndim = ndim;
  st->nx = nx; st->ny = ny; st->nz = nz;
  st->nfields = nfields;
  st->N = (size_t)nfields*(size_t)nx*(size_t)ny*(size_t)nz;
  st->field_names = qmalloc (nfields, char *);
  for (int f = 0; f < nfields; f++)
    st->field_names[f] = strdup (names[f] ? names[f] : "s");
  st->box[0] = box[0];
  st->box[1] = box[1];

  st->rank = max (rank, 1);
  st->max_rank = (max_rank > 0) ? max (max_rank, st->rank) : (2*st->rank + 6);
  st->cap = st->max_rank + 8;
  st->rho = clamp (rho, 1e-6, 1.);
  st->eps = 1e-10;

  st->orbit_size = 1;
  dmd_delay_init (&st->delay, st->N, delays);
  size_t Nd = st->delay.Nd;

  st->Qx = qcalloc ((size_t)st->cap*Nd, double);
  st->Qy = qcalloc ((size_t)st->cap*Nd, double);
  st->Gx = (double **) matrix_new (st->cap, st->cap, sizeof (double));
  st->Gy = (double **) matrix_new (st->cap, st->cap, sizeof (double));
  st->A  = (double **) matrix_new (st->cap, st->cap, sizeof (double));
  for (int i = 0; i < st->cap; i++)
    for (int j = 0; j < st->cap; j++)
      st->Gx[i][j] = st->Gy[i][j] = st->A[i][j] = 0.;

  st->x0 = qmalloc (Nd, double);
  return st;
}

static void dmd_state_add_reflect (DmdState * st, int axis, const double * signs)
{
  if (st->n_reflect >= 3 || st->delay.fill > 0 || st->frozen)
    return;
  int r = st->n_reflect++;
  st->reflect_axis[r] = axis;
  st->reflect_signs[r] = qmalloc (st->nfields, double);
  memcpy (st->reflect_signs[r], signs, (size_t)st->nfields*sizeof (double));
  st->orbit_size *= 2;
  dmd_delay_resize_orbit (&st->delay, st->orbit_size);
}

static void dmd_state_free (DmdState * st)
{
  if (!st) return;
  if (st->coeffs_fp) fclose (st->coeffs_fp);
  for (int f = 0; f < st->nfields; f++) free (st->field_names[f]);
  free (st->field_names);
  for (int r = 0; r < st->n_reflect; r++) free (st->reflect_signs[r]);
  free (st->file); free (st->prefix);
  _dmd_free_stream_bufs (st);
  free (st->mu_re); free (st->mu_im);
  free (st->sig);   free (st->freq);
  free (st->amp_re); free (st->amp_im);
  free (st->phi_re); free (st->phi_im);
  free (st);
}

// 2-pass Modified Gram-Schmidt projection of v onto orthonormal rows Q[0..r-1]
static double _dmd_mgs_project (int r, size_t N, const double * Q,
                                const double * v, double * c, double * e)
{
  memcpy (e, v, N*sizeof (double));
  for (int j = 0; j < r; j++) c[j] = 0.;
  for (int pass = 0; pass < 2; pass++) {
    for (int j = 0; j < r; j++) {
      const double * qj = Q + (size_t)j*N;
      double dot = cblas_ddot ((int)N, qj, 1, e, 1);
      c[j] += dot;
      cblas_daxpy ((int)N, -dot, qj, 1, e, 1);
    }
  }
  return cblas_dnrm2 ((int)N, e, 1);
}

/**
### POD Subspace Compression (`rx > max_rank` or `ry > max_rank`)

Whenever a streaming basis grows beyond `max_rank`, diagonalize its symmetric
Gram matrix $G = U \Lambda U^\top$, retain the top $r_{\text{sub}}$ POD
directions $Q \leftarrow Q U_r$, set $G \leftarrow \Lambda_r$, and rotate the
cross-Gram matrix $A \leftarrow A U_r$ (X side) or $U_r^\top A$ (Y side).
*/
static void _dmd_compress_side (int * r_ptr, int r_target, size_t N, int cap,
                                double * Q, double ** G, double ** A,
                                int other_r, bool is_x)
{
  int r = *r_ptr;
  if (r <= r_target) return;

  double ** Gsym = (double **) matrix_new (r, r, sizeof (double));
  double ** U    = (double **) matrix_new (r, r, sizeof (double));
  double * evals = qmalloc (r, double);
  for (int i = 0; i < r; i++)
    for (int j = 0; j < r; j++)
      Gsym[i][j] = 0.5*(G[i][j] + G[j][i]);
  modal_jacobi_sym (r, Gsym, evals, U);

  // Rotate spatial basis Q <- U_r^T Q
  double * Qnew = qcalloc ((size_t)r_target*N, double);
  cblas_dgemm (CblasRowMajor, CblasTrans, CblasNoTrans,
               r_target, (int)N, r, 1., U[0], r, Q, (int)N, 0., Qnew, (int)N);
  memcpy (Q, Qnew, (size_t)r_target*N*sizeof (double));
  free (Qnew);

  for (int i = 0; i < r; i++)
    for (int j = 0; j < r; j++)
      G[i][j] = (i == j && i < r_target) ? max (evals[i], 0.) : 0.;

  // Rotate cross-Gram matrix A <- A U_r (X side) or U_r^T A (Y side)
  int nr = is_x ? other_r : r_target;
  int nc = is_x ? r_target : other_r;
  if (nr > 0 && nc > 0) {
    double * Anew = qcalloc ((size_t)nr*(size_t)nc, double);
    if (is_x)
      cblas_dgemm (CblasRowMajor, CblasNoTrans, CblasNoTrans,
                   other_r, r_target, r, 1., A[0], cap, U[0], r, 0., Anew, r_target);
    else
      cblas_dgemm (CblasRowMajor, CblasTrans, CblasNoTrans,
                   r_target, other_r, r, 1., U[0], r, A[0], cap, 0., Anew, other_r);
    for (int i = 0; i < (is_x ? other_r : r); i++)
      for (int j = 0; j < (is_x ? r : other_r); j++)
        A[i][j] = (i < nr && j < nc) ? Anew[(size_t)i*(size_t)nc + (size_t)j] : 0.;
    free (Anew);
  }

  *r_ptr = r_target;
  matrix_free (Gsym); matrix_free (U);
  free (evals);
}

/**
### Streaming Pair Update ([Hemati et al. (2014)](#hemati2014))

For each new pair $(\mathbf{x}, \mathbf{y})$, project onto $(Q_X, Q_Y)$ via
2-pass MGS, expand either basis if its orthogonal residual exceeds $\epsilon$,
and update the small Gram / cross-Gram matrices with forgetting factor $\rho$:
$$
G_X \leftarrow \rho G_X + \tilde{\mathbf{x}}\tilde{\mathbf{x}}^\top, \qquad
G_Y \leftarrow \rho G_Y + \tilde{\mathbf{y}}\tilde{\mathbf{y}}^\top, \qquad
A   \leftarrow \rho A   + \tilde{\mathbf{y}}\tilde{\mathbf{x}}^\top.
$$
*/
static void _dmd_update_pair (DmdState * st, const double * x, const double * y)
{
  size_t N = st->delay.Nd;
  double nx = cblas_dnrm2 ((int)N, x, 1);
  double ny = cblas_dnrm2 ((int)N, y, 1);
  if (nx == 0. && ny == 0.) return;

  if (st->n_pairs == 0) {
    if (nx == 0. || ny == 0.) return;
    for (size_t i = 0; i < N; i++) { st->Qx[i] = x[i]/nx; st->Qy[i] = y[i]/ny; }
    st->Gx[0][0] = nx*nx; st->Gy[0][0] = ny*ny; st->A[0][0] = ny*nx;
    st->rx = st->ry = 1;
    st->n_pairs = 1;
    return;
  }

  double * xt = qcalloc (st->cap, double);
  double * yt = qcalloc (st->cap, double);
  double * ex = qmalloc (N, double);
  double * ey = qmalloc (N, double);

  double nex = _dmd_mgs_project (st->rx, N, st->Qx, x, xt, ex);
  double ney = _dmd_mgs_project (st->ry, N, st->Qy, y, yt, ey);

  // Expand Qx / Qy when the residual carries new subspace energy
  if (nex > st->eps*nx && st->rx < st->cap) {
    double * qx_new = st->Qx + (size_t)st->rx*N;
    for (size_t i = 0; i < N; i++) qx_new[i] = ex[i]/nex;
    for (int i = 0; i <= st->rx; i++) st->Gx[i][st->rx] = st->Gx[st->rx][i] = 0.;
    for (int i = 0; i < st->ry; i++) st->A[i][st->rx] = 0.;
    xt[st->rx++] = nex;
  }
  if (ney > st->eps*ny && st->ry < st->cap) {
    double * qy_new = st->Qy + (size_t)st->ry*N;
    for (size_t i = 0; i < N; i++) qy_new[i] = ey[i]/ney;
    for (int i = 0; i <= st->ry; i++) st->Gy[i][st->ry] = st->Gy[st->ry][i] = 0.;
    for (int j = 0; j < st->rx; j++) st->A[st->ry][j] = 0.;
    yt[st->ry++] = ney;
  }

  // Rank-1 Gram and cross-Gram updates
  for (int i = 0; i < st->rx; i++)
    for (int j = 0; j < st->rx; j++)
      st->Gx[i][j] = st->rho*st->Gx[i][j] + xt[i]*xt[j];
  for (int i = 0; i < st->ry; i++)
    for (int j = 0; j < st->ry; j++)
      st->Gy[i][j] = st->rho*st->Gy[i][j] + yt[i]*yt[j];
  for (int i = 0; i < st->ry; i++)
    for (int j = 0; j < st->rx; j++)
      st->A[i][j] = st->rho*st->A[i][j] + yt[i]*xt[j];
  st->n_pairs++;

  free (xt); free (yt); free (ex); free (ey);
}

/**
### Orbit-Atomic Reflection Pairing (`reflect`)

When the flow is equivariant under a reflection $\mathcal{R}$
([Holmes et al. (2012)](#holmes2012)), each consecutive pair
$(\mathbf{x}_k, \mathbf{y}_k)$ is paired with $(\mathcal{R}\mathbf{x}_k,
\mathcal{R}\mathbf{y}_k)$ and subspace compression is deferred until the full
reflection orbit has been ingested. This preserves exact $\mathcal{R}$-equivariance
of the reduced Koopman operator, giving every non-degenerate DMD mode pure
even or odd parity to machine precision.
*/
static void dmd_state_fit (DmdState * st, double tval, const double * frame)
{
  size_t N = st->N, Nd = st->delay.Nd;
  double * cur = qmalloc ((size_t)st->orbit_size*N, double);
  memcpy (cur, frame, N*sizeof (double));
  int nf = 1;
  for (int r = 0; r < st->n_reflect; r++) {
    for (int j = 0; j < nf; j++)
      modal_reflect_frame (cur + (size_t)j*N, cur + (size_t)(nf + j)*N,
                           st->nfields, st->nx, st->ny, st->nz,
                           st->reflect_axis[r], st->reflect_signs[r]);
    nf *= 2;
  }

  // Track initial timestamp t0 and average sampling interval dt
  if (st->delay.fill == 0)
    st->t0 = st->t_prev = tval;
  else {
    double dt_step = tval - st->t_prev;
    if (dt_step > 0.) {
      st->dt_sum = st->n_dt ? st->dt_sum + dt_step : dt_step;
      st->n_dt++;
    }
    st->t_prev = tval;
  }

  // Advance the (q + 1)-slot delay window; ingest pairs once a full pair is ready
  if (dmd_delay_push (&st->delay, cur, st->x0)) {
    for (int j = 0; j < nf; j++) {
      const double * xj, * yj;
      dmd_delay_pair (&st->delay, j, &xj, &yj);
      _dmd_update_pair (st, xj, yj);
    }
    _dmd_compress_side (&st->rx, st->max_rank, Nd, st->cap, st->Qx, st->Gx, st->A, st->ry, true);
    _dmd_compress_side (&st->ry, st->max_rank, Nd, st->cap, st->Qy, st->Gy, st->A, st->rx, false);
  }
  free (cur);
}

// Least-squares complex projection c = argmin ||Phi c - x||_2 via normal equations
static void _dmd_project_coeffs_vec (int r, size_t len,
                                     const double * phi_re, const double * phi_im,
                                     const double * x, double * cr, double * ci)
{
  double ** Gr = (double **) matrix_new (r, r, sizeof (double));
  double ** Gi = (double **) matrix_new (r, r, sizeof (double));
  double * br = qcalloc (r, double);
  double * bi = qcalloc (r, double);

  for (int a = 0; a < r; a++) {
    const double * par = phi_re + (size_t)a*len;
    const double * pai = phi_im + (size_t)a*len;
    br[a] =  cblas_ddot ((int)len, par, 1, x, 1);
    bi[a] = -cblas_ddot ((int)len, pai, 1, x, 1);
    for (int b = a; b < r; b++) {
      const double * pbr = phi_re + (size_t)b*len;
      const double * pbi = phi_im + (size_t)b*len;
      double gr = cblas_ddot ((int)len, par, 1, pbr, 1) + cblas_ddot ((int)len, pai, 1, pbi, 1);
      double gi = cblas_ddot ((int)len, par, 1, pbi, 1) - cblas_ddot ((int)len, pai, 1, pbr, 1);
      Gr[a][b] = Gr[b][a] = gr;
      Gi[a][b] = gi; Gi[b][a] = -gi;
    }
  }
  modal_csolve (r, Gr, Gi, br, bi, cr, ci);
  free (br); free (bi);
  matrix_free (Gr); matrix_free (Gi);
}

static void _dmd_project_coeffs (const DmdState * st, const double * x,
                                 double * cr, double * ci)
{
  _dmd_project_coeffs_vec (st->n_modes, st->N, st->phi_re, st->phi_im, x, cr, ci);
}

// Reconstruct unit-norm Exact DMD modes (in embedded space Nd) and continuous (sigma, freq)
static void _dmd_reconstruct_modes (DmdState * st, int r, int ry,
                                    const double * Qxr, double ** AGp,
                                    double ** wr_vec, double ** wi_vec,
                                    double * psi_re, double * psi_im)
{
  size_t Nd = st->delay.Nd;
  for (int j = 0; j < r; j++) {
    double * phr = psi_re + (size_t)j*Nd;
    double * phi = psi_im + (size_t)j*Nd;
    double mu_abs = hypot (st->mu_re[j], st->mu_im[j]);
    if (mu_abs > 1e-12) {
      double inv_r, inv_i;
      _modal_cdiv (1., 0., st->mu_re[j], st->mu_im[j], &inv_r, &inv_i);
      for (int a = 0; a < ry; a++) {
        double cr = 0., ci = 0.;
        for (int b = 0; b < r; b++) {
          cr += AGp[a][b]*wr_vec[b][j];
          ci += AGp[a][b]*wi_vec[b][j];
        }
        double sr = cr*inv_r - ci*inv_i;
        double si = cr*inv_i + ci*inv_r;
        const double * qa = st->Qy + (size_t)a*Nd;
        cblas_daxpy ((int)Nd, sr, qa, 1, phr, 1);
        cblas_daxpy ((int)Nd, si, qa, 1, phi, 1);
      }
    }
    else {
      for (int a = 0; a < r; a++) {
        const double * qa = Qxr + (size_t)a*Nd;
        cblas_daxpy ((int)Nd, wr_vec[a][j], qa, 1, phr, 1);
        cblas_daxpy ((int)Nd, wi_vec[a][j], qa, 1, phi, 1);
      }
    }
    double nrm = hypot (cblas_dnrm2 ((int)Nd, phr, 1), cblas_dnrm2 ((int)Nd, phi, 1));
    if (nrm > 0.)
      for (size_t i = 0; i < Nd; i++) { phr[i] /= nrm; phi[i] /= nrm; }

    st->sig[j]  = log (max (mu_abs, 1e-30))/st->dt;
    st->freq[j] = atan2 (st->mu_im[j], st->mu_re[j])/(2.*pi*st->dt);
  }
}

// Sort extracted DMD modes by initial amplitude |b_j| descending
static void _dmd_sort_modes_by_amp (DmdState * st)
{
  int r = st->n_modes;
  size_t N = st->N;
  for (int i = 0; i < r - 1; i++) {
    int best = i;
    double bbest = hypot (st->amp_re[i], st->amp_im[i]);
    for (int j = i + 1; j < r; j++) {
      double bj = hypot (st->amp_re[j], st->amp_im[j]);
      if (bj > bbest) { bbest = bj; best = j; }
    }
    if (best != i) {
      swap (double, st->mu_re[i],  st->mu_re[best]);
      swap (double, st->mu_im[i],  st->mu_im[best]);
      swap (double, st->sig[i],    st->sig[best]);
      swap (double, st->freq[i],   st->freq[best]);
      swap (double, st->amp_re[i], st->amp_re[best]);
      swap (double, st->amp_im[i], st->amp_im[best]);
      double * phr_i = st->phi_re + (size_t)i*N, * phr_b = st->phi_re + (size_t)best*N;
      double * phi_i = st->phi_im + (size_t)i*N, * phi_b = st->phi_im + (size_t)best*N;
      for (size_t k = 0; k < N; k++) {
        swap (double, phr_i[k], phr_b[k]);
        swap (double, phi_i[k], phi_b[k]);
      }
    }
  }
}

/**
### Freeze & Exact DMD Extraction ([Tu et al. (2014)](#tu2014))

Truncate $G_X$ to its top $r$ POD directions $Q_{X,r} = Q_X U_{X,r}$, form the
small $r \times r$ reduced Koopman operator
$$
K = (Q_{X,r}^\top Q_Y)\, A_r\, G_{X,r}^{-1}, \qquad A_r = A\, U_{X,r},
$$
solve $K w_j = \mu_j w_j$, and recover the unit-norm Exact DMD modes
$\boldsymbol{\phi}_j = \mu_j^{-1} Q_Y A_r G_{X,r}^{-1} w_j$, continuous
eigenvalues $\sigma_j + 2\pi i f_j = \ln(\mu_j)/\Delta t$, and initial
amplitudes $\mathbf{b} = \Phi^+ \mathbf{x}_0$. All streaming work buffers are
freed immediately afterward.
*/
static void dmd_state_freeze (DmdState * st)
{
  if (st->frozen) return;
  st->frozen = true;
  if (st->n_pairs <= 0 || st->rx <= 0 || st->ry <= 0) {
    _dmd_free_stream_bufs (st);
    return;
  }

  st->dt = (st->n_dt > 0) ? (st->dt_sum/(double)st->n_dt) : 1.;
  int rx = st->rx, ry = st->ry;
  size_t N = st->N, Nd = st->delay.Nd;

  // Truncate Gx to its leading r POD directions
  double ** Gsym = (double **) matrix_new (rx, rx, sizeof (double));
  double ** Ux   = (double **) matrix_new (rx, rx, sizeof (double));
  double * evals = qmalloc (rx, double);
  for (int i = 0; i < rx; i++)
    for (int j = 0; j < rx; j++)
      Gsym[i][j] = 0.5*(st->Gx[i][j] + st->Gx[j][i]);
  modal_jacobi_sym (rx, Gsym, evals, Ux);

  int r_lim = min (st->rank, rx), r = 0;
  double tol = 1e-12*max (evals[0], 1e-30);
  while (r < r_lim && evals[r] > tol) r++;
  if (r == 0) {
    free (evals); matrix_free (Gsym); matrix_free (Ux);
    _dmd_free_stream_bufs (st);
    return;
  }

  // Project X basis onto top-r POD directions: Qxr = Ux_r^T Qx
  double * Qxr = qcalloc ((size_t)r*Nd, double);
  cblas_dgemm (CblasRowMajor, CblasTrans, CblasNoTrans,
               r, (int)Nd, rx, 1., Ux[0], rx, st->Qx, (int)Nd, 0., Qxr, (int)Nd);

  // Form AGp = A Ux_r Gx_r^{-1} and reduced Koopman matrix K = (Qxr Qy^T) AGp
  double ** AGp = (double **) matrix_new (ry, r, sizeof (double));
  cblas_dgemm (CblasRowMajor, CblasNoTrans, CblasNoTrans,
               ry, r, rx, 1., st->A[0], st->cap, Ux[0], rx, 0., AGp[0], r);
  for (int i = 0; i < ry; i++)
    for (int j = 0; j < r; j++)
      AGp[i][j] /= evals[j];

  double ** Cxy = (double **) matrix_new (r, ry, sizeof (double));
  double ** K   = (double **) matrix_new (r, r,  sizeof (double));
  cblas_dgemm (CblasRowMajor, CblasNoTrans, CblasTrans,
               r, ry, (int)Nd, 1., Qxr, (int)Nd, st->Qy, (int)Nd, 0., Cxy[0], ry);
  cblas_dgemm (CblasRowMajor, CblasNoTrans, CblasNoTrans,
               r, r, ry, 1., Cxy[0], ry, AGp[0], r, 0., K[0], r);
  matrix_free (Cxy);

  // Solve K W = W diag(mu), reconstruct Exact DMD modes, and fit initial amplitudes
  st->n_modes = r;
  st->mu_re  = qcalloc (r, double);
  st->mu_im  = qcalloc (r, double);
  st->sig    = qcalloc (r, double);
  st->freq   = qcalloc (r, double);
  st->amp_re = qcalloc (r, double);
  st->amp_im = qcalloc (r, double);
  st->phi_re = qcalloc ((size_t)r*N, double);
  st->phi_im = qcalloc ((size_t)r*N, double);

  // When delays > 1, fit amplitudes in delay space Nd and extract physical modes from block 0
  double * psi_re = (st->delay.delays > 1) ? qcalloc ((size_t)r*Nd, double) : st->phi_re;
  double * psi_im = (st->delay.delays > 1) ? qcalloc ((size_t)r*Nd, double) : st->phi_im;

  double ** wr_vec = (double **) matrix_new (r, r, sizeof (double));
  double ** wi_vec = (double **) matrix_new (r, r, sizeof (double));
  modal_eig_nonsym (r, K, st->mu_re, st->mu_im, wr_vec, wi_vec);
  _dmd_reconstruct_modes (st, r, ry, Qxr, AGp, wr_vec, wi_vec, psi_re, psi_im);
  _dmd_project_coeffs_vec (r, Nd, psi_re, psi_im, st->x0, st->amp_re, st->amp_im);

  if (st->delay.delays > 1) {
    dmd_delay_extract_modes (r, N, Nd, psi_re, psi_im,
                             st->phi_re, st->phi_im, st->amp_re, st->amp_im);
    free (psi_re);
    free (psi_im);
  }
  _dmd_sort_modes_by_amp (st);

  free (evals); free (Qxr);
  matrix_free (Gsym); matrix_free (Ux); matrix_free (AGp);
  matrix_free (K); matrix_free (wr_vec); matrix_free (wi_vec);
  _dmd_free_stream_bufs (st);
}

// Compute online least-squares projection error and autonomous linear forecast error
static void dmd_state_eval (const DmdState * st, double tval,
                            const double * frame,
                            double * cr_out, double * ci_out,
                            double * proj_err, double * fcst_err)
{
  int r = st->n_modes;
  size_t N = st->N;
  double * cr = cr_out ? cr_out : qcalloc (r, double);
  double * ci = ci_out ? ci_out : qcalloc (r, double);
  _dmd_project_coeffs (st, frame, cr, ci);

  double * recon = qcalloc (N, double);
  double * fcst  = qcalloc (N, double);
  double dt_el = tval - st->t0;

  for (int j = 0; j < r; j++) {
    const double * phr = st->phi_re + (size_t)j*N;
    const double * phi = st->phi_im + (size_t)j*N;
    double er = exp (st->sig[j]*dt_el);
    double ang = 2.*pi*st->freq[j]*dt_el;
    double fr = er*(st->amp_re[j]*cos (ang) - st->amp_im[j]*sin (ang));
    double fi = er*(st->amp_re[j]*sin (ang) + st->amp_im[j]*cos (ang));
    for (size_t i = 0; i < N; i++) {
      recon[i] += cr[j]*phr[i] - ci[j]*phi[i];
      fcst[i]  += fr*phr[i]    - fi*phi[i];
    }
  }

  double nx2 = 0., ep2 = 0., ef2 = 0.;
  for (size_t i = 0; i < N; i++) {
    nx2 += sq (frame[i]);
    ep2 += sq (frame[i] - recon[i]);
    ef2 += sq (frame[i] - fcst[i]);
  }
  double nx = sqrt (nx2);
  *proj_err = (nx > 0.) ? sqrt (ep2)/nx : 0.;
  *fcst_err = (nx > 0.) ? sqrt (ef2)/nx : 0.;

  if (!cr_out) free (cr);
  if (!ci_out) free (ci);
  free (recon); free (fcst);
}

#endif // DMD_CORE_H

/**

# References

~~~bib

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

@book{holmes2012,
  title={Turbulence, Coherent Structures, Dynamical Systems and Symmetry},
  author={Holmes, Philip and Lumley, John L. and Berkooz, Gahl and Rowley, Clarence W.},
  edition={2nd},
  year={2012},
  publisher={Cambridge University Press},
  doi={10.1017/CBO9780511919701}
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
