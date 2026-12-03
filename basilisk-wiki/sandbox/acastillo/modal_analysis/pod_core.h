/**
# Streaming POD Core

Suppose we have already processed an initial subset of $n$ snapshots, stored as
columns of $A = [\mathbf{x}_1, \dots, \mathbf{x}_n] \in \mathbb{R}^{N \times n}$
with sample mean $\bar{\mathbf{x}}_A$ and rank-$k$ thin SVD of the centered
snapshots:
$$
A - \bar{\mathbf{x}}_A = U \Sigma V^\top,
$$
where the columns of $U \in \mathbb{R}^{N \times k}$ are the orthonormal spatial
POD modes. When a new mini-batch $B \in \mathbb{R}^{N \times m}$ arrives, we
update $(\bar{\mathbf{x}}, U, \Sigma)$ for the concatenation $C = [A\;\;B]$
without storing $A$ or $V$ using the algorithm of [Ross et al.
(2008)](#ross2008) (building on [Brand (2002)](#brand2002) and [Chan et al.
(1979)](#chan1979)). The implementation closely follows `scikit-learn`'s
`IncrementalPCA` ([Pedregosa et al. (2011)](#pedregosa2011)), ported to
self-contained C99 with zero external dependencies.

*/

#ifndef POD_CORE_H
#define POD_CORE_H

#include "modal_linalg.h"
#include "modal_sample.h"

typedef struct {
  // Output metadata and Cartesian grid geometry
  char * file;
  char * prefix;
  int ndim, nx, ny, nz, nfields;
  size_t N;
  coord box[2];
  char ** field_names;

  // Algorithm parameters and fit/freeze state
  int k_target, k_cur, batch_size;
  bool frozen;

  // Optional reflection symmetries (axes and per-field parity signs)
  int n_reflect;
  int refl_axis[3];
  double * refl_signs[3];

  // Running mean, singular values S[k], and orthonormal spatial modes V[k x N]
  int64_t n_seen;
  double total_ss;
  double * mean;
  double * V;
  double * S;

  // Mini-batch snapshot buffer B[b_cap x N] and streaming _coeffs.asc handle
  double * B;
  int n_buf, b_cap;
  bool write_vti;
  FILE * coeffs_fp;
} PodState;

static char * _pod_strip_ext (const char * path)
{
  size_t len = strlen (path);
  const char * exts[4] = {".pod", ".ipca", ".vti", ".npz"};
  for (int i = 0; i < 4; i++) {
    size_t el = strlen (exts[i]);
    if (len > el && !strcmp (path + len - el, exts[i])) {
      char * out = qmalloc (len - el + 1, char);
      memcpy (out, path, len - el);
      out[len - el] = '\0';
      return out;
    }
  }
  return strdup (path);
}

static PodState * pod_state_create (const char * file,
                                    int ndim, int nx, int ny, int nz,
                                    int nfields, const char * const * names,
                                    coord box[2],
                                    int n_components, int batch_size)
{
  PodState * st = qcalloc (1, PodState);
  st->write_vti = true;
  st->file   = strdup (file);
  st->prefix = _pod_strip_ext (file);
  st->ndim = ndim;
  st->nx = nx; st->ny = ny; st->nz = nz;
  st->nfields = nfields;
  st->N = (size_t)nfields*(size_t)nx*(size_t)ny*(size_t)nz;
  st->box[0] = box[0];
  st->box[1] = box[1];

  st->field_names = qcalloc (nfields, char *);
  for (int f = 0; f < nfields; f++)
    st->field_names[f] = strdup ((names && names[f] && names[f][0]) ? names[f] : "s");

  st->k_target   = max (n_components, 1);
  st->batch_size = batch_size > 0 ? batch_size : st->k_target;

  st->mean  = qcalloc (st->N, double);
  st->V     = qcalloc ((size_t)st->k_target*st->N, double);
  st->S     = qcalloc (st->k_target, double);
  st->b_cap = max (st->batch_size, st->k_target) + 10;
  st->B     = qcalloc ((size_t)st->b_cap*st->N, double);
  return st;
}

static void pod_state_add_reflect (PodState * st, int axis, const double * signs)
{
  if (st->n_reflect >= 3 || axis < 0 || axis > 2)
    return;
  int idx = st->n_reflect++;
  st->refl_axis[idx] = axis;
  st->refl_signs[idx] = qmalloc (st->nfields, double);
  memcpy (st->refl_signs[idx], signs, (size_t)st->nfields*sizeof (double));
}

static void pod_state_free (PodState * st)
{
  if (!st)
    return;
  if (st->coeffs_fp)
    fclose (st->coeffs_fp);
  for (int f = 0; f < st->nfields; f++)
    free (st->field_names[f]);
  for (int r = 0; r < st->n_reflect; r++)
    free (st->refl_signs[r]);
  free (st->field_names);
  free (st->file); free (st->prefix);
  free (st->mean); free (st->V); free (st->S); free (st->B);
  free (st);
}

/**
Deterministic sign convention (matches `sklearn`'s `svd_flip`): the
largest-magnitude entry of each spatial mode $V_j$ is positive. */

static void _pod_svd_flip (PodState * st)
{
  size_t N = st->N;
  for (int j = 0; j < st->k_cur; j++) {
    double * row = st->V + (size_t)j*N;
    size_t best = 0;
    double bval = fabs (row[0]);
    for (size_t i = 1; i < N; i++)
      if (fabs (row[i]) > bval) { bval = fabs (row[i]); best = i; }
    if (row[best] < 0.)
      for (size_t i = 0; i < N; i++)
        row[i] = -row[i];
  }
}

/**
### Mean Update & Scatter Correction ([Chan et al. (1979)](#chan1979); [Ross et al. (2008)](#ross2008), Lemma 1)

Given a new mini-batch $B \in \mathbb{R}^{N \times m}$ with mean
$\bar{\mathbf{x}}_B$, the combined mean is
$$
\bar{\mathbf{x}}_C = \frac{n}{n + m}\,\bar{\mathbf{x}}_A
                   + \frac{m}{n + m}\,\bar{\mathbf{x}}_B,
$$
and augmenting the centered batch with one rank-1 mean-shift column,
$$
\hat{B} =
\begin{bmatrix}
  B - \bar{\mathbf{x}}_B &
  \sqrt{\dfrac{nm}{n + m}}\,(\bar{\mathbf{x}}_B - \bar{\mathbf{x}}_A)
\end{bmatrix}
\in \mathbb{R}^{N \times (m + 1)},
$$
yields the exact combined scatter matrix
$(C - \bar{\mathbf{x}}_C)(C - \bar{\mathbf{x}}_C)^\top =
 (A - \bar{\mathbf{x}}_A)(A - \bar{\mathbf{x}}_A)^\top + \hat{B}\hat{B}^\top$.
*/

static int _pod_center_batch (PodState * st, int b)
{
  size_t N = st->N;

  // Compute mini-batch mean mu_B
  double * mu_b = qcalloc (N, double);
  for (int i = 0; i < b; i++) {
    const double * row = st->B + (size_t)i*N;
    for (size_t l = 0; l < N; l++)
      mu_b[l] += row[l];
  }
  for (size_t l = 0; l < N; l++)
    mu_b[l] /= (double)b;

  // Subtract mu_B from each row in-place and accumulate batch sum-of-squares
  double ss_b = 0.;
  for (int i = 0; i < b; i++) {
    double * row = st->B + (size_t)i*N;
    for (size_t l = 0; l < N; l++) {
      row[l] -= mu_b[l];
      ss_b += sq (row[l]);
    }
  }

  // Merge with previous mean via Chan's formula and append rank-1 shift row
  int nb = b;
  if (st->n_seen > 0) {
    double m = (double)st->n_seen, scale = sqrt (m*(double)b/(m + (double)b));
    double * shift = st->B + (size_t)b*N, ss_shift = 0.;
    for (size_t l = 0; l < N; l++) {
      shift[l] = scale*(mu_b[l] - st->mean[l]);
      ss_shift += sq (shift[l]);
      st->mean[l] = (m*st->mean[l] + (double)b*mu_b[l])/(m + (double)b);
    }
    st->total_ss += ss_b + ss_shift;
    nb = b + 1;
  }
  else {
    memcpy (st->mean, mu_b, N*sizeof (double));
    st->total_ss = ss_b;
  }
  st->n_seen += b;
  free (mu_b);
  return nb;
}

/**
### QR Block Core Update ([Ross et al. (2008)](#ross2008), Eq. 1)

Let $\tilde{B} = \operatorname{orth}(\hat{B} - U U^\top \hat{B})$ be the
orthonormal component of $\hat{B}$ orthogonal to $U$ (computed in-place via
2-pass Modified Gram–Schmidt). Then the augmented snapshots factor as:
$$
\begin{bmatrix} A - \bar{\mathbf{x}}_A & \hat{B} \end{bmatrix}
=
\begin{bmatrix} U & \tilde{B} \end{bmatrix}
\underbrace{
\begin{bmatrix}
  \Sigma & U^\top \hat{B} \\
  0      & \tilde{B}^\top \hat{B}
\end{bmatrix}}_{R}
\begin{bmatrix}
  V^\top & 0 \\
  0      & I
\end{bmatrix}.
$$
Computing the tiny SVD $R = \tilde{U}\tilde{\Sigma}\tilde{V}^\top$ (via
one-sided Jacobi SVD on `K = R^T`) gives
$$
\begin{bmatrix} A - \bar{\mathbf{x}}_A & \hat{B} \end{bmatrix}
=
\left(\begin{bmatrix} U & \tilde{B} \end{bmatrix}\tilde{U}\right)
\tilde{\Sigma}
\left(\tilde{V}^\top
\begin{bmatrix}
  V^\top & 0 \\
  0      & I
\end{bmatrix}\right).
$$
Because $\begin{bmatrix} V^\top & 0 \\ 0 & I \end{bmatrix}$ is already
orthogonal, $V$ drops out: the updated spatial modes and singular values are
simply $U' = \begin{bmatrix} U & \tilde{B} \end{bmatrix}\tilde{U}$ and
$\Sigma' = \tilde{\Sigma}$ (truncated to the leading $k$ modes).
*/

static int _pod_mgs (PodState * st, int nb, double ** P, double ** R)
{
  size_t N = st->N;
  int k0 = st->k_cur, r = 0;
  double tol = 1e-13*sqrt (st->total_ss + 1e-300);

  for (int i = 0; i < nb; i++) {
    double * row = st->B + (size_t)i*N;
    for (int pass = 0; pass < 2; pass++) {
      for (int j = 0; j < k0; j++) {
        double c = cblas_ddot ((int)N, st->V + (size_t)j*N, 1, row, 1);
        P[i][j] += c;
        cblas_daxpy ((int)N, -c, st->V + (size_t)j*N, 1, row, 1);
      }
      for (int j = 0; j < r; j++) {
        double c = cblas_ddot ((int)N, st->B + (size_t)j*N, 1, row, 1);
        R[i][j] += c;
        cblas_daxpy ((int)N, -c, st->B + (size_t)j*N, 1, row, 1);
      }
    }
    double nrm = cblas_dnrm2 ((int)N, row, 1);
    if (nrm > tol) {
      R[i][r] = nrm;
      double inv = 1./nrm, * dst = st->B + (size_t)r*N;
      for (size_t l = 0; l < N; l++)
        dst[l] = row[l]*inv;
      r++;
    }
  }
  return r;
}

static void _pod_fit_qr (PodState * st, int nb)
{
  size_t N = st->N;
  int k0 = st->k_cur, nrows = k0 + nb;
  double ** P = k0 > 0 ? (double **) matrix_new (nb, k0, sizeof (double)) : NULL;
  double ** R = (double **) matrix_new (nb, nb, sizeof (double));
  if (P) memset (P[0], 0, (size_t)nb*(size_t)k0*sizeof (double));
  memset (R[0], 0, (size_t)nb*(size_t)nb*sizeof (double));

  // Build the small block core matrix K = [Sigma_A, 0; P, R] and run Jacobi SVD
  int r = _pod_mgs (st, nb, P, R);
  int ncols = k0 + r;
  if (ncols > 0) {
    double ** K = (double **) matrix_new (nrows, ncols, sizeof (double));
    double ** W = (double **) matrix_new (ncols, ncols, sizeof (double));
    double * S_new = qcalloc (ncols, double);
    memset (K[0], 0, (size_t)nrows*(size_t)ncols*sizeof (double));

    for (int j = 0; j < k0; j++) K[j][j] = st->S[j];
    for (int i = 0; i < nb; i++) {
      for (int j = 0; j < k0; j++) K[k0 + i][j] = P[i][j];
      for (int j = 0; j < r;  j++) K[k0 + i][k0 + j] = R[i][j];
    }
    modal_jacobi_svd (nrows, ncols, K, S_new, W);

    // Rotate [V_A; Q] by right singular vectors W and truncate to top k_target
    int k_new = min (ncols, st->k_target);
    double * V_new = qcalloc ((size_t)st->k_target*N, double);
    if (k0 > 0)
      cblas_dgemm (CblasRowMajor, CblasTrans, CblasNoTrans,
                   k_new, (int)N, k0, 1., W[0], ncols, st->V, (int)N,
                   0., V_new, (int)N);
    if (r > 0)
      cblas_dgemm (CblasRowMajor, CblasTrans, CblasNoTrans,
                   k_new, (int)N, r, 1., W[k0], ncols, st->B, (int)N,
                   k0 > 0 ? 1. : 0., V_new, (int)N);
    for (int j = 0; j < k_new; j++)
      st->S[j] = S_new[j];
    free (st->V); st->V = V_new; st->k_cur = k_new;
    matrix_free (K); matrix_free (W); free (S_new);
  }
  if (P) matrix_free (P);
  matrix_free (R);
}

/**
### Public Fit, Flush & Online Projection Entry Points
*/

// Flush buffered snapshots: center batch, update (V, S), and normalize mode signs
static void pod_state_flush (PodState * st)
{
  int b = st->n_buf;
  if (b <= 0)
    return;
  st->n_buf = 0;
  int nb = _pod_center_batch (st, b);
  _pod_fit_qr (st, nb);
  _pod_svd_flip (st);
}

/**
### Reflection-Symmetry Augmentation (`reflect`)

When the flow geometry and governing equations are invariant under a discrete
reflection $\mathcal{R}$ (for example $y \mapsto -y$ across a cylinder wake
centerline, where $u_x \mapsto +u_x$ is even and $u_y \mapsto -u_y$ is odd),
every snapshot $\mathbf{x}$ has an equally valid reflected partner
$\mathcal{R}\mathbf{x}$ ([Sirovich (1987)](#sirovich1987);
[Holmes et al. (2012)](#holmes2012)).

Appending the full reflection orbit ($2^{n_{\text{reflect}}}$ copies) to each
training mini-batch both enlarges the ensemble and guarantees that the sample
covariance commutes with $\mathcal{R}$ ($\mathcal{R} C = C \mathcal{R}$). As a
result, the mean field is strictly symmetric and every non-degenerate POD mode
is purely even or purely odd to machine precision. Augmentation is applied only
during fitting; online projection (`project = true`) uses the unreflected
snapshot.
*/

// Buffer one snapshot (plus its reflection orbit) and flush when full
static void pod_state_fit (PodState * st, const double * frame)
{
  size_t N = st->N;
  int ncopies = 1 << st->n_reflect;
  if (st->n_buf + ncopies + 1 > st->b_cap) {
    st->b_cap = st->n_buf + ncopies + 8;
    qrealloc (st->B, (size_t)st->b_cap*N, double);
  }

  // Copy frame and expand any registered reflection symmetries in-place
  int base = st->n_buf, cur = 1;
  memcpy (st->B + (size_t)base*N, frame, N*sizeof (double));
  for (int r = 0; r < st->n_reflect; r++) {
    for (int c = 0; c < cur; c++)
      modal_reflect_frame (st->B + (size_t)(base + c)*N,
                           st->B + (size_t)(base + cur + c)*N,
                           st->nfields, st->nx, st->ny, st->nz,
                           st->refl_axis[r], st->refl_signs[r]);
    cur *= 2;
  }
  st->n_buf += cur;

  // Wait until at least k_target snapshots are available on the first batch
  int thresh = (st->n_seen == 0) ? max (st->batch_size, st->k_target) : st->batch_size;
  if (st->n_buf >= thresh)
    pod_state_flush (st);
}

/**
Projects `frame` onto the frozen basis: $a = V (x - \boldsymbol{\mu})$,
returning the relative $L_2$ residual
$\|x - (\boldsymbol{\mu} + V^\top a)\|_2 / \|x - \boldsymbol{\mu}\|_2$. */

static double pod_state_project (const PodState * st, const double * frame, double * a)
{
  size_t N = st->N;
  double * diff = qmalloc (N, double);
  for (size_t i = 0; i < N; i++)
    diff[i] = frame[i] - st->mean[i];
  double norm_d = cblas_dnrm2 ((int)N, diff, 1);

  for (int j = 0; j < st->k_cur; j++)
    a[j] = cblas_ddot ((int)N, st->V + (size_t)j*N, 1, diff, 1);
  for (int j = 0; j < st->k_cur; j++)
    cblas_daxpy ((int)N, -a[j], st->V + (size_t)j*N, 1, diff, 1);
  double rel_e = (norm_d > 0.) ? cblas_dnrm2 ((int)N, diff, 1)/norm_d : 0.;
  free (diff);
  return rel_e;
}

#endif // POD_CORE_H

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

@techreport{chan1979,
  title={Updating formulae and a pairwise algorithm for computing sample variances},
  author={Chan, Tony F. and Golub, Gene H. and LeVeque, Randall J.},
  institution={Stanford University, Department of Computer Science},
  number={STAN-CS-79-773},
  year={1979}
}

@book{holmes2012,
  title={Turbulence, Coherent Structures, Dynamical Systems and Symmetry},
  author={Holmes, Philip and Lumley, John L. and Berkooz, Gahl and Rowley, Clarence W.},
  edition={2nd},
  year={2012},
  publisher={Cambridge University Press},
  doi={10.1017/CBO9780511919701}
}

@article{pedregosa2011,
  title={Scikit-learn: Machine learning in Python},
  author={Pedregosa, Fabian and Varoquaux, Ga{\"e}l and Gramfort, Alexandre and Michel, Vincent and Thirion, Bertrand and Grisel, Olivier and Blondel, Mathieu and Prettenhofer, Peter and Weiss, Ron and Dubourg, Vincent and Vanderplas, Jake and Passos, Alexandre and Cournapeau, David and Brucher, Matthieu and Perrot, Matthieu and Duchesnay, {\'E}douard},
  journal={Journal of Machine Learning Research},
  volume={12},
  pages={2825--2830},
  year={2011}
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

@article{sirovich1987,
  title={Turbulence and the dynamics of coherent structures. Part I: Coherent structures},
  author={Sirovich, Lawrence},
  journal={Quarterly of Applied Mathematics},
  volume={45},
  number={3},
  pages={561--571},
  year={1987},
  doi={10.1090/qam/910462}
}

~~~
*/
