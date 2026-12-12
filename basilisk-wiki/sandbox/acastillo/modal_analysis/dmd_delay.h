/**
# Time-Delay (Hankel) Embedding Helpers for Streaming DMD

When a flow contains standing waves or multiple temporal harmonics that share
nearly identical spatial profiles (e.g. Floquet sidebands in Faraday waves),
instantaneous snapshots $\mathbf{x}_k \in \mathbb{R}^N$ lack enough spatial
independence for standard ($q = 1$) DMD to separate all frequencies.

Stacking $q$ consecutive snapshots into a delay-embedded state vector
$$
\mathbf{z}_k =
\begin{bmatrix}
\mathbf{x}_k \\ \mathbf{x}_{k+1} \\ \vdots \\ \mathbf{x}_{k+q-1}
\end{bmatrix} \in \mathbb{R}^{qN}
$$
lifts the dynamics into a block-Hankel space ([Arbabi & Mezić (2017)](#arbabi2017))
where distinct frequencies become mutually orthogonal in time even when their
spatial modes are collinear.

This header encapsulates the two operations needed by `dmd_core.h`:

1. **`DmdDelayWindow`** — a single $(q + 1)$-frame sliding window per reflection
   orbit member, so consecutive embedded pairs $(\mathbf{z}_k, \mathbf{z}_{k+1})$
   are simply overlapping views of the same buffer (zero extra copy):
   ```
   slot:  [  0  |  1  | ... | q-1 |  q  ]   (each slot has length N)
          |<------ x = z_k ------>|         offset 0, length q*N
                |<------ y = z_{k+1} ---->| offset N, length q*N
   ```
2. **`dmd_delay_extract_modes()`** — converts each delay-embedded mode
   $\boldsymbol{\psi}_j \in \mathbb{C}^{qN}$ back into a unit-norm physical
   spatial mode $\boldsymbol{\phi}_j \in \mathbb{C}^N$ and rescales its
   amplitude $b_j$ so that $\sum_j b_j \boldsymbol{\phi}_j = \mathbf{x}(t_0)$
   remains exact.
*/

#ifndef DMD_DELAY_H
#define DMD_DELAY_H

#include "modal_linalg.h"

typedef struct {
  int delays;      // number of stacked time steps q >= 1
  size_t N;        // physical snapshot length (nfields * nx * ny * nz)
  size_t Nd;       // embedded state length q * N
  size_t stride;   // per-orbit window length (q + 1) * N
  int orbit_size;  // number of reflection orbit members (1, 2, 4, or 8)
  int fill;        // frames currently stored in each window (0 .. q + 1)
  double * buf;    // contiguous storage: orbit_size * (q + 1) * N doubles
} DmdDelayWindow;

// Initialize a (q + 1)-slot sliding window for a single orbit member
static void dmd_delay_init (DmdDelayWindow * w, size_t N, int delays)
{
  w->delays = max (delays, 1);
  w->N = N;
  w->Nd = (size_t)w->delays*N;
  w->stride = (size_t)(w->delays + 1)*N;
  w->orbit_size = 1;
  w->fill = 0;
  w->buf = qmalloc (w->stride, double);
}

// Grow the window buffer when a reflection symmetry doubles orbit_size
static void dmd_delay_resize_orbit (DmdDelayWindow * w, int orbit_size)
{
  w->orbit_size = orbit_size;
  free (w->buf);
  w->buf = qmalloc ((size_t)orbit_size*w->stride, double);
}

static void dmd_delay_free (DmdDelayWindow * w)
{
  free (w->buf);
  w->buf = NULL;
  w->fill = 0;
}

/**
### *dmd_delay_push()*: Advance the Sliding Window by One Frame

Each call appends `cur_orbit` (containing `orbit_size` frames of length `N`) to
the right end of every orbit member's $(q + 1)$-slot window:

- While `fill < q`, we are still filling the first embedded state $\mathbf{z}_0$.
  As soon as `fill` reaches `q`, orbit 0's first $q$ slots are saved to `z0`
  (used at freeze time to fit initial modal amplitudes in well-conditioned
  delay space).
- When `fill == q`, appending the $(q + 1)$-th frame completes the very first
  pair $(\mathbf{z}_0, \mathbf{z}_1)$ and increments `fill` to `q + 1`.
- Thereafter (`fill == q + 1`), we shift slots `[1..q]` left by one frame and
  write the incoming frame into slot `q`.

Returns `true` whenever a valid pair $(\mathbf{z}_k, \mathbf{z}_{k+1})$ is ready.
*/
static bool dmd_delay_push (DmdDelayWindow * w, const double * cur_orbit,
                            double * z0)
{
  size_t N = w->N, Nd = w->Nd, stride = w->stride;

  if (w->fill < w->delays) {
    // Warm-up: fill slots 0 .. q-1 to assemble the initial embedded state z0
    for (int j = 0; j < w->orbit_size; j++)
      memcpy (w->buf + (size_t)j*stride + (size_t)w->fill*N,
              cur_orbit + (size_t)j*N, N*sizeof (double));
    w->fill++;
    if (w->fill == w->delays)
      memcpy (z0, w->buf, Nd*sizeof (double));
    return false;
  }

  if (w->fill == w->delays) {
    // First complete pair: write slot q so slots [0..q-1] = z0 and [1..q] = z1
    for (int j = 0; j < w->orbit_size; j++)
      memcpy (w->buf + (size_t)j*stride + Nd,
              cur_orbit + (size_t)j*N, N*sizeof (double));
    w->fill++;
    return true;
  }

  // Steady streaming: shift [1..q] -> [0..q-1] and append new frame at slot q
  for (int j = 0; j < w->orbit_size; j++) {
    double * win = w->buf + (size_t)j*stride;
    memmove (win, win + N, Nd*sizeof (double));
    memcpy (win + Nd, cur_orbit + (size_t)j*N, N*sizeof (double));
  }
  return true;
}

// Return pointers to the overlapping (x = z_k, y = z_{k+1}) views for orbit j
static inline void dmd_delay_pair (const DmdDelayWindow * w, int j,
                                   const double ** x, const double ** y)
{
  const double * win = w->buf + (size_t)j*w->stride;
  *x = win;
  *y = win + w->N;
}

/**
### *dmd_delay_extract_modes()*: Recover Physical Modes from Embedded Modes

Each Exact DMD mode in delay space has the Kronecker structure
$\boldsymbol{\psi}_j = [1,\, \mu_j,\, \dots,\, \mu_j^{q-1}]^\top \otimes
\boldsymbol{\phi}_j$ (normalized to $\|\boldsymbol{\psi}_j\|_2 = 1$).
Because $\mathbf{z}_0 = \sum_j b_j^{\text{emb}}\,\boldsymbol{\psi}_j$, the
first $N$ entries of $\boldsymbol{\psi}_j$ give the physical spatial mode at
$t = t_0$:
$$
\boldsymbol{\phi}_j = \frac{\boldsymbol{\psi}_j[0:N]}{\|\boldsymbol{\psi}_j[0:N]\|_2},
\qquad
b_j = \|\boldsymbol{\psi}_j[0:N]\|_2 \, b_j^{\text{emb}},
$$
preserving unit-norm physical modes ($\|\boldsymbol{\phi}_j\|_2 = 1$) and exact
reconstruction $b_j \boldsymbol{\phi}_j = b_j^{\text{emb}} \boldsymbol{\psi}_j[0:N]$.
*/
static void dmd_delay_extract_modes (int r, size_t N, size_t Nd,
                                     const double * psi_re,
                                     const double * psi_im,
                                     double * phi_re, double * phi_im,
                                     double * amp_re, double * amp_im)
{
  for (int j = 0; j < r; j++) {
    const double * pr0 = psi_re + (size_t)j*Nd;
    const double * pi0 = psi_im + (size_t)j*Nd;
    double * phr = phi_re + (size_t)j*N;
    double * phi = phi_im + (size_t)j*N;
    double bn = hypot (cblas_dnrm2 ((int)N, pr0, 1),
                       cblas_dnrm2 ((int)N, pi0, 1));
    if (bn > 0.) {
      for (size_t i = 0; i < N; i++) {
        phr[i] = pr0[i]/bn;
        phi[i] = pi0[i]/bn;
      }
      amp_re[j] *= bn;
      amp_im[j] *= bn;
    }
  }
}

#endif // DMD_DELAY_H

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

~~~
*/
