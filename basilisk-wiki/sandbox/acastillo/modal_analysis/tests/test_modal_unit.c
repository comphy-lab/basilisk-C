/**
# Unit Test for `modal_analysis/` (Streaming POD, Streaming DMD & Python Pipe)

Verifies in a single Basilisk test (with default `-dimensions=dims`):

1. Coexistence of `pod.h`, `dmd.h`, and `modal_pipe.h` in one translation unit.
2. Pure-C `output_pod()` (`reflect = "y"`, `.pod` checkpoint save/load,
   `_spectrum.asc`, `_coeffs.asc`, `.vti`).
3. Pure-C `output_dmd()` (`reflect = "y"`, `.dmd` checkpoint save/load,
   exact harmonic frequencies, `_spectrum.asc`, `_coeffs.asc`, `.vti`).
4. Generic `output_pipe()` streaming `BSKMODL1` frames to `python/pod_worker.py`
   and `python/dmd_worker.py` (NumPy-only default backends).
*/

#include "grid/multigrid.h"
#include "acastillo/modal_analysis/pod.h"
#include "acastillo/modal_analysis/dmd.h"
#include "acastillo/modal_analysis/modal_pipe.h"

vector u[];

static void set_synthetic_field (double time_val)
{
  double w1 = 2.*pi*0.25;
  double w2 = 2.*pi*0.50;
  foreach() {
    double xn = (x - X0)/L0;
    double yn = y/L0;
    double px = sin (pi*xn);
    double cy = cos (pi*yn), sy = sin (2.*pi*yn);
    // Even-in-y mean + odd-in-y fundamental w1 + even-in-y 2nd harmonic w2
    u.x[] = 1.0*px*cy
          + 0.4*px*sy*cos (w1*time_val)
          + 0.15*sin (2.*pi*xn)*cy*cos (w2*time_val);
    u.y[] = 0.4*cos (pi*xn)*cy*sin (w1*time_val)
          + 0.15*cos (2.*pi*xn)*sy*sin (w2*time_val);
  }
}

int main()
{
  L0 = 1. [1];
  origin (-0.5, -0.5);
  init_grid (16);

  coord box[2] = {{-0.5, -0.5}, {0.5, 0.5}};
  double dt_s = 0.1;

  // Phase 1: Fit on 40 uniform-dt snapshots
  for (int k = 0; k < 40; k++) {
    t = k*dt_s;
    iter = k;
    set_synthetic_field (t);
    output_pod ({u.x, u.y}, file = "unit_pod", box = box, n = {16, 16},
                n_components = 4, batch_size = 10, reflect = "y");
    output_dmd ({u.x, u.y}, file = "unit_dmd", box = box, n = {16, 16},
                rank = 5, reflect = "y");
    output_dmd ({u.x, u.y}, file = "unit_dmd_delay", box = box, n = {16, 16},
                rank = 5, reflect = "y", vti = false, delays = 8);
    output_pipe ({u.x, u.y}, file = "pipe_pod.npz",
                 worker = "../../python/pod_worker.py",
                 opt = "-k 4 -b 10 --vti",
                 box = box, n = {16, 16}, reflect = "y");
    output_pipe ({u.x, u.y}, file = "pipe_dmd.npz",
                 worker = "../../python/dmd_worker.py",
                 opt = "-r 5 --vti",
                 box = box, n = {16, 16}, reflect = "y");
  }

  // Phase 2: Freeze & project / forecast on 10 held-out snapshots
  for (int k = 40; k < 50; k++) {
    t = k*dt_s;
    iter = k;
    set_synthetic_field (t);
    output_pod ({u.x, u.y}, file = "unit_pod", box = box, n = {16, 16},
                n_components = 4, project = true);
    output_dmd ({u.x, u.y}, file = "unit_dmd", box = box, n = {16, 16},
                rank = 5, project = true);
    output_dmd ({u.x, u.y}, file = "unit_dmd_delay", box = box, n = {16, 16},
                rank = 5, project = true, vti = false, delays = 8);
    output_pipe ({u.x, u.y}, file = "pipe_pod.npz",
                 worker = "../../python/pod_worker.py",
                 box = box, n = {16, 16}, project = true);
    output_pipe ({u.x, u.y}, file = "pipe_dmd.npz",
                 worker = "../../python/dmd_worker.py",
                 box = box, n = {16, 16}, project = true);
  }

  pod_close ("unit_pod");
  dmd_close ("unit_dmd");
  dmd_close ("unit_dmd_delay");
  pipe_close ("pipe_pod.npz");
  pipe_close ("pipe_dmd.npz");

  // Phase 3: Verify checkpoint reload round-trip (.pod and .dmd)
  t = 4.0;
  iter = 40;
  set_synthetic_field (t);
  output_pod ({u.x, u.y}, file = "unit_pod_reload", box = box, n = {16, 16},
              n_components = 4, project = true, load = "unit_pod.pod");
  output_dmd ({u.x, u.y}, file = "unit_dmd_reload", box = box, n = {16, 16},
              rank = 5, project = true, load = "unit_dmd.dmd");
  pod_close ("unit_pod_reload");
  dmd_close ("unit_dmd_reload");

  fprintf (stdout, "test_modal_unit: DONE\n");
  return 0;
}
