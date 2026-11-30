/**
# Streaming Python Pipe

Streams sampled Basilisk fields directly from memory into a persistent Python
worker process via `popen()` on rank 0 — avoiding intermediate disk files while
letting you run arbitrary NumPy / Matplotlib (or `scikit-learn` / `pydmd`)
post-processing online as the simulation advances.

Each output filename (e.g. `"pod_vel.npz"`) keeps its own cached pipe open
across timesteps and closes it automatically at solver exit (or earlier via
`pipe_close()`).

Binary wire protocol (`BSKMODL1`, native byte order, no struct padding):

- **Header (sent once):** `8s` magic (`"BSKMODL1"`), `6i`
  (`ndim, nx, ny, nz, nfields, dtype_bytes = 8`), `6d`
  (`box_min[3], box_max[3]`), `1i` (`names_len`), followed by `names_len`
  NUL-separated UTF-8 field names.
- **Per frame:** `1d` (`t`), `2i` (`iter, flags: 0 = fit, 1 = project`),
  followed by `nfields*nx*ny*nz` `Float64` values.
*/

#ifndef MODAL_PIPE_H
#define MODAL_PIPE_H

#include "modal_sample.h"

// Table of open popen() pipes on rank 0, keyed by output filename
static struct {
  char ** keys;
  FILE ** fp;
  int n;
} _modal_pipe_reg = {NULL, NULL, 0};

// Called automatically at solver exit to close all remaining pipes cleanly
static void _modal_pipe_cleanup (void)
{
  if (pid() == 0) {
    for (int i = 0; i < _modal_pipe_reg.n; i++) {
      if (_modal_pipe_reg.fp[i])
        pclose (_modal_pipe_reg.fp[i]);
      free (_modal_pipe_reg.keys[i]);
    }
  }
  free (_modal_pipe_reg.keys);
  free (_modal_pipe_reg.fp);
  _modal_pipe_reg.keys = NULL;
  _modal_pipe_reg.fp = NULL;
  _modal_pipe_reg.n = 0;
}

// Return an existing pipe for `key`, or launch `cmd` and register it on first use
static FILE * _modal_pipe_open (const char * key, const char * cmd, bool * is_new)
{
  assert (pid() == 0);
  for (int i = 0; i < _modal_pipe_reg.n; i++)
    if (!strcmp (_modal_pipe_reg.keys[i], key)) {
      if (is_new) *is_new = false;
      return _modal_pipe_reg.fp[i];
    }

  static bool registered = false;
  if (!registered) {
    free_solver_func_add (_modal_pipe_cleanup);
    registered = true;
  }

  FILE * fp = popen (cmd, "w");
  if (!fp) {
    fprintf (ferr, "output_pipe: error: failed to launch '%s'\n", cmd);
    exit (1);
  }

  _modal_pipe_reg.n++;
  qrealloc (_modal_pipe_reg.keys, _modal_pipe_reg.n, char *);
  qrealloc (_modal_pipe_reg.fp, _modal_pipe_reg.n, FILE *);
  _modal_pipe_reg.keys[_modal_pipe_reg.n - 1] = strdup (key);
  _modal_pipe_reg.fp[_modal_pipe_reg.n - 1] = fp;
  if (is_new) *is_new = true;
  return fp;
}

// Explicitly close a single worker pipe before the end of the simulation
void pipe_close (const char * key)
{
  if (pid() != 0 || !key)
    return;
  for (int i = 0; i < _modal_pipe_reg.n; i++)
    if (!strcmp (_modal_pipe_reg.keys[i], key)) {
      if (_modal_pipe_reg.fp[i]) {
        pclose (_modal_pipe_reg.fp[i]);
        _modal_pipe_reg.fp[i] = NULL;
      }
      return;
    }
}

// Send the one-time BSKMODL1 stream header describing grid geometry and field names
static void _modal_pipe_write_header (FILE * fp, scalar * list,
                                      int nx, int ny, int nz, coord b[2])
{
  int nfields = list_len (list);
  size_t names_len = 0;
  for (scalar s in list)
    names_len += (s.name ? strlen (s.name) : 1) + 1;
  char * names = qmalloc (names_len, char);
  size_t pos = 0;
  for (scalar s in list) {
    const char * nm = s.name ? s.name : "s";
    size_t l = strlen (nm) + 1;
    memcpy (names + pos, nm, l);
    pos += l;
  }

  const char magic[8] = {'B','S','K','M','O','D','L','1'};
  int32_t ihdr[6] = { dimension, nx, ny, nz, nfields, (int32_t)sizeof (double) };
  double dhdr[6] = { b[0].x, b[0].y, b[0].z, b[1].x, b[1].y, b[1].z };
  int32_t nlen32 = (int32_t)names_len;
  fwrite (magic, 1, 8, fp);
  fwrite (ihdr, sizeof (int32_t), 6, fp);
  fwrite (dhdr, sizeof (double), 6, fp);
  fwrite (&nlen32, sizeof (int32_t), 1, fp);
  fwrite (names, 1, names_len, fp);
  fflush (fp);
  free (names);
}

/**
### *output_pipe()*: Stream a Snapshot Frame to a Persistent Python Worker

* `list`: Basilisk `scalar *` fields to sample.
* `file`: output path passed to the worker via `-o <file>` (also the pipe key).
* `worker`: path to the worker script (or set `BASILISK_MODAL_WORKER`).
* `python`: Python interpreter (defaults to `BASILISK_MODAL_PYTHON` or `"python3"`).
* `opt`: extra CLI arguments forwarded to the worker (e.g. `"-k 8 -b 25 --plot"`).
* `box`, `n`, `linear`, `mask`: Cartesian sampling region, resolution, interpolation, mask.
* `project`: sets frame flag bit 0 (`0 = fit`, `1 = project`).
* `reflect`: fit-only reflection axes (e.g. `"y"`, `"xy"`); emits `--reflect <ax>:<signs>`.
*/
trace
void output_pipe (scalar * list,
                  const char * file,
                  const char * worker = NULL,
                  const char * python = NULL,
                  const char * opt = NULL,
                  coord box[2] = {{0, 0, 0}, {0, 0, 0}},
                  coord n = {0, 0, 0},
                  bool linear = false,
                  bool project = false,
                  const char * reflect = NULL,
                  scalar mask = {-1})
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
    // Build worker command line (interpreter, script, output, reflection flags, extras)
    const char * py = python ? python : getenv ("BASILISK_MODAL_PYTHON");
    if (!py || !py[0]) py = "python3";
    const char * wk = worker ? worker : getenv ("BASILISK_MODAL_WORKER");
    if (!wk || !wk[0]) wk = "../python/pod_worker.py";

    size_t rlen = reflect ? strlen (reflect) : 0;
    size_t cmd_len = strlen (py) + strlen (wk) + strlen (file) +
      (opt ? strlen (opt) : 0) + rlen*(16 + 2*(size_t)nfields) + 128;
    char * cmd = qmalloc (cmd_len, char);
    size_t pos = (size_t)snprintf (cmd, cmd_len, "%s %s -o %s", py, wk, file);
    if (reflect && reflect[0]) {
      for (const char * rp = reflect; *rp; rp++) {
        int ax = (*rp == 'x') ? 0 : (*rp == 'y') ? 1 : (*rp == 'z') ? 2 : -1;
        if (ax >= 0 && ax < dimension) {
          pos += (size_t)snprintf (cmd + pos, cmd_len - pos, " --reflect %c:", *rp);
          int fi = 0;
          for (scalar s in list) {
            if (fi++ > 0)
              cmd[pos++] = ',';
            cmd[pos++] = (modal_field_parity (s, ax) < 0.) ? '-' : '+';
          }
          cmd[pos] = '\0';
        }
      }
    }
    if (opt && opt[0])
      snprintf (cmd + pos, cmd_len - pos, " %s", opt);

    // Open or reuse the worker pipe, sending the stream header on first call
    bool is_new = false;
    FILE * fp = _modal_pipe_open (file, cmd, &is_new);
    free (cmd);
    if (is_new)
      _modal_pipe_write_header (fp, list, nx, ny, nz, b);

    // Stream frame metadata (t, iter, flags) followed by the Float64 payload
    double tval = t;
    int32_t meta[2] = { iter, project ? 1 : 0 };
    fwrite (&tval, sizeof (double), 1, fp);
    fwrite (meta, sizeof (int32_t), 2, fp);
    fwrite (buf, sizeof (double), total, fp);
    fflush (fp);
  }

  free (buf);
}

#endif // MODAL_PIPE_H
