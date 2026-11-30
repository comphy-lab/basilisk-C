/**
# Streaming POD State Management

Each call to `output_pod()` needs to remember its running mean, POD modes, and
buffered snapshots from one timestep to the next. This helper keeps a small
table on rank 0 that looks up each active decomposition by its output filename
(e.g. `"pod_vel"`), so you can track one or several POD streams without
managing state pointers manually.

When the simulation ends, a cleanup callback automatically flushes any
remaining buffered snapshots, writes the final output files if they have not
been saved yet, and frees memory. Call `pod_close(file)` if you want to finish
and release a stream earlier.
*/

#ifndef POD_UTILS_H
#define POD_UTILS_H

#include "pod_io.h"

// List of active POD streams on rank 0 (matched by output filename)
static PodState ** _pod_list = NULL;
static int _pod_n = 0;

// Flush buffered snapshots, save outputs if not yet frozen, and free memory
static void _pod_finalize_state (PodState * st)
{
  if (!st->frozen) {
    pod_state_flush (st);
    pod_save (st);
  }
  pod_state_free (st);
}

// Called automatically at solver exit to finalize all remaining POD streams
static void _pod_cleanup (void)
{
  for (int i = 0; i < _pod_n; i++)
    _pod_finalize_state (_pod_list[i]);
  free (_pod_list);
  _pod_list = NULL;
  _pod_n = 0;
}

// Finalize and release a single POD stream before the end of the simulation
void pod_close (const char * file)
{
  if (pid() != 0 || !file)
    return;
  for (int i = 0; i < _pod_n; i++) {
    if (!strcmp (_pod_list[i]->file, file)) {
      _pod_finalize_state (_pod_list[i]);
      _pod_list[i] = _pod_list[--_pod_n];
      return;
    }
  }
}

// Return the active state for `file`, or NULL on the first call
static PodState * _pod_find (const char * file)
{
  for (int i = 0; i < _pod_n; i++)
    if (!strcmp (_pod_list[i]->file, file))
      return _pod_list[i];
  return NULL;
}

// Add a newly created state to the list and install the exit hook once
static void _pod_register (PodState * st)
{
  if (_pod_n == 0)
    free_solver_func_add (_pod_cleanup);
  qrealloc (_pod_list, ++_pod_n, PodState *);
  _pod_list[_pod_n - 1] = st;
}

#endif // POD_UTILS_H
