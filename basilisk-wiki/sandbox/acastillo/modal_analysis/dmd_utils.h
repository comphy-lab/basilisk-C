/**
# Streaming DMD State Management

Each call to `output_dmd()` needs to remember its streaming subspaces, Gram
matrices, and previous snapshot from one timestep to the next. This helper
keeps a small table on rank 0 that looks up each active decomposition by its
output filename (e.g. `"dmd_vel"`), so you can track one or several DMD
streams without managing state pointers manually.

When the simulation ends, a cleanup callback automatically freezes any
unfrozen DMD streams, writes their final output files, and frees memory.
Call `dmd_close(file)` if you want to finish and release a stream earlier.
*/

#ifndef DMD_UTILS_H
#define DMD_UTILS_H

#include "dmd_io.h"

// List of active DMD streams on rank 0 (matched by output filename)
static DmdState ** _dmd_list = NULL;
static int _dmd_n = 0;

// Freeze, save outputs if not yet saved, and free memory
static void _dmd_finalize_state (DmdState * st)
{
  if (!st->frozen) {
    dmd_state_freeze (st);
    dmd_save (st);
  }
  dmd_state_free (st);
}

// Called automatically at solver exit to finalize all remaining DMD streams
static void _dmd_cleanup (void)
{
  for (int i = 0; i < _dmd_n; i++)
    _dmd_finalize_state (_dmd_list[i]);
  free (_dmd_list);
  _dmd_list = NULL;
  _dmd_n = 0;
}

// Finalize and release a single DMD stream before the end of the simulation
void dmd_close (const char * file)
{
  if (pid() != 0 || !file)
    return;
  for (int i = 0; i < _dmd_n; i++) {
    if (!strcmp (_dmd_list[i]->file, file)) {
      _dmd_finalize_state (_dmd_list[i]);
      _dmd_list[i] = _dmd_list[--_dmd_n];
      return;
    }
  }
}

// Return the active state for `file`, or NULL on the first call
static DmdState * _dmd_find (const char * file)
{
  for (int i = 0; i < _dmd_n; i++)
    if (!strcmp (_dmd_list[i]->file, file))
      return _dmd_list[i];
  return NULL;
}

// Add a newly created state to the list and install the exit hook once
static void _dmd_register (DmdState * st)
{
  if (_dmd_n == 0)
    free_solver_func_add (_dmd_cleanup);
  qrealloc (_dmd_list, ++_dmd_n, DmdState *);
  _dmd_list[_dmd_n - 1] = st;
}

#endif // DMD_UTILS_H
