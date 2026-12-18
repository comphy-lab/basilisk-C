/**
# Time-Implicit Two-Phase Wrapper (`two-phase-implicit.h`)

Drop-in backward-compatible wrapper around
[`multi-phase-implicit.h`](multi-phase-implicit.h) preserving the
`two-phase.h` parameter API (`rho1`, `mu1`, `rho2`, `mu2`, `sigma12`, `nl1`).
*/

#ifndef IMPLICIT_H
# error "two-phase-implicit.h requires implicit.h (or nh.h) first"
#endif

#define MULTI_PHASE_IMPLICIT 1
#include "two-phase.h"
#include "multi-phase-implicit.h"
