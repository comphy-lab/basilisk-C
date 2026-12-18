/**
# Two-Phase Immiscible Wrapper (`two-phase.h`)

Thin backward-compatible wrapper around [`multi-phase.h`](multi-phase.h)
exposing the standard two-fluid parameters (`rho1`, `mu1`, `rho2`, `mu2`,
`sigma12`, `nl1`) and `geometric_beta_interface()`.
*/

double rho1 = 1., mu1 = 0., rho2 = 1., mu2 = 0., sigma12 = 0.;
int nl1 = 0;

#include "multi-phase.h"

event defaults0 (i = 0)
{
  if (!nl1)
    nl1 = nl/2;
  assert (nl1 > 0 && nl1 < nl);
  n_phases = 2;
  multi_rho[0] = rho1;   multi_rho[1] = rho2;
  multi_mu[0]  = mu1;    multi_mu[1]  = mu2;
  multi_sig[0] = sigma12;
  multi_nl[0]  = nl1;    multi_nl[1]  = nl - nl1;
}

#ifdef REMAP_H
void geometric_beta_interface (double rmin1, double rmin2)
{
  geometric_beta (rmin1, true, 0, nl1);
  geometric_beta (rmin2, false, nl1, nl - nl1);
}
#endif
