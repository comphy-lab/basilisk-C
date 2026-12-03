#ifndef GIESEKUS_RELAXATION_H
#define GIESEKUS_RELAXATION_H

#include <math.h>

/* Exact relaxation of one positive conformation eigenvalue. */
static inline double giesekus_relax_eigenvalue (double a, double h,
                                               double mobility)
{
  const double relaxed = -expm1(-h);
  const double decay = exp(-h);
  const double b = a - 1.;
  const double denominator = 1. + mobility*b*relaxed;

  /* Equivalent to 1 + decay*b/denominator, without cancellation at a << 1. */
  return (decay*a + relaxed*(1. + mobility*b))/denominator;
}

#endif
