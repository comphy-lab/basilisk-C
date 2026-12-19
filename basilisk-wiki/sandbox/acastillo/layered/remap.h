/**
# Vertical remapping

This implements a simple vertical remapping to "$\sigma$-coordinates"
(equally-distributed by default).

We can optionally use the [PPR
Library](https://github.com/dengwirda/PPR) of Engwirda and Kelley to
perform the remapping. The default settings are using the Parabolic
Piecewise Method without limiting. 

By default we use the [C PPR implementation](remapc.h) without
limiting. */

#define REMAP_H 1
#if USE_PPR
# include "ppr/ppr.h"
// int edge_meth = p1e_method, cell_meth = plm_method, cell_lim = null_limit;
int edge_meth = p3e_method, cell_meth = ppm_method;
// int edge_meth = p5e_method, cell_meth = pqm_method, cell_lim = null_limit;
#else // !USE_PPR
# include "layered/remapc.h"
const bool null_limit = false, mono_limit = true;
#endif
int cell_lim = null_limit;

/**
The distribution of layers can be controlled using the *beta* array
which defines the ratio of the thickness of each layer to the total
depth $H$ (i.e. the relative thickness). By default all layers have
the same relative thickness. */

double * beta = NULL;

event defaults (i = 0)
{
  beta = malloc (nl*sizeof(double));
  for (int l0 = 0, l1; l0 < nl; l0 = l1) {
    next_phase (l0, l1);
    for (int l = l0; l < l1; l++)
      beta[l] = 1./(l1 - l0);
  }
}

/**
The default uniform layer distribution can be replaced with a
geometric progression for the layer thicknesses. This needs to be
called for example in the `init()` event. The `rmin` parameter
specifies the minimum layer thickness relative to the uniform layer
thickness (proportional to `1/nl`). If the `top` parameter is set to
`true` the minimum layer thickness is at the top (layer `nl - 1`),
otherwise it is at the bottom (layer 0). */

void geometric_beta (double rmin, bool top, int l0 = 0, int nlb = 0)
{
  if (nlb <= 0)
    nlb = nl - l0;
  if (rmin <= 0. || rmin >= 1. || nlb < 2)
    return;
  double target = rmin/nlb;
  double lo = 1. + 1e-12, hi = 2.;
  while ((hi - 1.)/(pow (hi, nlb) - 1.) > target)
    hi *= 2.;
  for (int it = 0; it < 60; it++) {
    double mid = 0.5*(lo + hi);
    if ((mid - 1.)/(pow (mid, nlb) - 1.) > target)
      lo = mid;
    else
      hi = mid;
  }
  double r = 0.5*(lo + hi);
  double hmin = (r - 1.)/(pow (r, nlb) - 1.);
  for (int l = 0; l < nlb; l++)
    beta[l0 + l] = hmin*pow (r, top ? nlb - 1 - l : l);
}

/**
The *vertical_remapping()* function takes a (block) field of layer
thicknesses and the corresponding list of tracer fields and performs
the remapping (defined by *beta*). */

trace
void vertical_remapping (scalar h, scalar * tracers)
{
  const int nvar = list_len(tracers);
  int v_rho = -1;
  if (rho.i >= 0) {
    int v = 0;
    for (scalar s in tracers) {
      if (s.i == rho.i)
	v_rho = v;
      v++;
    }
  }
  const bool do_conserving = (momentum_conserving && v_rho >= 0);
#if HALF
  const bool has_phase = (phase != NULL);
#endif
#if USE_PPR
  int ndof = 1;
#endif
  for (int l0 = 0, l1; l0 < nl; l0 = l1) {
    next_phase (l0, l1);
    const int ns = l1 - l0, npos = ns + 1;
    if (ns < 2)
      continue;
    foreach() {
#if HALF
      double H0 = 0., H1 = 0., H;
      foreach_layer_range (l0, l1) {
	if (point.l < nl/2)
	  H0 += h[];
	else
	  H1 += h[];
      }
      H = H0 + H1;
#else
      double H = 0.;
      foreach_layer_range (l0, l1)
	H += h[];
#endif

      if (H > dry) {
	double zpos[npos], znew[npos];
	zpos[0] = znew[0] = 0.;
	foreach_layer_range (l0, l1) {
	  int j = point.l - l0;
	  zpos[j+1] = zpos[j] + max(h[], dry);
#if HALF
	  if (!has_phase && point.l < nl/2)
	    h[] = 2.*H0*beta[point.l];
	  else if (!has_phase)
	    h[] = 2.*H1*beta[point.l];
	  else
	    h[] = H*beta[point.l];
#else
	  h[] = H*beta[point.l];
#endif
	  znew[j+1] = znew[j] + h[];
	}
	znew[npos - 1] = zpos[npos - 1];

	double fdat[ns][nvar], fnew[ns][nvar];
	int v = 0;
	for (scalar s in tracers) {
	  foreach_layer_range (l0, l1) {
	    int j = point.l - l0;
	    dimensional (fnew[j][v] = s[]);
	    fdat[j][v] = (do_conserving && s.is_momentum) ? rho[]*s[] : s[];
	  }
	  v++;
	}

#if USE_PPR
	my_remap (&npos, &npos, &nvar, &ndof, zpos, znew,
		  &fdat[0][0], &fnew[0][0],
		  &edge_meth, &cell_meth, &cell_lim);
#else // !USE_PPR

	/**
	For the moment we simply use Neumann zero top and bottom
	boundary conditions for all fields. Note that we also ignore the
	corresponding dimensions since this could be inconsistent when
	remapping quantities with different dimensions. */

	remap_c (npos, npos, zpos, znew, nvar, fdat, fnew,
		 0[*], HUGE[*], 0[*],
		 0[*], HUGE[*], 0[*],
		 cell_lim);
#endif // !USE_PPR

	if (do_conserving) {
	  foreach_layer_range (l0, l1) {
	    int j = point.l - l0;
	    double rnew = fnew[j][v_rho];
	    rho[] = rnew > 0. [0] ? rnew : rho0;
	    int vv = 0;
	    for (scalar s in tracers) {
	      if (s.i != rho.i)
		s[] = rnew <= 0. [0] ? 0. :
		      s.is_momentum ? fnew[j][vv]/rnew : fnew[j][vv];
	      vv++;
	    }
	  }
	}
	else {
	  v = 0;
	  for (scalar s in tracers) {
	    foreach_layer_range (l0, l1)
	      s[] = fnew[point.l - l0][v];
	    v++;
	  }
	}
      }
    }
  }
}

/**
The remapping is applied at every timestep. */

event remap (i++) {
  if (nl > 1)
    vertical_remapping (h, tracers);
}

/**
The *beta* array is freed at the end of the run. */

event cleanup (i = end)
{
  free (beta), beta = NULL;
}
