/**
# 3D deep water breaking wave

## Trigger

We trigger the breaking using a hyperbolic tangent function to add a Y 
gradient of eta to the wave. This is different from the original 
[breaking.c](https://basilisk.fr/src/examples/breaking.c) which uses
bathymetry to trigger the breaking. Note that the triggering of the 
breaking is a full scientific question in itself, which we do not
cover in this experiment.

We set the Stokes wave on the a 'newx' coordinate defined by

$$
newx(y) = 0.05 L_0 \cos(k y - \pi)
$$


## Periodic boundaries

* Sequential vs red-black Gauss Seidel relaxation (implicit.h, nh.h):

When using the sequential Gauss-Seidel relaxation (GAUSS_SEIDEL = 0), values
   are replaced in place one line (or column) at a time. For periodic BC and for
   a y invariant signal, the top row replaced is different from the bottom row
   replaced, introducing a flux of phi at the periodic BC. This is visible only
   for quasi 1D physic. One fix is to use the checkboard Gauss-Seidel relaxation
   (GAUSS_SEIDEL = 1), which keep this symmetry at the cost of slower
   convergence of the relaxation.

* Red-black Gauss Seidel (GAUSS_SEIDEL=1) doesnt refresh ghost cell at every
  relaxation iteration.

Ghost cells are not refreshed between relaxation steps. This means that the
     relaxation k+1 sees the ghost value of relaxation k at the boundary, wich
     introduces errors. For the tree grid this is not visible as the ghost cells
     are automatically updated (same memory adress as the cell on the other
     side), but for the multigrid no update is done. A patch has been written to
     fix this (waiting for Stéphane approval).

* Problem with periodic boundaries on GPU

 For GPU cases, boundary_level is calling a host function so the GPU memory
is kept untouched.


TODO:
- tester un soliton : cohérence des modes entre eux
- étude 1D vague qui déferle : étendre stokes.c

*/



/**
  Andreas' patch: 
   - refreshes ghost values only for centered fields and the 'real' face
   - ghost faces are never set (default is to NULL)
   - never refreshes face if not used in a foreach_face loop (which is the case
   for the ghost point/faces update in the relaxation steps: it is using
   'foreach_level_or_leaf')
   - (still need to investigate more) do not update ghost point on the four side
   of the domain (only top and right as of now) so bottom ghost value holds NaN

 */
#include "grid/multigrid1D.h"
//#include "grid/multigrid.h"
#if GRIDNAME=="Multigrid"
#define GAUSS_SEIDEL 1
#endif
#include "layered/hydro.h"


/**
A note on Bruno's layered/nh-staggered.h
- not working on gpu/cuda (seg fault of qcc at compile time)
- introduces noise at boundaries that cannot be solved by the above solutions

*/
//#include "layered/nh.h"
#include "layered/nh-staggered.h"
#include "layered/remap.h"
#include "layered/perfs.h"
#if OUTNC
#include "bderembl/libs/netcdf_bas.h"
#endif

#if HOLD_FORCING
double rho = 1000 [-3, 0, 1];
double pw = 50. [-1, -2, 1];
#define a_baro_p(f,k) (- (pw/rho)*(f[k+1]-2.*f[k]+f[k-1])/sq(Delta))
#endif

/** ## Parameters */
double ak = 0.35;
double RE = 10000.;
double k_ = 2.*pi, h_ = 5., g_ = 9.81;

#include "hugoj/lib/common_waves.h"

#define T0  (2.*pi/sqrt(g_*k_))
double lam = 0. [1];          // Wave length
double NT0 = 20. [0, 0, 0];   // Duration of the experiment
double cp = 0.[1, -2];        
double omega = 0. [0,-1];

double Ek_i = 0. [2, -2, 1];
double Ep_i = 0. [2, -2, 1];
double etam_i = 0. [1];
double etavar_i = 0. [2];

double gstd, gstdy; // gaussian filter

/** A handy function to compute the energy, used for log and the dynamical
  forcing */
void energy_stats (double *mean, double *variance, double *pe, double *ke)
{
  double sum = 0.;
  foreach (reduction(+:sum))
    sum += eta[];
  double m = sum/pow (N, dimension);

  double gpe = 0., ke2 = 0.;
  foreach (reduction(+:gpe) reduction(+:ke2)) {
    gpe += sq (eta[] - m)*dv();
    foreach_layer() {
      double norm2 = sq (w[]);
      foreach_dimension()
        norm2 += sq (u.x[]);
      ke2 += norm2*h[]*dv();
    }
  }
  *mean = m;
  *variance = gpe/sq(L0);  
  *pe = 0.5*G*gpe;
  *ke = 0.5*ke2;
  fprintf(stderr, "pe=%g, ke=%g\n", *pe, *ke);
}

/** The dynamical forcing is used by importing this file */
#if HOLD_FORCING
#include "hugoj/lib/wind_forcing.h"

/** For now, I use a manually added acceleration. This should be replaced by a
  a_baro overload later */
event face_fields (i++,first) {
  foreach_face (x) {
    double ax = a_baro_p (eta, 0);
    foreach_layer() {
      ha.x[] += hf.x[]*ax;
    }
  }
}
#endif

/** ## Main program */
int main()
{
  origin (-L0/2., -L0/2.);
#if dimension > 1
  periodic (top);
#endif
  periodic (left);
  N = 128;
  nl = 128;
  G = g_;

  // Wave
  lam = 2*pi/k_;
  omega = sqrt(g_*k_);
  cp = omega/k_;
  nu = cp*lam/RE;
  CFL=0.5;
  /**
  The value of the timestep is critical to achieve numerical convergence. 
  How to set the value of DT, the maximal timestep ? We need to look at the
  fastest process that we want to resolve.
  For a dx = 1/256 = 4e-3m.
  Listing the velocities in place in this code :
  - diffusion:  Ud ~ nu/dx -> CFLd = Ud*dt/dx
    for nu = 1e-5, Ud ~ 1e-3m/s
  - resolved currents: U ~ 0.5m/s
      -> CFL = u*dt/dx ("classic" CFL)
  - wave propagating: cp ~ sqrt(g/k)= 0.9 m/s
      -> CFLp = cp*dt/dx

  so we need to set the dt according to the phase velocity CFL
 
  TODO:
   - study how the results changes when changing CFLp
  */
  double CFLp = 0.01;
  DT=CFLp*L0/N/cp;
  dtmax=DT;
  NITERMIN=3;

  theta_H = 0.5;
  
  /** Gaussian filter */
  gstd = sq(lam);
  gstdy = sq(2*lam);
    
  /** 
  If the dynamic forcing is used, we use PI correction.
  */
  #if HOLD_FORCING
  tau_f = T0/2.;  // timescale for low pass filter
  double Ku = 2./(T0);        // Ultimate gain
  double Tu = 2.*T0;          // Ultimate time scale
  double Td = T0/2.;
  K_1 = Ku;               // P
  K_2 = Ku/Tu;            // I, K2 = K_1/Ti
  K_3 = 0.*Ku*Td;         // D, K3 = K_1*Td
  #endif
  
  /** Print some infos */
  fprintf(stderr, "===============================\n");
  fprintf(stderr, "PARAMETERS\n");
  fprintf(stderr, 
      "ak = %f\nk=%f\ng_=%f\nh=%f\nRe=%g\nN=%d\nnl=%d\nNT0=%f\nCFLp=%f\nCFL=%f\n", 
      ak, k_, g_, h_, RE, N, nl, NT0, CFLp, CFL);
  fprintf(stderr, "INFOS\n");
  fprintf(stderr, 
      "T0 = %f\nlam=%f\nomega=%f\ncp=%f\nnu=%g\n", T0, lam, omega, cp, nu);
  fprintf(stderr, "===============================\n");
  
  run();
}

/** We initialize currents and $\eta$ with a Stokes wave 
  times a Gaussian to get only 1 crest */

double gauss(double std, double x)
{
  return exp(-sq(x)/sq(std)); // 1/(sqrt(2*pi*sq(std)))
}


event init (i = 0)
{
  geometric_beta (1./3., true);
  foreach(cpu) {
    zb[] = - h_;
    
    double newx=0., filter=1.;
    #if dimension>1
    /** Y variability can be introduced by shifting the wave */
    #if COSXNEW
    newx = 0.05*L0*cos(k_*y/2. - pi); // y-gradient to trigger breaking
    #endif

    /** We use a filter to get only 1 crest */
    #if GFILTER
    double filter = gauss(gstd, x)*gauss(gstdy, y);
    #endif
    #endif // dimension >1

    eta[] = wave_stokes(x-newx, 0, ak, k_, h_)*filter;
    double H = eta[] - zb[];
    double z = zb[];
    foreach_layer() {
      h[] = H*beta[point.l];
      z += h[]/2.;
      u.x[] = u_x_stokes(x-newx, z, ak, k_, h_)*filter;
      w[] = u_y_stokes(x-newx, z, ak, k_, h_)*filter;
      z += h[]/2.;
    }
  }

  /** The energy is dynamically adjusted to match initial energy */
  #if HOLD_FORCING
  energy_stats(&etam_i, &etavar_i, &Ep_i, &Ek_i);
  Etarget = Ep_i + Ek_i;
  fprintf(stderr, "Etarget = %g, Ek_i=%g, Ep_i=%g\n", Etarget, Ek_i, Ep_i);
  #endif

  
  /** Netcdf outputs */
  #if OUTNC
  create_nc({zb, eta, h, u, w}, "out.nc");
  #endif
}

/** Isotropic diffusion (vertical part is in nh.h)*/
event viscous_term (i++) {
  horizontal_diffusion ({u, w}, nu, dt);
}

/** Log the energy and the forcing */
event logfile (i++; t <= NT0*T0)
{
  if (i%10==0){
    double etam = 0., etavar_current = 0., pe = 0., ke = 0.;
    energy_stats (&etam, &etavar_current, &pe, &ke);
    #if HOLD_FORCING || EXACT_FORCING
    fprintf (stdout, "%g %g %g %g\n", t/T0, ke, pe, pw);
    #else
    fprintf (stdout, "%g %g %g\n", t/T0, ke, pe);
    #endif
  }
}

/**
  Optional: output fields for analysis
*/
#if OUTNC
event writenc (i++; t <= NT0*T0) 
{
#if 0 // testing
  write_nc();
  return 1;
#endif
  if (i%50==0){
    write_nc();
  }
}
#endif

