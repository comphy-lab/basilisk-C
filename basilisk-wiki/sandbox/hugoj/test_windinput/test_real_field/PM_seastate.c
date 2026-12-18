/**
 
 # Wave breaking with wind forcing (multilayer solver)

compute upper incomplete gamma funciton : https://www.azcalculator.com/calculators/incomplete-gamma-function
how to do it in python ? In C ?


generate movie with
visu_3Dmovie.py --speed-factor 5 --fps 1 out.nc movie
*/
const double g_ = 9.81;        // [m.s-2] Gravity

#include "grid/multigrid.h"

// -> Forcing
double pw, ppw, rho; 
#if HOLD_FORCING || CST_FORCING
//#define a_baro(eta,i) \
  // (1.0 * ( \
  //     -G*(eta[i] - eta[i-1])/Delta \
  //     - (pw/rho) * \
  //       (eta[i+1] - 2.*eta[i] + eta[i-1])/(Delta*Delta) \
  // ))
//#define a_baro(f,k) (1.0*(-G*(f[k]-f[k-1])/Delta - (pw/rho)*windmask.x[]*(f[k+1]-2.*f[k]+f[k-1])/sq(Delta)))
//#define a_baro(f,k) (1.0*(-G*(f[k]-f[k-1])/Delta - (pw/rho)*windmask.x[]*(f[k+1]-2.*f[k]+f[k-1])/sq(Delta)))
#define a_baro_p(f,k) (- (pw/rho)*(f[k+1]-2.*f[k]+f[k-1])/sq(Delta))
#endif // HOLD_FORCING || CST_FORCING


#include "layered/hydro.h"
#include "layered/nh.h"
#include "layered/remap.h"
#include "layered/perfs.h"
#include "bderembl/libs/netcdf_bas.h" // read/write netcdf files
#include "hugoj/lib/spectrum.h"       // Initial conditions generation

/**
## Default parameters

These parameters are changed by the values in the namelist

Dimensions : [Length, Time, Temperature, Energy, mass]
*/
char file_out[20] = "out.nc"; // file name of output

double coeff_kpL0, kp, h0, tend, NT0;
double dtout, smalltime, Re;


double etavar_i = 0.;
double mean_eta_i = 0.;
double Ek_i = 0.;
double Ep_i = 0.;


// Wind acts in x only: qcc rewrites .x -> .y inside the
// foreach_dimension()/foreach_face() passes of nh.h/hydro.h, so
// multiplying the wind term by windmask.x[] makes it vanish in the
// y-passes (windmask.y = 0) while the hydrostatic part stays 2D.
vector windmask[];


#define T0  (2.*PI/sqrt(g_*kp))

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
  *variance = gpe/sq(L0);  // <(eta-m)^2> since sum of dv() = L0^dimension
  *pe = 0.5*rho*G*gpe;
  *ke = 0.5*rho*ke2;
}

/** ## Wind forcing */
#if HOLD_FORCING
#include "hugoj/lib/wind_forcing.h"
#endif

int main(int argc, char *argv[])  
{
  // -> Domain definition
  L0 = 200.;                // [m] domain size
  h0 = 100.;                // [m] depth of water
  N = 256;                  // Number of x and y gridpoints
  nl = 15;                  // Number of layers
  
  // -> spectrum.h parameters
  P = 0.02;                     // energy level (estimated so that kpHs is reasonable)
  coeff_kpL0 = 5.;              // kpL0 = coeff_kpL0 * pi
  kp = 2*PI * coeff_kpL0 / L0;  // kpL=coeff x 2pi x domain size
  N_mode = 32;                  // Number of modes in wavenumber space
  N_power = 5;                  // directional spreading coeff
  F_shape = 0;                  // shape of the initial spectrum
  N_zlayer = 32;                // for fft init (must be power of 2)

  // -> physical properties
  Re = 20000.;
  nu = sqrt(g_/kp)*2*PI/kp/Re; // Re = cp.lambdap/nu = omegap/kp*lampbdap/nu
  G = g_;
  rho = 1000.;

  // -> runtime paramters
  NT0 = 100.0;               // number of peak period to run
  tend = NT0*T0;            // end of simulation
  dtout = 1.;            // [s] dt for output in netcdf
  smalltime = 1e-10;        // [s] small time increment
  
  // -> numerics
  CFL_H = HUGE; 
  CFL=0.5;
  DT = 0.01;
  theta_H = 0.503;        // theta_h for dumping fast barotropic modes
  NITERMIN = 3;
  
  #if CST_FORCING
  pw *= 10; // wave growth: pw = ptilde*pref
  #endif

  /** If the dynamic forcing is used, we use PID correction.
    */
  ppw = 50.;  // first guess
  pw = ppw;   // dpw = 0. at t=0

  dE_f = 0.;
  sum_f = 0.;
  sum_abs_f = 0.;
  tau_f = T0/2.;  // timescale for low pass
  
  relax_dt = T0; 
  T_f = 1.0; //* T0;
  double Ku = 2./T0; // 1./5./relax_dt
  double Tu = 2.*T0;
  double Td = T0/2.;
  
  K_1 = Ku; // P
  K_2 = Ku/Tu; // I K2 = K_1/Ti
  K_3 = 0.*Ku*Td; //2.*Ku*Tu; // D K3 = K_1*Td

  // Boundary conditions
  origin (-L0/2., -L0/2.);
  periodic (top);
  periodic (left);

  dtmax = DT;
  run();
}


/** ## Initialization */
event init(i =  0) {
    
  /** We generate a spectrum using spectrum.h */
  T_Spectrum spectrum;
  spectrum = spectrum_gen_linear(N_mode, N_power, L0, P, kp);  

  /** set eta */
  initial_condition_wave_fft (eta, spectrum, N);

  /** set h*/
  geometric_beta (1/3., true); // if !=0, varying layer thickness
  foreach(cpu) {
    zb[] = -h0;
    //fprintf(stderr, "i %d j %d eta %f\n", point.i, point.j, eta[]);
    double H = eta[] - zb[];
    foreach_layer() {
      h[] = H*beta[point.l];
    } 
  }
  
  /** set currents */
  initial_condition_u_fft (u, spectrum, -h0, N, N_zlayer);

  create_nc({zb, h, u, w, eta}, file_out);
  free_spectrum(&spectrum);

  /** x-only wind direction mask (see a_baro definition) */
  windmask = new vector;
  foreach (cpu) {
    windmask.x[] = 1.;
    windmask.y[] = 0.;
  }

  //initial energy of wavefield
  energy_stats(&mean_eta_i, &etavar_i, &Ep_i, &Ek_i);
  #if HOLD_FORCING
  Etarget = Ep_i + Ek_i;
  #endif
  fprintf(stderr, "Initial Hskp = %f\n", 4*sqrt(etavar_i)*kp);
  fprintf(stderr, "target variance = %f\n", etavar_i);
  fprintf(stderr, "target Hs = %f\n", 4*sqrt(etavar_i));
  fprintf(stderr, "target Et = %g\n", Ep_i+Ek_i);
  fprintf (stderr,"Done initialization!\n");
}

/** vertical diffusion on u,w */
event viscous_term (i++; t<=tend) { 
  // Vertical diffusion is in diffusion.h and nh.h
  horizontal_diffusion ({u, w}, nu, dt);
}


// Note
// For now I have to use this face_fields event to add the forcing.
// When i'll be able to use a vector inside the a_baro macro I will 
// be able to use the original machinery with the a_baro macro overloaded.
#if HOLD_FORCING || CST_FORCING
event face_fields (i++,first) {
  foreach_face (x) {
    double ax = a_baro_p (eta, 0);
    foreach_layer() {
      ha.x[] += hf.x[]*ax;
    }
  }
}
#endif // HOLD_FORCING || CST_FORCING



/** Log energy evolution */
event logfile (i++; t <= tend) // target: at least 300*T0 
{ 
  if (i%10==0){
    double etam = 0., var_eta=0., ke=0., gpe=0.;
    energy_stats(&etam, &var_eta, &gpe, &ke);
    #if HOLD_FORCING
    fprintf (stdout, "%g %g %g %g\n", t/T0, ke, gpe, pw);
    #else
    fprintf (stdout, "%g %g %g\n", t/T0, ke, gpe);
    #endif
  }

}

/** dump outputs */
event output(t+=T0)
{
  write_nc();
}

event save_end(t=tend)
{
  dump(file = "restart");
}
