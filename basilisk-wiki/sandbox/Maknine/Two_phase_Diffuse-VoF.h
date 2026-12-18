/** This file allows to control independently the regularization length from a classical VoF interface 

The actual interface thickness is controlled with the variable $\Delta_1$

The solver requires to initialize the distance variable d[]

[This is an example](https://basilisk.fr/sandbox/Maknine/RT_regularized_AMR.c)
*/

double Delta1=0.05;

#include "vof.h"
#include "redistance.h"


scalar f[], * interfaces = {f};
scalar d[], * tracers = {d};

double rho1 = 1., mu1 = 0., rho2 = 1., mu2 = 0.;

double dist=1e5;
double imax=3;

scalar sf[];

/**
Auxilliary fields are necessary to define the (variable) specific
volume $\alpha=1/\rho$ as well as the cell-centered density. */

face vector alphav[];
scalar rhov[];

event defaults (i = 0) {
  alpha = alphav;
  rho = rhov;
  

  /**
  If the viscosity is non-zero, we need to allocate the face-centered
  viscosity field. */
  
  if (mu1 || mu2)
    mu = new face vector;

  /**
  We add the interface to the default display. */

  display ("draw_vof (c = 'f');");
}

/**
The density and viscosity are defined using arithmetic averages by
default. The user can overload these definitions to use other types of
averages (i.e. harmonic). */

//#ifndef rho
# define rho(f) (clamp(f,0.,1.)*(rho1 - rho2) + rho2)
//#endif
//#ifndef mu
# define mu(f)  (clamp(f,0.,1.)*(mu1 - mu2) + mu2)
//#endif

/** Based on the initialization of the distance field d[] the regularized fraction field is initialized as well as the density and viscosity fields associated */

event init_dist (t=0){

  foreach(){
    if (d[]<=Delta1/2 && d[]>=-Delta1/2){
      sf[]=0.5 + (d[])/Delta1;
    }
    else
    {
      sf[]=f[];
    }

  }


  foreach_face() {
    double ff = (sf[] + sf[-1])/2.;
    alphav.x[] = fm.x[]/rho(ff);
    if (mu1 || mu2) {
      face vector muv = mu;
      muv.x[] = fm.x[]*mu(ff);
    }
  }

  foreach()
    rhov[] = cm[]*rho(sf[]);

}

/** The distance function is reinitialized using the redistance function.
Fluid properties are updated accordingly */

event properties (i++)
{

  double weight = 1;
  foreach()
    if (f[] > 1e-6 && f[] < 1. - 1e-6) {
      coord n = interface_normal (point, f);
      normalize (&n);
      double alpha = plane_alpha (f[], n);
      d[] = (1. - weight)*d[] + weight*Delta*alpha;
    }

  foreach () {
    if (f[] < 1e-6 && f[] > 1. - 1e-6) {
      double dnew = 1.e10;
      foreach_neighbor (1) {
        if (f[] > 1e-6 && f[] < 1. - 1e-6) {
          coord n = interface_normal (point, f);
          normalize (&n);
          double alpha = plane_alpha (f[], n);
          double dtmp = Delta*alpha + Delta;

          dnew = min(dnew, dtmp);
        }
      }
      if (dnew < 1.e10)
        d[] = dnew;
    }
  }

  //Linear profile:
  foreach(){
    sf[]=f[];

    if (d[]<=Delta1/2 && d[]>=-Delta1/2){
      sf[]=0.5 + (d[])/Delta1;
    }


  }

  redistance (d, imax = 5);

  foreach_face() {
    double ff = (sf[] + sf[-1])/2.;
    alphav.x[] = fm.x[]/rho(ff);
    if (mu1 || mu2) {
      face vector muv = mu;
      muv.x[] = fm.x[]*mu(ff);
    }
  }

  foreach()
    rhov[] = cm[]*rho(sf[]);

}