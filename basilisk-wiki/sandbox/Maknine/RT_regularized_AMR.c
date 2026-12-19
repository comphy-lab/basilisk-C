#include "navier-stokes/centered.h"
#include "Two_phase_Diffuse-VoF.h"

/**
Example of the simulation obtained using a regularized interface at very high Reynolds

To see the results with the standard VoF method [click here](https://basilisk.fr/sandbox/Maknine/RT_AMR.c)

![Animation of the Vof field.](RT_regularized_AMR/f.mp4)(loop)

![Animation of the regularized fraction field.](RT_regularized_AMR/sf.mp4)(loop)

![Animation of the vorticity field.](RT_regularized_AMR/vort.mp4)(loop)

![Animation of the level of refinement.](RT_regularized_AMR/grid.mp4)(loop)

*/  
u.n[top] = dirichlet(0);
u.n[bottom] = dirichlet(0);

int n_modes = 100;

face vector av[];
double h = 0.01;
double tend = 5;
int MAXLEVEL=9;
int MINLEVEL=4;


 /**  Initialisation of the data  */   
 
int main() {

    N=pow(2,MINLEVEL);

    L0=1;

    Y0 = -L0/2.;
    X0 = -L0/2.;

    rho1 = 1, rho2 = 0.7;

    mu1 = mu2 = 1e-8;

    TOLERANCE = 1e-6;
  
    Delta1=0.1;  //Regularization length of the diffuse interface 
  
    periodic(right);

    a=av;

    run();

}


double mymodes(double x){

    double sum = 0.0;
    double A, B;

    for (int i = 0; i < n_modes; i++) {

        double alpha = 2*(i+1)*pi;

        // Angle aléatoire uniforme dans [0, 2π)
        double theta = 2.0 * M_PI * ((double) rand() / RAND_MAX);

        // Coefficients aléatoires sous la contrainte A^2 + B^2 = h^2
        A = h * cos(theta);
        B = h * sin(theta);

        sum += A * cos(alpha * x) + B * sin(alpha * x);
    }

    return sum / n_modes;
}


event init (t = 0) {

    CFL=0.1;

    /**we need to initialize the distance function (an approximation is sufficient) */
    foreach () {
      d[] = y; 
    }

/** But the VoF fraction needs to capture the "exact" interface (including the small perturbation*/
  
    fraction( f, y - mymodes(x) );

}

/**  Initialisation of the gravity field  */


event acceleration (i++) {

    foreach_face(y) { 
        av.y[] = -1.;    
    }

}

/** Adaptation event */

event adapt (i++) {
  
  scalar fadapt[];
  foreach ()
    fadapt[] = exp(-sq(sf[] - 0.5)/sq(0.2));
   adapt_wavelet ({fadapt,u}, (double[]){1e-2,1e-2,1e-2}, maxlevel=MAXLEVEL,minlevel=MINLEVEL);

}


/**  Output of the kinetic energy in time  */
scalar omega[];

event Ek ( i++; t <= tend) {

    double Ek=0.;
    foreach(){
        Ek+=0.5*rhov[]*(sq(u.x[]) + sq(u.y[]))*dv();
    }
  

    printf ("%g %g \n", t, Ek );
}

/** Movies */

event movies (t +=0.01*tend; t <= tend){

    scalar omega[];
    vorticity (u, omega); 
    scalar l[];
    foreach()
      l[] = level;

  output_ppm (l, max = MAXLEVEL, file = "grid.mp4", n=512);
  output_ppm (omega, file = "vort.mp4", linear = true, n=512);
  output_ppm (f, file = "f.mp4", map = jet, spread = -1, linear = false, n = 512);
  output_ppm (sf, file = "sf.mp4", min = 0, max = 1, linear = true, n=512);

}