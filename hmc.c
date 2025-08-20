#include "global.h"
void calculate_forces(double *theta, double *force);
double calculate_energy(double *theta, double *mom);
void generate_momenta(){
    random_normal_vector(mom, nf_tot, 0.0, 1.0);
}
void leapfrog_step(double *theta, double *mom, double eps){
    double half_eps=0.5*eps;
    calculate_forces(theta,  force);
    daxpy_(&nf_tot, &half_eps, force, &ione, mom, &ione);
    daxpy_(&nf_tot, &eps, mom, &ione, theta, &ione);
    calculate_forces(theta,  force);
    daxpy_(&nf_tot, &half_eps, force, &ione, mom, &ione);

}
void hmc_evolution(){
  generate_momenta();
  memcpy(theta_copy, theta, nf_tot*sizeof(double));
  memcpy(mom_copy, mom, nf_tot*sizeof(double));
  double eold, enew;
  int tstep;


  eold = calculate_energy(theta, mom);
  for (tstep=0; tstep<maxtsteps; tstep++){
    leapfrog_step( theta, mom ,delt);
  }
  enew = calculate_energy(theta, mom);
  //  printf("%f %f\n",theta[0],theta_copy[0]);

  if(genrand64_real2()>=exp(-enew+eold)){
    memcpy(theta, theta_copy, nf_tot*sizeof(double));
    memcpy(mom, mom_copy, nf_tot*sizeof(double));
  }
  else {
    hmc_accepts++;
  }


}
