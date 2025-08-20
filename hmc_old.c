#include "global.h"
void calculate_forces(double *x_is, double *x_pr, double *f_is, double *f_pr);
double calculate_energy(double *x_is, double *p_is, double *x_pr,  double *p_pr);
void generate_momenta(){
  random_normal_vector(p_is, nbonds*ntau, 0.0, onebyroot2);
  random_normal_vector(p_pr, nsites*ntau, 0.0, onebyroot2);
}
void hmc_evolution(){
  generate_momenta();
  printf("%f %f %f",p_is[0],p_is[1],p_is[2]);
//  printf("momentum generated\n");
  memcpy(p_is_copy, p_is, nf_b*sizeof(double));
  memcpy(x_is_copy, x_is, nf_b*sizeof(double));
  memcpy(p_pr_copy, p_pr, nf_s*sizeof(double));
  memcpy(x_pr_copy, x_pr, nf_s*sizeof(double));
  double eold, enew;

  
  eold = calculate_energy(x_is, p_is,x_pr,  p_pr);
  //calculate_forces();
  //
  //start with propgating momentum by half-step
  calculate_forces(x_is, x_pr, force_is, force_pr);
  //printf("%f %f %f\n",force_is[0],force_is[1],force_is[2]);
  daxpy_(&nf_b, &halfdt, force_is, &ione, p_is, &ione);
  daxpy_(&nf_s, &halfdt, force_pr, &ione, p_pr, &ione);
  double etemp = calculate_energy(x_is, p_is, x_pr, p_pr);
 // printf("%f %f %f\n",p_is[0],p_is[1],p_is[2]);
  int tstep=0;
  //leapfrog
  for (tstep=0; tstep<maxtsteps; tstep++){
    printf("tstep=%d, %le\n",tstep,sqrt(prec/prec_steps));
    daxpy_( &nf_b, &twodt, p_is, &ione, x_is, &ione);
    daxpy_( &nf_s, &twodt, p_pr, &ione, x_pr, &ione);
    calculate_forces(x_is, x_pr, force_is, force_pr);
    daxpy_(&nf_b, &delt, force_is, &ione, p_is, &ione);
    daxpy_(&nf_s, &delt, force_pr, &ione, p_pr, &ione);
  }
  //daxpy_( &nf_b, &delt, p_is, &ione, x_is, &ione);
  //daxpy_( &nf_s, &delt, p_pr, &ione, x_pr, &ione);
  enew = calculate_energy(x_is, p_is,x_pr,  p_pr);
  printf("%f %f\n",eold,enew);
  //test now
  int i;
  for(i =0; i <nf_s; i++){
    p_pr[i]*=-1;
  }
  for(i =0; i <nf_b; i++){
    p_is[i]*=-1;
  }
  calculate_forces(x_is, x_pr, force_is, force_pr);
  //printf("%f %f %f\n",force_is[0],force_is[1],force_is[2]);
  //daxpy_(&nf_b, &halfdt, force_is, &ione, p_is, &ione);
  //daxpy_(&nf_s, &halfdt, force_pr, &ione, p_pr, &ione);
 // printf("%f %f %f\n",p_is[0],p_is[1],p_is[2]);
  tstep=0;
  //leapfrog
  for (tstep=0; tstep<maxtsteps; tstep++){
    calculate_forces(x_is, x_pr, force_is, force_pr);
    daxpy_(&nf_b, &delt, force_is, &ione, p_is, &ione);
    daxpy_(&nf_s, &delt, force_pr, &ione, p_pr, &ione);
    printf("tstep=%d, %le\n",tstep,sqrt(prec/prec_steps));
    daxpy_( &nf_b, &twodt, p_is, &ione, x_is, &ione);
    daxpy_( &nf_s, &twodt, p_pr, &ione, x_pr, &ione);
  }
  enew = calculate_energy(x_is, p_is,x_pr,  p_pr);
  printf("%f %f %f\n",eold,etemp,enew);
  getchar();

  if(genrand64_real2()>=exp(-enew+eold)){
      //revert if metropolis acceptance fails
      memcpy(p_is, p_is_copy, nf_b*sizeof(double));
      memcpy(x_is, x_is_copy, nf_b*sizeof(double));
      memcpy(p_pr, p_pr_copy, nf_s*sizeof(double));
      memcpy(x_pr, x_pr_copy, nf_s*sizeof(double));
  }


}
