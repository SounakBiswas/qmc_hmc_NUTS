#include "global.h"
double adaptive(double target, double adaptive_steps){
  double eps;
  eps=find_epsilon0();
  //eps=0.3;
  //eps=0.3;
  printf("reasonable = %f\n",eps);
  getchar();
  double mu= log(10*eps);
  double epsb=1;
  double H=0;
  double gamma=0.05;
  double t0=100; 
  double kappa=0.75;
  double lneps=log(eps);
  double lnepsb=log(epsb);
  int step;
  double fac;

  for(step=1; step<= adaptive_steps; step++){
     fac=nuts_evol(eps);
     H=(1-1.0/(t0+step))*H +(1.0/(step+t0))*(target-fac);
     lneps = mu-(sqrt(step)/gamma)* H;
     lnepsb=pow((step),-kappa)*lneps + (1.0 -pow(step,-kappa))*lnepsb;
     eps=exp(lneps);
//     if(step%10==0)
     printf("step=%d,eps=%f,%f,fac=%f\n",step,eps,exp(lnepsb),fac);
//       getchar();
    //if(step%10==0)
    //  printf("acc %f prec %le %lf %lf %lf %lf\n",hmc_accepts/(1.0*(step)),sqrt(prec/prec_steps),(clock()-t1)/(1.0*(step)*CLOCKS_PER_SEC),t3/(1.0*(step)*CLOCKS_PER_SEC),t5/(1.0*(step)*CLOCKS_PER_SEC),t7/(1.0*(step)*CLOCKS_PER_SEC));
  }
  hmc_accepts=0;
  return exp(lnepsb);

}

int main(){
  //adaptive
  double eps;

  initialize();
  nuts_alloc();
  int i;
  FILE *fp=fopen("theta.bin","rb");
  fread ( theta, nf_tot, sizeof(double), fp );
  fclose(fp);


  //t1= clock();
//  eps=adaptive(0.6,500);
  eps=0.11;

  printf("eps=%f\n",eps);
//  eps=0.1;
  //getchar();
  //eps=0.2;
  prec=prec_steps=0;
  avg_steps=avg_disp=avg_hmcacc=0.0;
  //eps=0.3;
  //eps=0.1;
  //nuts_evol_adaptive(10000,0.6);

  
  //for(i=0; i<nbin*nsweep; i++){
  for(i=0; i<nbin*nsweep; i++){
    //hmc_evolution();
    nuts_evol(eps);
    measurement_sweep(theta);
    if(i%nsweep==0)
      printf("comp %f disp %f acc %f prec %le %lf %lf %lf %lf\n",avg_steps/(1.0*(i+1)),avg_disp/(1.0*(i+1)),avg_hmcacc/(1.0*(i+1)),sqrt(prec/prec_steps),(clock()-t1)/((i+1.0)*CLOCKS_PER_SEC),t3/((i+1.0)*CLOCKS_PER_SEC),t5/((i+1.0)*CLOCKS_PER_SEC),t7/((i+1.0)*CLOCKS_PER_SEC));
  }
  return 1;
}
