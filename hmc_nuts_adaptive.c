#include "global.h"
static int *t_str;
static double *x_diff;
static double **xb, **pb;
static double *xL,*xR, *pL, *pR;
static double **x_str; 
static double *x_main;
static double *na_str;
static double *alpha_str;
static int n_main,s_main;
static double *n_str; //largeish
static int *s_str; //largeish 
static int maxD;
static size_t arr_size;
void leapfrog_step(double *theta, double *mom, double eps,int recalc);
void generate_momenta();
void calculate_forces(double *theta, double *force);
double calculate_energy(double *theta, double *mom,int recalc);



double find_epsilon0(){
  generate_momenta();
  double *xo,*po;
  xo=xL;
  po=pL;
  double eps=0.9;
  memcpy(xo,theta,arr_size);
  memcpy(po,mom,arr_size);
  double energy0 = calculate_energy(theta,mom,1);
 
  leapfrog_step(theta, mom, eps,1);
  double energy1 = calculate_energy(theta,mom,1);
  memcpy(theta,xo,arr_size);
  memcpy(mom,po,arr_size);
  double a = 2*(exp(energy0-energy1)>0.5)-1;
  while(exp(a*(energy0-energy1))>pow(2,-a)){
    eps *= pow(2,a);
    printf("eps=%f\n",eps);
    memcpy(xo,theta,arr_size);
    memcpy(po,mom,arr_size);
    
    leapfrog_step(theta, mom, eps, 1);
    energy1 = calculate_energy(theta, mom,1);
    memcpy(theta,xo,arr_size);
    memcpy(mom,po,arr_size);

  }
  return eps;

}


static int  check_turning(double *xb, double *pb, double *x, double *p, int v){
  double a=-1;
  double c1, c2;
  //    printf("xb[0]=%f, pb[0]=%f, x[0]=%f, p[0]=%f\n",xb[0],pb[0],x[0],p[0]);
  if(v==1){
    dcopy_(&nf_tot, x, &ione, x_diff, &ione);
    daxpy_(&nf_tot, &a, xb, &ione, x_diff, &ione);
  }
  else{
    dcopy_(&nf_tot, xb, &ione, x_diff, &ione);
    daxpy_(&nf_tot, &a, x, &ione, x_diff, &ione);

  }
  c1 = ddot_(&nf_tot, x_diff, &ione, pb, &ione);
  c2 = ddot_(&nf_tot, x_diff, &ione, p, &ione);
  //   printf("tcheck: %f %f\n",c1,c2);
  return ((c1>=0)&&(c2>=0));
}
void generate_momenta(){
  random_normal_vector(mom, nf_tot, 0.0, 1.0);
}
double sample_logu(double *theta, double *mom){
  double energy = calculate_energy(theta,mom,1);
  //printf("logusampler, energy=%f\n",energy);
  return -energy+log(genrand64_real2());
  //return log((-1.0/energy)*log(1.0-genrand64_real2()));

}

void leapfrog_step(double *theta, double *mom, double eps,int recalc){
  double half_eps=0.5*eps;
  //recalc tells us if the force is available from last step, or needs to be recalculated
  if(recalc)
    calculate_forces(theta,  force);
  daxpy_(&nf_tot, &half_eps, force, &ione, mom, &ione);
  daxpy_(&nf_tot, &eps, mom, &ione, theta, &ione);
  calculate_forces(theta,  force);
  daxpy_(&nf_tot, &half_eps, force, &ione, mom, &ione);

}
void nuts_alloc(){
  maxD = NUTS_MAXD;
  arr_size = nf_tot*sizeof(double);
  x_main = (double*) malloc(arr_size);
  x_diff = (double*) malloc(arr_size);
  xL = (double*) malloc(arr_size);
  xR = (double*) malloc(arr_size);
  pL = (double*) malloc(arr_size);
  pR = (double*) malloc(arr_size);
  xb= (double**) malloc(JMAX*sizeof(double*));
  pb= (double**) malloc(JMAX*sizeof(double*));
  x_str= (double**) malloc(JMAX*sizeof(double*));
  n_str= (double*) malloc(JMAX*sizeof(double));
  s_str= (int*) malloc(JMAX*sizeof(int));
  t_str= (int*) malloc(JMAX*sizeof(int));
  na_str= (double*) malloc(JMAX*sizeof(double));
  alpha_str= (double*) malloc(JMAX*sizeof(double));
  int i;
  for(i=0; i<JMAX; i++){
    xb[i] = (double*)malloc(arr_size);
    pb[i] = (double*)malloc(arr_size);
    x_str[i] = (double*)malloc(arr_size);
  }

}
void nuts_free(){
  return;
}
double findReasonableEps(){
  return 0.1;
}
double nuts_evol(double eps){
  //adaptive variables
  int s=1; //validity
  int v; //direction
  int leaf;
  double logu;
  double *x, *p;
  double *xp, *pp;
  int jix_close;
  int j; // tree depth
  int valid;
  int jix;// an index that will keep track of subtrees
  int lix; //leaf_index for tree construction
  int lixp1;
  double nrec; double *crec; int srec;
  int trec; double alpharec,narec;
  double energy, energy0;
  double maxD=1000; //bs bro
  int t_main;
  int t_curr=0;
  int recalc=1;
  int vold=0;
  crec=(double*)malloc(arr_size);
  int avg_comp;

  x= theta;
  p= mom;
  int step;
  double na_main,alpha_main;
  double step_av=0;
  int tl,tr;
  tl=tr=0;


  //
    generate_momenta();
    n_main=s_main=1;
    t_main=0;
    memcpy(x_main,x,arr_size);
    memcpy(xL,x,arr_size);
    memcpy(xR,x,arr_size);
    memcpy(pL,p,arr_size);
    memcpy(pR,p,arr_size);

    logu = sample_logu(x, p); //slice, god knows why
    energy0=calculate_energy(x,p,1);
    //  printf("logu=%f, energy=%f\n",logu,energy);
    // printf("x[0]=%f,p[0]=%f\n",x[0],p[0]);
    //imagine there is a boundary array
    j=0;
    while (s_main==1){
      v= 2*(int)(2*genrand64_real2())-1;
      assert(v==1 || v==-1);
      //printf("j=%d (tree depth),v=%d\n",j,v);
      if(v==1){
        memcpy(x, xR, arr_size);
        memcpy(p, pR, arr_size);
        t_curr=tr;
      }
      else if(v==-1){
        memcpy(x, xL, arr_size);
        memcpy(p, pL, arr_size);
        t_curr=tl;
      }
      assert(j<(JMAX-1));
      recalc=1;
      for(lix=0; lix < (1<<j); lix++){
        //printf("j=%d,leaf=%d\n",j,lix);
        lixp1=lix+1;
        leapfrog_step(x,p,v*eps,recalc);
        step_av+=1;
        if(recalc==1)
          recalc=0;
        t_curr+=v;
        //printf("x[0]=%f,p[0]=%f\n",x[0],p[0]);
        //printf("open subtrees of sizes: ");
        for(jix=0; jix<=j; jix++){//test for subtree opening
          if ((lix % (1<<jix)) ==0){
            //printf("%d ",(1<<jix));
            if(jix>0){
              memcpy(xb[jix],x,arr_size);
              memcpy(pb[jix],p,arr_size);
            }

          }
          else 
            break;
        }
        //printf("\n");
        //printf("close subtrees of sizes: ");
        for(jix=0; jix<=j; jix++){ //test for subtree closing
          if (lixp1% (1<<jix)==0){
            //printf("%d(%d) ",(1<<jix),jix);
            //do all sorts of things one does when subtrees close
            jix_close=jix;
            if(jix>0){
              if (genrand64_real2() >(nrec/(nrec+n_str[jix-1]))){
                memcpy(crec,x_str[jix-1],arr_size);
                trec=t_str[jix-1];

              }
              else {
                ;
                //other wise crec=x;
              }
        //      printf("[m(%d)]",jix-1);
              srec=srec*check_turning(xb[jix],pb[jix],x,p, v);
              assert(s_str[jix-1]==1);
              nrec = nrec + n_str[jix-1];
              narec = narec + na_str[jix-1];
              alpharec = alpharec + alpha_str[jix-1];
            }
            else{//trivial zero depth subtrees
              memcpy(crec,x,arr_size);
              energy = calculate_energy(x,p,0);
              nrec = (logu+energy<0);
              srec = (maxD-logu -energy>=0);
              trec=t_curr;
              alpharec=fmin(1,exp(energy0-energy));
              //printf("%f e0:%f e1:%f\n",alpharec, energy0, energy);
              narec=1;

              //printf("energy= %f, nrec=%f, srec=%d",energy,nrec,srec);
            }


          }
          else 
            break;
        }
        //printf("store in %d\n",jix_close);
        //getchar();
        n_str[jix_close]= nrec;
        s_str[jix_close]= srec;
        memcpy(x_str[jix_close],crec,arr_size);
        t_str[jix_close]= trec;
        alpha_str[jix_close]= alpharec;
        na_str[jix_close]= narec;
        //        printf("j=%d, jixc=%d, s=%d\n",j,jix_close,s_str[jix]);
        if(s_str[jix_close]==0){ //nothing else matters
          s_str[j]=0;
          break;
        }
      }
      //merge tree info
      if(s_str[j]==1){
        if(genrand64_real2()< n_str[j]/n_main){
          t_main=t_str[j];
          memcpy(x_main,x_str[j],arr_size);
        }
        if(v==1){
          memcpy(xR,x,arr_size);
          memcpy(pR,p,arr_size);
          tr=t_curr;
        }
        else{
          memcpy(xL,x,arr_size);
          memcpy(pL,p,arr_size);
          tl=t_curr;

        }
        s_main=s_str[j]*check_turning(xL, pL, xR, pR,1);
        n_main=n_main+n_str[j];

      }
      else {//if the subtree encounters turning;:w
        s_main=0;
      }
      alpha_main=alpha_str[jix_close];
      na_main=na_str[jix_close];


      j+=1;

    }
    memcpy(x,x_main,arr_size);
    hmc_accepts+=(1.0*t_main);
    avg_steps+=1.0*step_av;
    avg_disp+=fabs(1.0*t_main);
    avg_hmcacc+=1.0*(alpha_main/na_main);
    free(crec);
//    printf("alpha_main=%f,na_main=%f",alpha_main,na_main);
    return (alpha_main/na_main);
    


}

