#include "global.h"
static int *t_str;
static double *x_diff;
static double **xb, **pb;
static double *xL,*xR, *pL, *pR;
static double **x_str; 
static double *x_main;
static int n_main,s_main;
static double *n_str; //largeish
static int *s_str; //largeish 
static int maxD;
static size_t arr_size;

void calculate_forces(double *theta, double *force);
int  check_turning(double *xb, double *pb, double *x, double *p, int v){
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
double calculate_energy(double *theta, double *mom,int recalc);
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
    int i;
    for(i=0; i<JMAX; i++){
        xb[i] = (double*)malloc(arr_size);
        pb[i] = (double*)malloc(arr_size);
        //x_str[i] = (double*)malloc(arr_size);
    }

}
void nuts_free(){
    return;
}
double nuts_evol(double eps){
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
    size_t arr_size = nf_tot*sizeof(double);
    double nrec; double *crec; int srec;
    double energy;
    double maxD=1000; //bs bro
    int t_main;
    int t_curr=0;
    int trec;
    int recalc=1;
    int vold=0;
    generate_momenta();

    x= theta;
    p= mom;
                      //
    n_main=s_main=1;
    t_main=0;
    memcpy(x_main,x,arr_size);
    memcpy(xL,x,arr_size);
    memcpy(xR,x,arr_size);
    memcpy(pL,p,arr_size);
    memcpy(pR,p,arr_size);

    logu = sample_logu(x, p); //slice, god knows why
    energy=calculate_energy(x,p,1);
  //  printf("logu=%f, energy=%f\n",logu,energy);
   // printf("x[0]=%f,p[0]=%f\n",x[0],p[0]);
    //imagine there is a boundary array
    j=0;
    while (s_main==1){
        v= 2*(int)(2.0*genrand64_real2())-1;
        //printf("j=%d (tree depth),v=%d\n",j,v);
        assert(j<JMAX);
        recalc=1;
        for(lix=0; lix < (1<<j); lix++){
            //printf("leaf=%d\n",lix);
            lixp1=lix+1;
            leapfrog_step(x,p,v*eps,recalc);
            if(recalc==1)
              recalc=0;
            t_curr+=1;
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
            //        printf("%d ",(1<<jix));
                    //do all sorts of things one does when subtrees close
                    jix_close=jix;
                    if(jix>0){
                        if (genrand64_real2() >(nrec/n_str[jix-1])){
                            crec=x_str[jix-1];
                            trec=t_str[jix-1];

                        }
                        else {
                            ;
                            //other wise crec=x;
                        }
                        srec=srec*check_turning(xb[jix],pb[jix],x,p, v);
                        nrec = nrec + n_str[jix-1];
                    }
                    else{//trivial zero length subtrees
                        crec=x;
                        energy = calculate_energy(x,p,0);
                        nrec = (logu+energy<0);
                        srec = (maxD-logu -energy>=0);
                        trec=t_curr;
                        //printf("energy= %f, nrec=%f, srec=%d",energy,nrec,srec);
                    }


                }
                else 
                    break;
            }
           // printf("\n");
            n_str[jix_close]= nrec;
            s_str[jix_close]= srec;
            x_str[jix_close]= crec;
            t_str[jix_close]= trec;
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
            }
            else{
                memcpy(xL,x,arr_size);
                memcpy(pL,p,arr_size);

            }
            s_main=s_str[j]*check_turning(xL, pL, xR, pR,1);
            n_main=n_main+n_str[j];

        }
        else {//if the subtree encounters turning;:w
            s_main=0;
        }

        j+=1;

    }
    memcpy(x,x_main,arr_size);
    hmc_accepts+=(1.0*t_main);
    return 0;


}

