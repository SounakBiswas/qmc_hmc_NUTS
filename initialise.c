#include "global.h"
void allocate_matrix_storage();
void free_arrays();
//void init_aux_sums(){
//  int site,tau,bix;
//  double xpr,xis;
//  int bond, sign;
//
//  for(tau=0; tau<ntau; tau++){
//    for (site=0; site<nsites; site++){
//      aux_sumb[tau+site*ntau]=0;
//      for(bix=0; bix<sitecoord; bix++){
//        bond = bond_of_site[site+bix*nsites];
//        sign = bond_of_site_sign[site+bix*nsites];
//        aux_sumb[tau+site*ntau]+=sign* x_is[tau + bond*ntau];
//      }
//    }
//  }
//}
void initialize(){
  int seed=SEED;
  init_genrand64(seed);

  int i,j,k;
  int p,q;
  temp=TEMP;
  beta=1.0/temp;
  dtau=DTAU;
  delt=DELT*sqrt(2.0);
  maxtsteps=MAXTSTEPS;
  proju=PROJU;
  tfim_gamma=GAMMA;
  jising=JISING;
  sqrt_dtau = sqrt(dtau);
  sqrt_2u_dtau = sqrt(2.0*dtau*proju);
  nbin=NBIN;
  nsweep=NSWEEP;
  ione=1;
  onebyroot2=1.0/sqrt(2);



  lx=LX; ly=LY; 
  nsites=NSITES; nsites2=nsites*nsites;
  tau_max = TAU_MAX ;
  twodt= 2.0 *delt;
  halfdt= 0.5 *delt;

  nwrap=NWRAP;
  ntau = (int)(beta/dtau);
  printf("ntau =%d\n",ntau);
  ntotal = ntau *nsites;
  nrecalc= ntau/nwrap + (ntau%nwrap!=0);
  printf("nrecalc =%d\n",nrecalc);
  stab_locs = (int*) malloc((nrecalc+1)*sizeof(int));
  int ix=0;
  stab_locs[ix]=-1;
  ix+=1;
  for(i=0; i<ntau;i++){
    if (i%nwrap==nwrap-1 ){
      stab_locs[ix]=i;
      ix++;
    }
  }
  if(stab_locs[ix-1]!=ntau-1){
    stab_locs[ix]=ntau-1;
    assert(ix==nrecalc);
  }
  else{
    assert(ix==nrecalc+1);
  }


  //make_lattice_square();
  make_lattice_triangle();
  nf_b=nbonds*ntau;
  nf_s=nsites*ntau;
  nf_tot = nf_b + nf_s;
  theta = (double*) malloc(nf_tot*sizeof(double));
  theta_copy = (double*) malloc(nf_tot*sizeof(double));
  mom = (double*) malloc(nf_tot*sizeof(double));
  mom_copy = (double*) malloc(nf_tot*sizeof(double));
  force= (double*) malloc(nf_tot*sizeof(double));
  //helper pointers
  x_is = theta;
  x_pr = theta+nf_b;
  x_is_copy = theta_copy;
  x_pr_copy = theta_copy+nf_b;

  p_is = mom;
  p_pr = mom+nf_b;
  p_is_copy = mom_copy;
  p_pr_copy = mom_copy+nf_b;

  force_is = force;
  force_pr = force+nf_b;
  //force_pr = (double *) malloc (nf_s * sizeof(double));
  //x_pr = (double *) malloc (nf_s * sizeof(double));
  //x_pr_copy = (double *) malloc (nf_s * sizeof(double));
  //p_pr = (double *) malloc (nf_s * sizeof(double));
  //p_pr_copy = (double *) malloc (nf_s * sizeof(double));
  //force_pr = (double *) malloc (nf_s * sizeof(double));

  //x_is = (double *) malloc (nf_b * sizeof(double));
  //x_is_copy = (double *) malloc (nf_b * sizeof(double));
  //p_is = (double *) malloc (nf_b * sizeof(double));
  //p_is_copy = (double *) malloc (nf_b * sizeof(double));
  //force_is = (double *) malloc (nf_b * sizeof(double));

  //force_is = (double *) malloc (nf_b * sizeof(double));

  random_normal_vector(theta, nf_tot, 0, 1);
  printf("%f",theta[0]);
//  int_aux_sums();




  exp_offd = (double *)malloc(4*sizeof(double));
  exp_diag = (double **)malloc(nsites*sizeof(double*));
  for(i=0; i<nsites; i++)
    exp_diag[i]=(double*)malloc(2*sizeof(double));
  double gt= dtau*tfim_gamma;
  exp_offd [0] = cosh (gt);
  exp_offd [1] = sinh (gt);
  exp_offd [2] = sinh (gt);
  exp_offd [3] = cosh (gt);

  int site;
  printf("nrecalc = %d \n",nrecalc);



  allocate_matrix_storage();

  szsz_nn=0;
  for(site=0; site<nsites; site++){
    site_occ[site]=0;
  }
  chi_sz_eq=chi_sz_eq_bin=0;
  chi_psi_eq=chi_psi_eq_bin=0;
  benergy =  benergy_bin = 0;

  //file pointers
  sprintf(binfname,"./outfiles/bin_lx%d_gamma%.3f_dtau%.3f_temp%.3f_proju%.3f_nwrap%d_seed%d.dat",lx,tfim_gamma,dtau,temp,proju,nwrap,FNUM);
  sprintf(autofname,"./outfiles/auto_lx%d_gamma%.3f_dtau%.3f_temp%.3f_proju%.3f_nwrap%d_seed%d.dat",lx,tfim_gamma,dtau,temp,proju,nwrap,FNUM);
  sprintf(binoccfname,"./outfiles/binocc_lx%d_gamma%.3f_dtau%.3f_temp%.3f_proju%.3f_nwrap%d_seed%d.dat",lx,tfim_gamma,dtau,temp,proju,nwrap,FNUM);

}

void allocate_matrix_storage(){
  // allocate USV mats;
  int i,j,site;
  UL =  (double***) malloc (nsites * sizeof(double**));
  VL =  (double***) malloc (nsites * sizeof(double**));
  SL =  (double***) malloc (nsites * sizeof(double**));
  UR =  (double***) malloc (nsites * sizeof(double**));
  VR =  (double***) malloc (nsites * sizeof(double**));
  SR =  (double***) malloc (nsites * sizeof(double**));
  partial_prod1 = (double **)malloc(nsites*sizeof(double*));
  partial_prod0 = (double **)malloc(nsites*sizeof(double*));
  temp_mat0 = (double*)malloc(4*sizeof(double));
  temp_mat1 = (double*)malloc(4*sizeof(double));
  temp_mat2 = (double*)malloc(4*sizeof(double));
  temp_diag_mat0 = (double*)malloc(2*sizeof(double));
  Green_func = (double **)malloc(nsites*sizeof(double*));
  Green_func_backup = (double **)malloc(nsites*sizeof(double*));

  for (site=0; site<nsites; site++){
    UL[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    VL[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    SL[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    UR[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    VR[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    SR[site] = (double **) malloc ((nrecalc+1)*sizeof(double*));
    partial_prod1[site] = (double *) malloc(4*sizeof(double));
    partial_prod0[site] = (double *) malloc(4*sizeof(double));
    Green_func[site] = (double *) malloc(4*sizeof(double));
    Green_func_backup[site] = (double *) malloc(4*sizeof(double));
    for(j=0; j<=nrecalc; j++){
      UL[site][j]= (double *)malloc(4*sizeof(double));
      VL[site][j]= (double *)malloc(4*sizeof(double));
      SL[site][j]= (double *)malloc(2*sizeof(double));
      UR[site][j]= (double *)malloc(4*sizeof(double));
      VR[site][j]= (double *)malloc(4*sizeof(double));
      SR[site][j]= (double *)malloc(2*sizeof(double));

    }

  }
  for (i=0; i<nsites; i++){
    setToId(UR[i][0], 2);
    setToId(VR[i][0], 2);
    setToIdD(SR[i][0], 2);
    setToId(UL[i][nrecalc], 2);
    setToId(VL[i][nrecalc], 2);
    setToIdD(SL[i][nrecalc], 2);
    setToId(partial_prod0[i], 2);
  }
}

void free_arrays(){
  // allocate USV mats;
  int i,j,site;

  for (site=0; site<nsites; site++){
    for(j=0; j<nrecalc; j++){
      free(UL[site][j]);
      free(VL[site][j]);
      free(SL[site][j]);
      free(UR[site][j]);
      free(VR[site][j]);
      free(SR[site][j]);

    }
    free(UL[site]); 
    free(VL[site]); 
    free(SL[site]); 
    free(UR[site]); 
    free(VR[site]); 
    free(SR[site]); 
    free(partial_prod1[site]); 
    free(partial_prod0[site]); 
    free(Green_func[site]); 

  }



  //lattice arrays
  free(bond_of_site);
  free(bond_of_site_sign);
  free(bond2site);
  free(bond2site_sign);
  free(UL); 
  free(VL); 
  free(SL); 
  free(UR); 
  free(VR); 
  free(SR); 
  free(partial_prod1); 
  free(partial_prod0); 
  free(temp_mat0);  
  free(temp_mat1);  
  free(temp_mat2);  
  free(temp_diag_mat0); 
}
