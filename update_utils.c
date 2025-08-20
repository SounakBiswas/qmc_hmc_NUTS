#include "global.h"
void make_UDV_R2L(int recalc_step, double **partial_prod0, double *temp_mat){
  t6=clock();

  int site;
  for(site=0; site<nsites; site++){
    matrix_multiply(partial_prod0[site], UR[site][recalc_step-1], temp_mat, 2);
    matrix_multiply_diagR(temp_mat, SR[site][recalc_step-1], 2);
    svd(temp_mat, 2, 2, UR[site][recalc_step], SR[site][recalc_step],partial_prod0[site]);
    matrix_multiply(partial_prod0[site], VR[site][recalc_step-1], VR[site][recalc_step], 2);
    setToId(partial_prod0[site],2);

  }
  t7+= (clock()-t6);

}
void make_UDV_L2R(int recalc_step, double **partial_prod0, double *temp_mat){
  t6=clock();

  int site;
  for(site=0; site<nsites; site++){

    matrix_multiply(VL[site][recalc_step+1],partial_prod0[site],temp_mat,2);
    matrix_multiply_diagL(SL[site][recalc_step+1],temp_mat,2);
    svd(temp_mat,2,2,partial_prod0[site],SL[site][recalc_step],VL[site][recalc_step]);
    matrix_multiply(UL[site][recalc_step+1],partial_prod0[site],UL[site][recalc_step],2);
    setToId(partial_prod0[site],2);

  }
  t7+= (clock()-t6);

}
void recalcG(int recalc_step, double **G, double *temp, double *ut, double *st, double *vt ){
  t6=clock();
  int site;
  int ix;
  //printf("recalc, step=%d\n",recalc_step);
  for (site=0; site<nsites; site++){ 
    matrix_multiply( VR[site][recalc_step], UL[site][recalc_step], temp ,2);
    matrix_multiply_diagL(SR[site][recalc_step],temp,2);
    matrix_multiply_diagR(temp, SL[site][recalc_step],2);
    operation_c_plusequal_atbt(UR[site][recalc_step], VL[site][recalc_step], temp, 2);
    svd(temp, 2, 2,ut,st,vt);
    for (ix=0; ix<2; ix++){
      st[ix]=1.0/st[ix];
    }
    matrix_multiply_TT(ut, UR[site][recalc_step], temp, 2);
    matrix_multiply_diagL(st, temp,2);
    //reuse storage ut in the next line
    matrix_multiply_TT(VL[site][recalc_step], vt, ut, 2);
    matrix_multiply(ut, temp, G[site],2);

  }
  t7+= (clock()-t6);
}
void wrapG_L2R_site(double *exp_diag, double *exp_offd, double *temp1, double *temp2, double *G) {
  matrix_multiply_diagL_opl(exp_diag,exp_offd,temp1,2);
  matrix_multiply(G,temp1,temp2,2);
  invert_matrix(temp1,2);
  matrix_multiply(temp1,temp2,G,2);

}
void wrapG_R2L_site(double *exp_diag, double *exp_offd, double *temp1, double *temp2, double *G) {
  matrix_multiply_diagL_opl(exp_diag,exp_offd,temp1,2);
  matrix_multiply(temp1,G,temp2,2);
  invert_matrix(temp1,2);
  matrix_multiply(temp2,temp1,G,2);

}
void setToZero(double *a, int dim){
  int i;
  for(i=0; i<dim*dim; i++)
    a[i]=0;
}
void setToZeroD(double *a, int dim){
  int i;
  for(i=0; i<dim; i++)
    a[i]=0;
}
void setToId(double *a, int dim){
  int i;
  for(i=0; i<dim*dim; i++)
    a[i]=0;
  for(i=0; i<dim; i++)
    a[i+i*dim]=1;
}
void setToIdD(double *a, int dim){
  int i;
  for(i=0; i<dim; i++)
    a[i]=1;
}
void setToDiag(double *a,double *d, int dim){
  int i;
  for(i=0; i<dim*dim; i++)
    a[i]=0;
  for(i=0; i<dim; i++)
    a[i+i*dim]=d[i];
}


void construct_expdiag(int tau_step,  double **exp_diag, double *x_is, double *x_ps){
  int bond,site0,site1,sign0,sign1;
  for(site0=0; site0<nsites; site0++){
      //exp_diag[site0][0]=sqrt_2u_dtau*x_pr[tau_step+site0*ntau];
      exp_diag[site0][0]=0;//sqrt_2u_dtau*x_pr[tau_step+site0*ntau];
  }
  for(bond=0; bond<nbonds; bond++){
      site0=bond2site[bond+0*nbonds];
      site1=bond2site[bond+1*nbonds];
      sign0 = bond2site_sign[bond+0*nbonds];
      sign1 = bond2site_sign[bond+1*nbonds];
      exp_diag[site0][0]+=sign0*x_is[tau_step+bond*ntau];
      exp_diag[site1][0]+=sign1*x_is[tau_step+bond*ntau];

  }
  for(site0=0; site0<nsites; site0++){
      exp_diag[site0][0]=exp(sqrt_dtau*exp_diag[site0][0]+sqrt_2u_dtau*x_pr[tau_step+site0*ntau]);
      exp_diag[site0][1]=1.0/exp_diag[site0][0];
  }

}
double calcdetGi(int recalc_step, double *temp, double *ut, double *st, double *vt ){
  int site;
  int ix;
  //printf("recalc, step=%d\n",recalc_step);
  double logdetGi=0.0;
  for (site=0; site<nsites; site++){ 
    matrix_multiply( VR[site][recalc_step], UL[site][recalc_step], temp ,2);
    matrix_multiply_diagL(SR[site][recalc_step],temp,2);
    matrix_multiply_diagR(temp, SL[site][recalc_step],2);
    operation_c_plusequal_atbt(UR[site][recalc_step], VL[site][recalc_step], temp, 2);
    svd(temp, 2, 2,ut,st,vt);

    for (ix=0; ix<2; ix++){
      //printf("%f %f\n",st[ix],log(st[ix]));
      logdetGi+= log(st[ix]);
    }
  }
  return logdetGi;
}
