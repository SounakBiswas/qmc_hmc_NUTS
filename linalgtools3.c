#include "global.h"

/***********************************************************************************************/
void displaymat(double *A,int n){
  int i,j;
  double uu,dd,ud,du;
  uu=A[0];
  dd=A[3];
  ud = A[2];
  du= A[1];
  printf("\n");
  for(i=0; i<n; i++){
    for(j=0; j<n; j++)
      printf("%le ",A[i+j*n]);
    printf("\n");
  }
  double occ= (2*(1-uu)*(1-dd) -2*ud*du -(1-uu +1-dd) +1);
  double sz = ( (1-uu +1-dd) -2 *(1-uu)*(1-dd) +2*ud*du);
  double sx = -ud  -du + 2 *ud*du +2*(1-uu)*dd;
//  printf("occ=%f,sz=%f,sx=%f\n",occ,sz,sx);
}
void displaymatD(double *A,int n){
  int i,j;
  printf("\n");
  for(i=0; i<n; i++){
    printf("%.16le ",A[i]);
    printf("\n");
  }

}

/*calling dsyev subroutine to diagonalize matrix x of dimension y. The array xeigenval[] would
  contain the eigenvalues and the array xeigenvec[] would contain the eigenvectors. dsyev implimentation of lapack
  is used for our case*/
void qr_w(double *U, double *S, double *tau, int *jpvt, int N) {
  double *work = NULL;
  int lwork, info, ldvt;
  //	printf("svd %d %d %d \n", M,N,ldvt);
  int i,j;
  for(i=0; i<N; i++)
    jpvt[i]=0;

  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dgeqp3_ ( &N , &N , U, &N, jpvt, tau, work,  &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dgeqp3_ ( &N , &N , U, &N, jpvt, tau, work,  &lwork, &info);
  free(work);

  //memcpy(V , U , N*N*sizeof(double));
  for(i=0; i<N; i++){
    j=(i+1);
    S[i]=U[i+i*N];
    //memset(&V[j+i*N],0,(N-j)*sizeof(double));
    for(j=i; j<N; j++)
      U[i+j*N]/=S[i];
  }
  //permute
  int fwd=0;
  //dlapmt_(&fwd,&N,&N,V,&N,jpvt);
  //permute
}

void make_q(double *U, double *tau, int N){
  double *work;
  int lwork;
  int info;
  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dorgqr_(&N, &N, &N, U, &N, tau, work, &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dorgqr_ (&N, &N, &N, U, &N, tau, work, &lwork, &info);
  free(work);

}

void diagonaliseA(double *x, int y, double *xeigenval, double *xeigenvec) {


  double *work = NULL;
  int lwork, info;

  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dsyev_("V", "U", &y, x, &y, xeigenval, work, &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dsyev_("V", "U", &y, x, &y, xeigenval, work, &lwork, &info);

  int i;

  for (i = 0; i < y*y; i++) {
    xeigenvec[i] = x[i];
  }
  free(work);


}
void diagonalise_e(double *x, int y, double *xeigenval, double *xeigenvec) {


  double *work = NULL;
  int lwork, info;

  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dsyev_("N", "U", &y, x, &y, xeigenval, work, &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dsyev_("N", "U", &y, x, &y, xeigenval, work, &lwork, &info);

  int i;

  for (i = 0; i < y*y; i++) {
    xeigenvec[i] = x[i];
  }
  free(work);


}

void diagonalise(double *x, int y, double *xeigenval, double *xeigenvec) {


  double *work = NULL;
  int lwork, info;
  double* xeigenvalim;
  xeigenvalim=(double *)malloc(y*sizeof(double));

  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dgeev_("N", "N", &y, x, &y, xeigenval, xeigenvalim, xeigenvec, &y, xeigenvec, &y, work, &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dgeev_("N", "N", &y, x, &y, xeigenval, xeigenvalim, xeigenvec, &y, xeigenvec, &y, work, &lwork, &info);

  int i;
  for(i=0;i<y;i++)
    xeigenval[i]=sqrt(xeigenvalim[i]*xeigenvalim[i]+xeigenval[i]*xeigenval[i]);
  free(xeigenvalim);

  free(work);


}

void permute_rows(int iffwd, int *jpvt, double *mat, int dim){
  dlapmr_(&iffwd, &dim, &dim, mat, &nsites,jpvt);
}
void permute_cols(int iffwd, int *jpvt, double *mat, int dim){
  dlapmt_(&iffwd, &dim, &dim, mat, &nsites,jpvt);
}

void matrix_multiply(double* matrixA, double*matrixB, double* matrixC, int dim){
  //mtime1=clock();
  //matrixC[0]=matrixC[1]=matrixC[2]=matrixC[3]=0;
  matrixC[0]=matrixA[0]*matrixB[0]+matrixA[2]*matrixB[1];
  matrixC[1]=matrixA[1]*matrixB[0]+matrixA[3]*matrixB[1];
  matrixC[2]=matrixA[0]*matrixB[2]+matrixA[2]*matrixB[3];
  matrixC[3]=matrixA[1]*matrixB[2]+matrixA[3]*matrixB[3];

  //for(i=0; i<2; i++){
  //  for(j=0; j<2; j++){
  //    matrixC[i+j*dim]=0;
  //    for(k=0; k<2; k++)
  //      matrixC[i+j*dim] +=  matrixA[i+k*dim]*matrixB[k+j*dim];
  //  }
  //}
  //mtime2+=(clock()-mtime1);
}
void matrix_multiply_tr(double* mattr, double*matfull, char dir, char iftransp,  int dim){
  double alpha=1.0;
  char uplo='U';
  char unit ='U';
  dtrmm_( &dir, &uplo, &iftransp, &unit,  &dim, &dim, &alpha, mattr, &dim, matfull, &dim );

}
void matrix_multiply_TN(double* matrixA,double*matrixB,double* matrixC,int dim){
  double alpha=1.0;
  double beta=0.0;
  dgemm_("T", "N", &dim, &dim, &dim,&alpha, matrixA, &dim,matrixB, &dim, &beta,matrixC, &dim);

}
void matrix_multiply_TT(double* matrixA,double*matrixB,double* matrixC,int dim){

  int i,j,k;
  //mtime1=clock();

  for(i=0; i<2; i++){
    for(j=0; j<2; j++){
      matrixC[i+j*dim]=0;
      for(k=0; k<2; k++)
        matrixC[i+j*dim] +=  matrixA[k+i*dim]*matrixB[j+k*dim];
    }
  }
  //mtime2+=(clock()-mtime1);
}
void matrix_multiply_NT(double* matrixA,double*matrixB,double* matrixC,int dim){
  double alpha=1.0;
  double beta=0.0;
  dgemm_("N", "T", &dim, &dim, &dim,&alpha, matrixA, &dim,matrixB, &dim, &beta,matrixC, &dim);

}
void operation_c_plusequal_atbt(double* matrixA,double*matrixB,double* matrixC,int dim){//beta=1,matrices transposed.
  //mtime1=clock();
  double alpha=1.0;
  double beta=1.0;
  int i,j,k;
//  dgemm_("T", "T", &dim, &dim, &dim,&alpha, matrixA, &dim,matrixB, &dim, &beta,matrixC, &dim);
  for(i=0; i<2; i++){
    for(j=0; j<2; j++){
      for(k=0; k<2; k++)
        matrixC[i+j*dim] +=  matrixA[k+i*dim]*matrixB[j+k*dim];
    }
  }
  //mtime2+=(clock()-mtime1);

}

void matrix_multiply_diagL(double *diag, double *matrixA, int dim){
  int i,j;
  int inc=1;
  for(i=0;i<dim;i++){
    for(j=0;j<dim;j++)
      matrixA[i+j*dim]=matrixA[i+j*dim]*diag[i];



  }



}
void matrix_multiply_diagR(double *matrixA,double *diag, int dim){
  int i,j;
  int inc=1;
  for(i=0;i<dim;i++){
    for(j=0;j<dim;j++)
      matrixA[i+j*dim]=matrixA[i+j*dim]*diag[j];
  }
}
void matrix_multiply_diagL_opl(double *diag, double *matrixA, double *result, int dim){
  //int i,j;
  //int inc=1;
  //for(i=0;i<dim;i++){
  //  for(j=0;j<dim;j++)
  //    result[i+j*dim]=matrixA[i+j*dim]*diag[i];
  //}
  result[0]=diag[0]*matrixA[0];
  result[1]=diag[1]*matrixA[1];
  result[2]=diag[0]*matrixA[2];
  result[3]=diag[1]*matrixA[3];
}
void matrix_multiply_diagR_opl(double *matrixA,double *diag,  double *result, int dim){
  result[0]=matrixA[0]*diag[0];
  result[1]=matrixA[1]*diag[0];
  result[2]=matrixA[2]*diag[1];
  result[3]=matrixA[3]*diag[1];
}

void invert_diag_matrix(double *A,int dim){
  int i;
  for(i=0; i<dim; i++)
    A[i]=1.0/A[i];

}
void invert_matrix2(double *A,int dim){
  //mtime1=clock();
  double *work = NULL;
  int lwork, info;
  int *ipiv;
  ipiv=(int*)malloc(dim*sizeof(int));

  dgetrf_(&dim,&dim,A,&dim,ipiv,&info);
  work = (double *)malloc(1*sizeof(double));
  lwork = -1;
  dgetri_(&dim, A, &dim, ipiv,  work, &lwork, &info);
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dgetri_(&dim, A, &dim, ipiv,  work, &lwork, &info);
  free(work);
  free(ipiv);
  //mtime4+=(clock()-mtime1);


}
void invert_matrix(double *A,int dim){
  //mtime1=clock();
  double det = A[0]*A[3]-A[1]*A[2];
  double temp;
  temp=A[0];
  A[0]=A[3]/det;
  A[3]=temp/det;
  A[1]=-A[1]/det;
  A[2]=-A[2]/det;


  //mtime4+=(clock()-mtime1);


}
void wrap_LU( double *A, int *ipiv, int dim){
  int info;
  dgetrf_(&dim,&dim,A,&dim,ipiv,&info);

}

void solve_from_LU(char transpose, double *A, int *ipiv, double *B, int nsites){
  int info;
  dgetrs_(&transpose, &nsites, &nsites, A, &nsites, ipiv, B, &nsites, &info);
}
void svd2(double *mat,int M,int N,double *U,double *S,double *VT) {
//  mtime7=clock();
  //mtime1=clock();
  long double e,f,g,h,gamma,beta,t1,t2,t3,t4,cbeta,sbeta,cgamma,sgamma;
  e=0.5*(mat[0]+mat[3]);
  f=0.5*(mat[0]-mat[3]);
  g=0.5*(mat[1]+mat[2]);
  h=0.5*(mat[2]-mat[1]);
  t1=atan2l(g,f);
  t2=atan2l(h,e);
  gamma=0.5*(t1+t2);
  beta=0.5*(t2-t1);
  t3=sqrtl(e*e+h*h);
  t4=sqrtl(f*f+g*g);
  S[0]=t3+t4;
  S[1]=t3-t4;
  cbeta=cosl(beta);
  sbeta=sinl(beta);
  cgamma=cosl(gamma);
  sgamma=sinl(gamma);
  U[0]=U[3]=cbeta;
  U[2]=sbeta;U[1]=-U[2];
  //U[0]*=-1; U[1]*=-1;
  VT[0]=VT[3]=cgamma;
  VT[2]=sgamma;VT[1]=-VT[2];
  //VT[0]*=-1; VT[2]*=-1;
  //printf("exact results\n");
  //displaymat(U,2);
  //displaymatD(S,2);
  //displaymat(VT,2);
  //svd2(mat,2,2, U,S,VT);
  //printf("lapack results\n");
  //displaymat(U,2);
  //displaymatD(S,2);
  //displaymat(VT,2);
  //getchar();
  //displaymat(mat,2);
  //matrix_multiply_diagL(S,VT,2);
  //matrix_multiply(U,VT,temp_mat0,2);
  //displaymatD(S,2);
  //printf("%.16le %.16le",t3,t4);

}
void svd(double *mat,int M,int N,double *U,double *S,double *VT) {
  double r,a,b,c,s;
  double csr, csl, snr, snl;
  double f,g,h;
  a=mat[0];
  b=mat[1];
  r=hypot(a,b);
  s=-b/r; c = a/r;
  f=c*a-s*b;
  //printf("%f\n",s*a+c*b);
  g= c*mat[2]-s*mat[3];
  h= s*mat[2]+c*mat[3];
  dlasv2_(&f, &g, &h, &S[1], &S[0], &snr, &csr, &snl, &csl );
  U[0]=U[3]=csl;
  U[1]=snl; U[2]=-snl;
  U[0]=U[3]=c*csl+s*snl;
  U[1]= -s*csl+c*snl;
  U[2]=-U[1];

  //U[3]=s*ssl-s*snl


  VT[0]=VT[3]=csr;
  VT[1]=-snr; VT[2]=snr;
  //printf("exact results\n");
  //displaymat(U,2);
  //displaymatD(S,2);
  //displaymat(VT,2);
  //svd3(mat,2,2, U,S,VT);
  //printf("lapack results\n");
  //displaymat(U,2);
  //displaymatD(S,2);
  //displaymat(VT,2);
  //getchar();
}


  


//wrapper to lapack
void svd3(double *mat,int M,int N,double *U,double *S,double *VT) {
//  mtime7=clock();
  //mtime1=clock();

  double *work = NULL;
  int lwork, info, ldvt;
  ldvt=(M<N)?M:N;
  int *iwork;
  //	printf("svd %d %d %d \n", M,N,ldvt);

  work = (double *)malloc(1*sizeof(double));
  iwork = (int *)malloc(8*ldvt*sizeof(int));
  lwork = -1;
  dgesvd_( "S", "S", &M, &N, mat, &M, S, U, &M, VT, &ldvt, work, &lwork,&info);
  //dgesdd_( "S", &M, &N, mat, &M, S, U, &M, VT, &ldvt, work, &lwork,iwork,&info );
  //	printf("I am alive \n");
  lwork = work[0];
  free(work);
  work = (double *)malloc(lwork*sizeof(double));
  dgesvd_( "S", "S", &M, &N, mat, &M, S, U, &M, VT, &ldvt, work, &lwork,&info );
  //dgesdd_( "S", &M, &N, mat, &M, S, U, &M, VT, &ldvt, work, &lwork,iwork,&info );
  free(work);
  free(iwork);

 //mtime8=(clock()-mtime7);
  //mtime3+=(clock()-mtime1);

}

/***********************************************************************************************/
