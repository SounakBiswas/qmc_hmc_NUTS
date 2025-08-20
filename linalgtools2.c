#include "global.h"

/***********************************************************************************************/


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
  int i,j,k;
  //mtime1=clock();

  for(i=0; i<2; i++){
    for(j=0; j<2; j++){
      matrixC[i+j*dim]=0;
      for(k=0; k<2; k++)
        matrixC[i+j*dim] +=  matrixA[i+k*dim]*matrixB[k+j*dim];
    }
  }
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
  int i,j;
  int inc=1;
  for(i=0;i<dim;i++){
    for(j=0;j<dim;j++)
      result[i+j*dim]=matrixA[i+j*dim]*diag[i];
  }
}
void matrix_multiply_diagR_opl(double *matrixA,double *diag,  double *result, int dim){
  int i,j;
  int inc=1;
  for(i=0;i<dim;i++){
    for(j=0;j<dim;j++)
      result[i+j*dim]=matrixA[i+j*dim]*diag[j];
  }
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

//wrapper to lapack
void svd(double *mat,int M,int N,double *U,double *S,double *VT) {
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
  //mtime3+=(clock()-mtime1);

}

/***********************************************************************************************/
