extern double ddot_(int *N, double *x,int *incx, double *y, int *incy );

extern void  dlasv2_(double *, double *, double *, double *, double *, double *nl, double *sl, double *nr,double *csr );
extern void  dgetrs_(char *transp, int *N, int *NRHS, double *A, int *lda, int *ipiv, double *B, int *ldb, int *info);
extern void dsyev_(char *jobz, char *uplo, int *n, double *a, int *lda,
	double *w, double *work, int *lwork, int *info);
extern void dgeev_(char *jobvl, char *jobvr, int* n, double *a, int*lda, double * wr, double * wi, double *vl, int* ldvl, double *vr, int *ldvr, double *work, int *lwork, int *info);

extern void  dtrmm_( char *dir, char *uplo, char *iftransp, char *unit,  int *M, int *N, double *alpha, double *A, int *lda, double *B, int *ldb );
extern void  dorgqr_ (int *M, int *N, int *K, double *mat, int *lda, double *tau, double *work, int *lwork, int *info);
extern void  dlapmt_(int *fwd,int *M,int *N,double *R,int *K,int *jpvt);
extern void  dlapmr_(int *fwd,int *M,int *N,double *R,int *K,int *jpvt);
extern void  dgeqp3_ ( int *M , int *N , double *mat, int *lda, int *jpvt, double *tau, double *work,  int *lwork, int *info);

extern void dgesvd_( char* jobu, char* jobvt, int* m, int* n, double* a,
                int* lda, double* s, double* u, int* ldu, double* vt, int* ldvt,
                double* work, int* lwork, int* info );
extern void dgesdd_( char* jobu, int* m, int* n, double* a,
                int* lda, double* s, double* u, int* ldu, double* vt, int* ldvt,
                double* work, int* Lwork,int *lwork, int* info );
extern void dgemm_(char * transa, char * transb, int * m, int * n, int * k,
                  double * alpha, double * A, int * lda,
		                double * B, int * ldb, double * beta,
				              double *, int * ldc);
extern void dscal_(int *N, double* k,double *a, int * incx);
extern void dcopy_(int *N, double* k1, int * incx,double *k2, int * incy);
extern void dgetri_(int *N, double * A, int *lda, int *ipiv, double *work, int *lwork, int *info);
extern void dgetrf_(int *M, int *N, double * A, int *lda, int *ipiv,  int *info);
extern void daxpy_(int *n, double *a, double *x, int *incx, double *y, int *incy);
