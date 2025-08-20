#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "linalgtools.h"
#include "functions.h"
#include "blas_and_lapack.h"
#include <float.h>
#include "update_utils.h"
#include "time.h"
//model parameter
#define LX 24
#define LY LX
#define NSITES (LX*LY)
#define TEMP 0.2000
#define GAMMA 0.8000
#define JISING 1.0000// Ising exchange
#define NWRAP 5
#define SEED 9
#define FNUM 2

//fermion mc parameters
#define DTAU 0.05
#define PROJU 2.0000
#define DELT 0.1
#define MAXTSTEPS 40

//mc parameters
#define NSWEEP 50
#define NBIN 5000
#define TAU_MAX 1000

#define JMAX 20
#define NUTS_MAXD 500

extern int *aux_sumb;
extern int *aux_sums;
extern int *stab_locs;
extern int tau_max;
extern int lx,ly,nsites,nbonds,nsites2;
extern int nf_b, nf_s,nf_tot;
extern int sitecoord;
extern int *bond_of_site;
extern int *bond_of_site_sign;
extern int *bond2site;
extern int *bond2site_sign;
extern int slat[NSITES];
extern double hmc_accepts;
extern double avg_steps;
extern double avg_disp;
extern double avg_hmcacc;

extern char left, right;
extern int nbin, nsweep, nwrap, nrecalc;
extern double temp,beta;
extern double  tfim_gamma, proju, dtau, jising;
extern int ntau, ntotal;

extern double  hs_gamma[4];
extern double  hs_eta[4];
extern double exp_sqrt_utau_eta[4];
extern double exp_sqrt_jtau_eta[4];

//USV matrices for each site
extern double *** UR, ***VR, ***SR;
extern double *** UL, ***VL, ***SL;
extern double *** U, ***V, ***S;
extern double **partial_prod1, **partial_prod0;
extern double **Green_func;


extern int forward,backward;
extern char left, right, notransp, transp;
extern double *exp_offd;
extern double **exp_diag;

extern double *temp_mat0, *temp_mat1, *temp_mat2;
extern double **Green_func_backup;
extern double *temp_diag_mat0;

extern double szsz_nn;
extern double site_occ[NSITES];

extern char autofname[250],cumfname[250],binfname[250],binoccfname[250];

extern double nattempts,nflips;
extern double cosqr[3];
extern double sinqr[3];
extern double chi_sz_eq, chi_psi_eq;
extern double chi_sz_eq_bin, chi_psi_eq_bin;
extern double benergy, benergy_bin;
extern double sxtot, sxtot_bin;
extern double prec,prec_steps;

extern double *theta,*theta_copy;
extern double *mom,*mom_copy;
extern double *force;
extern double *x_is, *x_is_copy; //ising hs fields
extern double *x_pr, *x_pr_copy; // projector hs fields
extern double *p_is, *p_is_copy; //momentum for ising hs fields
extern double *p_pr, *p_pr_copy; // momentum for projector hs fields
extern double *force_pr, *force_is; //forces
extern double *phi; //pseudo fermion
extern double onebyroot2;
extern int maxtsteps;
extern double delt;
extern double twodt,halfdt;
extern int ione;
extern double sqrt_dtau, sqrt_2u_dtau;
extern clock_t t1,t2,t3,t4,t5,t6,t7;


