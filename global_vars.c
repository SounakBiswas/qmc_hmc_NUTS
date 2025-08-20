#include "global.h"
int lx,ly,nsites,nbonds,nsites2;
int sitecoord;
int *bond_of_site;
int *bond_of_site_sign;
int *bond2site;
int *bond2site_sign;
int tau_max;

char left, right;
int nbin, nsweep, nwrap, nrecalc;
double temp,beta;
double  tfim_gamma, proju, dtau;
int ntau, ntotal;
int *auxi; //ising hs fields
int *auxp; // projector hs fields
int slat[NSITES];
int nf_b,nf_s,nf_tot;

double  hs_gamma[4];
double  hs_eta[4];

double *** UR, ***VR, ***SR;
double *** UL, ***VL, ***SL;
double *** U, ***V, ***S;
double **partial_prod1, **partial_prod0;
double **Green_func, **Green_func_backup;
int *stab_locs;


int forward,backward;
char left, right, notransp, transp;
double *exp_offd;
double **exp_diag;
int aux_minus_map[4];

double *temp_mat0, *temp_mat1, *temp_mat2;
double *temp_diag_mat0;

int n_measure;

//measurements
double szsz_nn;
double site_occ[NSITES];
char autofname[250],cumfname[250],binfname[250],binoccfname[250];
double jising;
double nattempts,nflips;
int slat[NSITES];
double cosqr[3],sinqr[3];
double chi_sz_eq, chi_psi_eq;
double chi_sz_eq_bin, chi_psi_eq_bin;
double benergy,benergy_bin;
double sxtot,sxtot_bin;
double prec, prec_steps;
double *x_is, *x_is_copy; //ising hs fields
double *x_pr, *x_pr_copy; // projector hs fields
double *p_is, *p_is_copy; //momentum for ising hs fields
double *p_pr, *p_pr_copy; // momentum for projector hs fields
double *force_pr, *force_is; //forces
double *phi; //pseudo fermion
double onebyroot2;
double *theta,*theta_copy;
double *mom,*mom_copy;
double *force;
int maxtsteps;
double delt;
double twodt,halfdt,sqrt_2u_dtau,sqrt_dtau;
int ione;
double hmc_accepts;
clock_t t1,t2,t3,t4,t5,t6,t7;
int *aux_sumb;
int *aux_sums;
double avg_steps;
double avg_disp;
double avg_hmcacc;
