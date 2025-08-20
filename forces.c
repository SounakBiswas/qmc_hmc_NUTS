#include "global.h"
void update_forces(int tau_step, double *theta,double *force, double **G, double *temp){
  force_is=force; force_pr=force+nf_b;
  x_is=theta; x_pr=theta+nf_b;
  double *Gs,*Gs0,*Gs1;
  int site,bond;
  int site0, site1;
  int sign1,sign0;

  //calculate force f_pr
  for(site=0; site<nsites; site++){
    Gs=G[site];
    force_pr[tau_step+site*ntau] = x_pr[tau_step+site*ntau] -sqrt_2u_dtau*(1-Gs[0]-1+Gs[3]);
    //f_pr[tau_step+site*ntau] = x_pr[tau_step+site*ntau] -sqrt_2u_dtau*(1-Gs[0]+1-Gs[3]);
    force_pr[tau_step +site*ntau] *=-1;
  }

  for(bond=0; bond<nbonds; bond++){
    site0=bond2site[bond+0*nbonds];
    site1=bond2site[bond+1*nbonds];
    sign0 = bond2site_sign[bond+0*nbonds];
    sign1 = bond2site_sign[bond+1*nbonds];
    Gs0=G[site0];
    Gs1=G[site1];
    assert(sign0*sign1==-1);

    force_is[tau_step+bond*ntau] = x_is[tau_step+bond*ntau] -sign0*sqrt_dtau*( (1-Gs0[0]-1+Gs0[3]) -(1-Gs1[0]-1+Gs1[3]) );
    force_is[tau_step +bond*ntau] *=-1;
  }



}
void calculate_forces(double *theta, double *force){
  t2=clock();
  x_is= theta; x_pr= theta+nf_b;
  force_is= force; force_pr= force+nf_b;
  int site,tau_step,recalc_step;
  int i;
  recalc_step=nrecalc-1;
  for(site=0; site<nsites; site++)
    setToId(partial_prod0[site],2);

  //update usv for gf calculation
  t4=clock();
  for(tau_step=ntau-1;tau_step>=0;tau_step--){
    construct_expdiag(tau_step, exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      //update_partial products
      matrix_multiply_diagR_opl(partial_prod0[site],exp_diag[site],temp_mat0,2);
      matrix_multiply(temp_mat0,exp_offd,partial_prod0[site],2);
    }
    if(tau_step==stab_locs[recalc_step]+1){
      make_UDV_L2R(recalc_step, partial_prod0, temp_mat0);
      recalc_step--;
    }
  }
  t5+=(clock()-t4);
  //green_function
  recalcG(0, Green_func, temp_mat0, temp_mat1, temp_diag_mat0, temp_mat2);
  assert(recalc_step==-1);
  recalc_step=1;

  //calculate gfs for all fields, calculate forces.
  for(tau_step=0; tau_step<ntau; tau_step++){
    construct_expdiag(tau_step,  exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      wrapG_R2L_site(exp_diag[site], exp_offd, temp_mat0, temp_mat1, Green_func[site]);
      //calculate forces from Green function
    }
    update_forces( tau_step, theta,  force,Green_func,temp_mat0);
    construct_expdiag(tau_step,  exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      matrix_multiply(exp_offd,partial_prod0[site],temp_mat0,2);
      matrix_multiply_diagL_opl(exp_diag[site],temp_mat0,partial_prod0[site],2);
    }


    if (tau_step==stab_locs[recalc_step]){
      for(site=0; site<nsites; site++)
        memcpy(Green_func_backup[site],Green_func[site],4*sizeof(double));
      make_UDV_R2L(recalc_step, partial_prod0,temp_mat0);
      recalcG(recalc_step, Green_func, temp_mat0, temp_mat1, temp_diag_mat0, temp_mat2);
      for(site=0; site<nsites; site++){
        for(i=0; i<4; i++){
          prec+= pow(Green_func[site][i]-Green_func_backup[site][i],2.0);
          prec_steps+=1;
        }
      }
      recalc_step+=1;
    }

  }
  t3+=(clock()-t2);

}
double calculate_energy(double *theta, double *mom, int recalc){
  //recalc tells us whether we need to calculate our UDV mats, or they are 
  //available from force calculation
  x_is =theta; x_pr = theta+nf_b;
  p_is =mom; p_pr = mom+nf_b;
  int site,bond,tau_step,ix;
  double energy=0;
  double *Gs;
  int recalc_step;
  double detG;


  recalc_step=1;
  for(site=0; site <nsites; site++)
    setToId(partial_prod0[site],2);
  for(tau_step = 0; tau_step<ntau; tau_step ++){
    for (site=0; site <nsites; site++){
      ix = tau_step+site*ntau;
      energy+= (x_pr[ix]*x_pr[ix]*0.5 + p_pr[ix]*p_pr[ix]*0.5);
    }
    if(recalc){
      construct_expdiag(tau_step,  exp_diag, x_is, x_pr);
      for(site=0; site<nsites; site++){
        matrix_multiply(exp_offd,partial_prod0[site],temp_mat0,2);
        matrix_multiply_diagL_opl(exp_diag[site],temp_mat0,partial_prod0[site],2);
      }


    }
    if (recalc){
      if (tau_step==stab_locs[recalc_step]){
        make_UDV_R2L(recalc_step, partial_prod0,temp_mat0);
        recalc_step+=1;
      }

    }
    for (bond=0; bond <nbonds; bond++){
      ix = tau_step+bond*ntau;
      energy+= (x_is[ix]*x_is[ix]*0.5+p_is[ix]*p_is[ix]*0.5);
    }


  }
  //assert(recalc_step==nrecalc+1);
  double logdetGi;
  logdetGi =calcdetGi(nrecalc, temp_mat0, temp_mat1, temp_diag_mat0, temp_mat2);
  energy += -logdetGi;
  return energy;

}
void measurement_sweep(double *theta){
  x_is = theta; x_pr = theta +nf_b;
  int site,tau_step,recalc_step;
  int i;
  recalc_step=nrecalc-1;
  for(site=0; site<nsites; site++)
    setToId(partial_prod0[site],2);

  //update usv for gf calculation
  for(tau_step=ntau-1;tau_step>=0;tau_step--){
    construct_expdiag(tau_step, exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      //update_partial products
      matrix_multiply_diagR_opl(partial_prod0[site],exp_diag[site],temp_mat0,2);
      matrix_multiply(temp_mat0,exp_offd,partial_prod0[site],2);
    }
    if(tau_step==stab_locs[recalc_step]+1){
      make_UDV_L2R(recalc_step, partial_prod0, temp_mat0);
      recalc_step--;
    }
  }
  //green_function
  recalcG(0, Green_func, temp_mat0, temp_mat1, temp_diag_mat0, temp_mat2);
  assert(recalc_step==-1);
  recalc_step=1;

  //calculate gfs for all fields, calculate forces.
  for(tau_step=0; tau_step<ntau; tau_step++){
    construct_expdiag(tau_step,  exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      wrapG_R2L_site(exp_diag[site], exp_offd, temp_mat0, temp_mat1, Green_func[site]);
      //calculate forces from Green function
    }
    measure_eq_time(Green_func);
    construct_expdiag(tau_step,  exp_diag, x_is, x_pr);
    for(site=0; site<nsites; site++){
      matrix_multiply(exp_offd,partial_prod0[site],temp_mat0,2);
      matrix_multiply_diagL_opl(exp_diag[site],temp_mat0,partial_prod0[site],2);
    }


    if (tau_step==stab_locs[recalc_step]){
      make_UDV_R2L(recalc_step, partial_prod0,temp_mat0);
      recalcG(recalc_step, Green_func, temp_mat0, temp_mat1, temp_diag_mat0, temp_mat2);
      recalc_step+=1;
    }

  }
  bin_eq_time();

}



