// all conf vars should be declared in global or elsewhere. define int binsize variable either here or in global
#include"global.h"
void bin_eq_time(){
  int site;
  static int nmeasure=0;
  static int binno=0;
  nmeasure+=1;
  static double szsz_nn_av; 
  static double szsz_nn_bin; 
  FILE *binfp, *cumfp;
  chi_sz_eq_bin+=chi_sz_eq;
  chi_psi_eq_bin+=chi_psi_eq;
  benergy_bin += benergy;
  sxtot_bin+= sxtot;
  //printf("%f %f\n", chi_psi_eq,chi_sz_eq);
  //getchar();
  autocorr(benergy,chi_psi_eq,chi_sz_eq,sxtot,0);


  if(nmeasure % nsweep==0){


    binfp=fopen( binfname , "a");
    fprintf(binfp,"%d %d %.16f %.16f %.16f %.16f\n", binno, nmeasure, chi_sz_eq_bin/((double)nsweep),chi_psi_eq_bin/((double)nsweep),benergy_bin/((double)nsweep),sxtot_bin/((double)nsweep));
    fclose(binfp);

    binfp=fopen( binoccfname , "a");
    for(site=0; site <nsites; site++)
        fprintf(binfp,"%.16f ", site_occ[site]/((double)nsweep));
    fprintf(binfp,"\n");
    fclose(binfp); 

    binno+=1; 
    chi_psi_eq_bin=chi_sz_eq_bin=benergy_bin=sxtot_bin=0;
    for(site=0; site<nsites; site++)
      site_occ[site]=0;
  }
  //printf("after, %f %f\n",chi_psi_eq,chi_sz_eq);
  //getchar();
  chi_psi_eq=chi_sz_eq=benergy=sxtot=0;

 //if(nmeasure % nsweep==1){
 // }
}
