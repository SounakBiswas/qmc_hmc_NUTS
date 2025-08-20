#include "global.h"
void measure_eq_time(double **G){
  int site,j1,j2,x,y;
  double iu,id,ju,jd;
  double iuu,idd,iud,idu;
  double temp_sz,temp_sq;
  double repsi,impsi,sztot;
  sztot = repsi =impsi =0;
  double temp1,temp2,temp3;
  double Guu,Gud,Gdu,Gdd;
  temp1=temp2=temp3=0;
  for(site=0; site<nsites; site++){
    iuu=1-G[site][0];
    idd=1-G[site][3];

    iud= -G[site][2];
    idu= -G[site][1];
    double Gud=G[site][2];
    double Gdu=G[site][1];

    sztot+= (iuu-idd);
    temp1+= -(iuu-idd)*(iuu-idd)+(iuu+idd-2*iuu*idd+2*Gud*Gdu);
    repsi+=(iuu-idd)*cosqr[slat[site]];
    impsi+=(iuu-idd)*sinqr[slat[site]];
    //site_occ[site]+= (G[site][0]+G[site][3])/ntau;
    //site_occ[site]+= (2*(iuu*idd-iud*idu)-(iuu+idd)+1.0)/ntau;
    site_occ[site]+= (2*(iuu*idd-iud*idu)-(iuu+idd)+1)/(1.0*ntau);
    //site_occ[site]+= ( iuu +idd-2*iuu*idd+2*Gdu*iud)/ntau;
    sxtot+=(iud+idu)/(ntau*nsites);
    temp3+=(iud+idu)/(nsites);
    //site_occ[site]+= (2*(iuu*idd-iud*idu)-(iuu+idd))/ntau;
    //displaymat(G[site],2);
  }
  //if(fabs(temp3)>1.0){
  //  printf("culprit\n");
  //  printf("%f, %d\n",temp3,ntaup);
  //  displaymat(G[0],2);
  //  displaymat(G[1],2);
  //  displaymat(G[2],2);
  //  displaymat(G[3],2);
  //  displaymat(G[4],2);
  //  displaymat(G[5],2);
  //  displaymat(G[6],2);
  //  displaymat(G[7],2);
  //  displaymat(G[8],2);
  //  getchar();
  //}
  chi_psi_eq+= (repsi*repsi + impsi*impsi+temp1)/(ntau*nsites);
  chi_sz_eq+= (sztot*sztot+temp1)/(ntau*nsites);
//  printf("%f %f %f\n",chi_sz_eq, chi_psi_eq,site_occ[0]);
  for(site=0; site<nsites; site++){
    x=site%lx;
    y=site/lx;
    iu = 1-G[site][0];
    id = 1-G[site][3];
    j1=nbrf2d(x,y,1,0);
    ju = 1-G[j1][0];
    jd = 1-G[j1][3];
    benergy += (iu*ju -iu *jd +id *jd -id *ju)/(ntau*nbonds);
    j2=nbrf2d(x,y,0,1);
    ju = 1-G[j2][0];
    jd = 1-G[j2][3];
    benergy += (iu*ju -iu *jd +id *jd -id *ju)/(ntau*nbonds);

    j2=nbrf2d(x,y,1,1);
    ju = 1-G[j2][0];
    jd = 1-G[j2][3];
    benergy += (iu*ju -iu *jd +id *jd -id *ju)/(ntau*nbonds);
  }

}
