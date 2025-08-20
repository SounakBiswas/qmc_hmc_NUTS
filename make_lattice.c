#include "global.h"
int nbrf2d(int x,int y, int i, int j){
  int xn,yn;
  xn=(lx+x+i)%lx;
  yn=(ly+y+j)%ly;
  return xn+yn*lx;

}
void make_lattice_square(){
  int site, bond;
  int x,y;
  int n1,n2,n3,n4;
  int bctr=0;
  nbonds=2*nsites;
  sitecoord=6;
  //lattice arrays
  bond_of_site = (int*) malloc(sitecoord*nsites*sizeof(int));
  bond2site = (int*) malloc(nbonds*2*sizeof(int));
  bond2site_sign = (int*) malloc(nbonds*2*sizeof(int));
  bond_of_site_sign = (int*) malloc(sitecoord*nsites*sizeof(int));


  for (site=0; site <nsites; site++){
      x=site%lx;
      y=site/lx;
      n1 = nbrf2d(x,y,1,0);
      n2 = nbrf2d(x,y,0,1);
      n3 = nbrf2d(x,y,-1,0);
      n4 = nbrf2d(x,y,0,-1);
      bond2site[bctr+0*nbonds] = site;
      bond2site[bctr+1*nbonds] = n1;
      bond2site_sign[bctr+0*nbonds] = 1;
      bond2site_sign[bctr+1*nbonds] = 1;
      bctr++;
      bond2site[bctr+0*nbonds] = site;
      bond2site[bctr+1*nbonds] = n2;
      bond2site_sign[bctr+0*nbonds] = 1;
      bond2site_sign[bctr+1*nbonds] = 1;
      bctr++;

      bond_of_site[site+0*nsites]=2*site;
      bond_of_site[site+1*nsites]=2*site+1;
      bond_of_site[site+2*nsites]=2*n3;
      bond_of_site[site+3*nsites]=2*n4+1;

      bond_of_site_sign[site+0*nsites]=1;
      bond_of_site_sign[site+1*nsites]=1;
      bond_of_site_sign[site+2*nsites]=1;
      bond_of_site_sign[site+3*nsites]=1;


      //bond of site arrays
  }
  assert(bctr==nbonds);


}
void make_lattice_triangle(){
  int site, bond;
  int x,y;
  int n1,n2,n3,n4,n5,n6;
  int bctr=0;
  nbonds=3*nsites;
  sitecoord=6;
  double pi =M_PI;
  for(x=0; x<3; x++){
    cosqr[x] = cos(2*pi*x/3.0);
    sinqr[x] = sin(2*pi*x/3.0);
  }
  //lattice arrays
  bond_of_site = (int*) malloc(sitecoord*nsites*sizeof(int));
  bond2site = (int*) malloc(nbonds*2*sizeof(int));
  bond2site_sign = (int*) malloc(nbonds*2*sizeof(int));
  bond_of_site_sign = (int*) malloc(sitecoord*nsites*sizeof(int));


  for (site=0; site <nsites; site++){
      x=site%lx;
      y=site/lx;
      slat[site]=(x+y)%3;
      n1 = nbrf2d(x,y,1,0);
      n2 = nbrf2d(x,y,1,1);
      n3 = nbrf2d(x,y,0,1);
      n4 = nbrf2d(x,y,-1,0);
      n5 = nbrf2d(x,y,-1,-1);
      n6 = nbrf2d(x,y,0,-1);
      
      //add the three bonds
      bond2site[bctr+0*nbonds] = site;
      bond2site[bctr+1*nbonds] = n1;
      bond2site_sign[bctr+0*nbonds] = 1;
      bond2site_sign[bctr+1*nbonds] = -1;
      bctr++;

      bond2site[bctr+0*nbonds] = site;
      bond2site[bctr+1*nbonds] = n2;
      bond2site_sign[bctr+0*nbonds] = 1;
      bond2site_sign[bctr+1*nbonds] = -1;
      bctr++;

      bond2site[bctr+0*nbonds] = site;
      bond2site[bctr+1*nbonds] = n3;
      bond2site_sign[bctr+0*nbonds] = 1;
      bond2site_sign[bctr+1*nbonds] = -1;
      bctr++;

      bond_of_site[site+0*nsites]=3*site;
      bond_of_site[site+1*nsites]=3*site+1;
      bond_of_site[site+2*nsites]=3*site+2;
      bond_of_site[site+3*nsites]=3*n4;
      bond_of_site[site+4*nsites]=3*n5+1;
      bond_of_site[site+5*nsites]=3*n6+2;

      bond_of_site_sign[site+0*nsites]=1;
      bond_of_site_sign[site+1*nsites]=1;
      bond_of_site_sign[site+2*nsites]=1;
      bond_of_site_sign[site+3*nsites]=-1;
      bond_of_site_sign[site+4*nsites]=-1;
      bond_of_site_sign[site+5*nsites]=-1;


      //bond of site arrays
  }
  assert(bctr==nbonds);


}
