void hmc_evolution(){
  generate_momenta();
  memcpy(theta_copy, theta, nf_tot*sizeof(double));
  memcpy(mom_copy, mom, nf_tot*sizeof(double));
  double eold, enew;
  int tstep;


  eold = calculate_energy(theta, mom);
  for (tstep=0; tstep<maxtsteps; tstep++){
    leapfrog_step( theta, mom ,delt);
  }
  enew = calculate_energy(theta, mom);
  //  printf("%f %f\n",theta[0],theta_copy[0]);

  if(genrand64_real2()>=exp(-enew+eold)){
    memcpy(theta, theta_copy, nf_tot*sizeof(double));
    memcpy(mom, mom_copy, nf_tot*sizeof(double));
  }
  else {
    hmc_accepts++;
  }


}
//SMAIN LOOP DOC
        //We have a tree with 2**j nodes and have xL and xR, now build another 2**j leap frog steps.. 
        //the older tree has a ctheta, xL, xR, n, and s, which is 1
        //For the new build, we will create 2**j -1 subtrees, all of which must be evaluated for turning conditions
        // say ix runs from 0 to 2**j -1
        // if ix % (2**j)=0, then subtree with (2**j) nodes starts at ix,
        // if ix % (2**j)=2**j-1 then subtree with 2**j nodes end here, check condition for 2**j.. 2**(j-1) ... 2**1 subtree cond
        // At any point, we have to keep track of at most j left boundary positions, and the current position
        //
        //say v=1, for simplicity, generalise later

        //here, we have a xl and xr
        //preserve xl, get xr.       
