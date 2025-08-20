gcc -O3 -o a.out main.c hmc_nuts_adaptive.c forces.c gauss.c mt19937-64.c update_utils.c autocorr.c  linalgtools3.c make_lattice.c initialise.c global_vars.c measure.c bin.c -g -lm -llapack -lblas  
#gcc -O3 -o a.out main.c hmc_nuts.c forces.c gauss.c mt19937-64.c update_utils.c autocorr.c  linalgtools3.c make_lattice.c initialise.c global_vars.c measure.c bin.c -g -lm -llapack -lblas  
