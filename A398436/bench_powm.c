#include <gmp.h>
#include <stdio.h>
#include <time.h>
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(){ gmp_randstate_t rs; gmp_randinit_default(rs);
 int sizes[]={1000,2000,5000,10000,20000,40000,80000};
 for(int s=0;s<7;s++){ mpz_t N,e,b,r; mpz_inits(N,e,b,r,NULL); mpz_urandomb(N,rs,sizes[s]); mpz_setbit(N,sizes[s]-1); mpz_setbit(N,0);
  mpz_sub_ui(e,N,1); mpz_set_ui(b,3); int reps=0; double t0=now(),t;
  do{ mpz_powm(r,b,e,N); reps++; t=now()-t0;}while(t<1.0);
  printf("%6d bits: %.4f s per Fermat test\n",sizes[s],t/reps); fflush(stdout);}
}
