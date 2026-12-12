// Quick GMP timing: modular squaring cost for pentanacci-sized moduli.
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int main(int argc,char**argv){
  long n=argc>1?atol(argv[1]):700000; int ebits=argc>2?atoi(argv[2]):256;
  mpz_t a[6],N,r,e,b; for(int i=0;i<6;i++)mpz_init(a[i]);
  mpz_init(N);mpz_init(r);mpz_init(e);mpz_init(b);
  // P_n via P_k = 2P_{k-1} - P_{k-6}, ring buffer of 6
  double t0=now();
  mpz_set_ui(a[4],1); mpz_set_ui(a[5],1); // P_0..P_5 = 0,0,0,0,1,1
  for(long k=6;k<=n;k++){ mpz_t *x=&a[k%6]; mpz_mul_2exp(r,a[(k-1)%6],1); mpz_sub(*x,r,*x); }
  mpz_set(N,a[n%6]);
  double t1=now();
  printf("n=%ld bits=%zu digits~%zu gen=%.2fs\n",n,mpz_sizeinbase(N,2),mpz_sizeinbase(N,10),t1-t0);

  mpz_set_ui(e,1); mpz_mul_2exp(e,e,ebits); mpz_sub_ui(e,e,1);
  mpz_set_ui(b,3);
  t0=now(); mpz_powm(r,b,e,N); t1=now();
  double per=(t1-t0)/ebits;
  printf("powm %d-bit exp: %.3fs => %.3f ms/bit => full Fermat test ~ %.0f s (%.1f min)\n",ebits,t1-t0,per*1e3,per*mpz_sizeinbase(N,2),per*mpz_sizeinbase(N,2)/60);
  return 0;}
