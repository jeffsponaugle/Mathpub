#include <gmp.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static int BITS; static double DUR=4;
static void *run(void *a){ long *cnt=a; gmp_randstate_t rs; gmp_randinit_default(rs); gmp_randseed_ui(rs,(unsigned long)a);
 mpz_t N,e,b,r; mpz_inits(N,e,b,r,NULL); mpz_urandomb(N,rs,BITS); mpz_setbit(N,BITS-1); mpz_setbit(N,0); mpz_sub_ui(e,N,1); mpz_set_ui(b,3);
 double t0=now(); while(now()-t0<DUR){ mpz_powm(r,b,e,N); (*cnt)++; } return NULL; }
int main(int c,char**v){ BITS=atoi(v[1]); int T=atoi(v[2]); pthread_t th[64]; long cnt[64]={0};
 for(int i=0;i<T;i++) pthread_create(&th[i],0,run,&cnt[i]); long tot=0; for(int i=0;i<T;i++){pthread_join(th[i],0); tot+=cnt[i];}
 printf("%d bits, %d threads: %.2f tests/s total; per-thread counts:", BITS,T,tot/DUR); for(int i=0;i<T;i++) printf(" %ld",cnt[i]); printf("\n"); }
