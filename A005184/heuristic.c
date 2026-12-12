// heuristic.c - expected number of A005184 terms per binary interval, conditioned on the actual
// dyadic fractions 3^a/2^i met along real trajectories (exhaustive for small b, sampled if n given).
//
// Shortcut map T.  Exactly, T^i(k)/k = (3^a/2^i) * P_i,  P_i = prod over odd values x visited (1 + 1/(3x)).
// A multiple T^i(k) = m*k needs D = m*2^i - 3^a = 3^a*(P_i - 1) to be an integer, and D == -3^a (mod 2^i),
// so D >= Dmin(a,i) = (-3^a mod 2^i).  For a trajectory that stays near k, 3^a*(P_i - 1) ~ a*3^(a-1)/k is
// tiny, so only (a,i) with 3^a/2^i extremely close below an integer can work.  A high point (odd arrival
// x >= 3k) is a "real chance" iff Dmin <= Dreal; then T^i(k) mod k is spread over ~k*delta values
// (delta = Dreal/2^i), so the chance of an exact hit is cnt/(k*delta).  E_c sums this over all k.
// The plain 1/k-per-high-point heuristic ignores that Dmin is fixed by (a,i) and predicts ~0.3 terms
// per binary interval forever; this conditional version matches the 7 known terms and decays ~1/k.
//
// Build: cc -O2 -o heuristic heuristic.c -lgmp -lm      Run: ./heuristic b0 b1 [nsample]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <gmp.h>
typedef unsigned __int128 u128;
static uint64_t rs=0x9E3779B97F4A7C15ull; static uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static mpz_t t3,r,p2;
static double Gai(int a,int i){ // ((-3^a) mod 2^i)/2^i
  mpz_ui_pow_ui(t3,3,a); mpz_fdiv_r_2exp(r,t3,i); mpz_set_ui(p2,0); mpz_setbit(p2,i); mpz_sub(r,p2,r);
  long e; double d=mpz_get_d_2exp(&e,r); return ldexp(d,(int)e-i);
}
int main(int argc,char**argv){
  mpz_inits(t3,r,p2,NULL);
  int b0=atoi(argv[1]), b1=atoi(argv[2]); long ns=argc>3?atol(argv[3]):0;
  double tot=0;
  for(int b=b0;b<=b1;b++){
    uint64_t lo=1ull<<b; long n=0, hits=0, real=0, chances=0, ovf=0; double Ec=0, Ecmax=0;
    long N = ns? ns : (long)(lo/2);
    for(long t=0;t<N;t++){
      uint64_t k = ns? (lo|(rnd()&(lo-1))|1) : (lo|1)+2*(uint64_t)t;
      if(k%3==0) continue; n++;
      u128 x=k, K3=(u128)3*k; int i=0,a=0; double L=0; double ek=0;
      while(x!=1){
        if(x>((u128)1<<125)){ovf++;break;}
        if(x&1){ L+=log1p(1.0/(3.0*(double)x)); x=(3*x+1)/2; a++; i++;
          if(x>=K3){ chances++;
            double lam=expm1(L);                 // P-1
            double l2X0 = a*log2(3.0)-i;         // log2(3^a/2^i)
            double delta = exp2(l2X0)*lam;       // Dreal/2^i
            double G = Gai(a,i);
            if(G<=delta){ real++; double cnt=floor(delta-G)+1; double c=cnt/((double)k*delta); ek+=c; }
            if(x%k==0) hits++;
          }
        } else { x>>=1; i++; }
      }
      Ec+=ek; if(ek>Ecmax)Ecmax=ek;
    }
    double nk = (double)lo/3.0;                 // #odd k, 3!|k, in [2^b,2^(b+1))
    double E = Ec/n*nk; tot+=E;
    printf("2^%d: n=%ld chances/k=%.3f real/k=%.2e  E[terms in interval]=%.3e (cum %.3e) max single k contrib=%.2e hits=%ld ovf=%ld\n",
      b,n,(double)chances/n,(double)real/n,E,tot,Ecmax,hits,ovf);
    fflush(stdout);
  }
}
