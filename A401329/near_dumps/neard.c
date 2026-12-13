// Near-return statistics for T(n) = n + D(n) - D(n+1), D(n) = n / lpf(n).
// For each start n in [lo, hi), follow the excursion while the orbit stays
// above n and record every step landing within 2^NB of n, by sign and
// log2|x - n|. Also records the excursion length distribution.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64; typedef unsigned __int128 u128;

static u64 mulmod(u64 a, u64 b, u64 m){ return (u128)a*b % m; }
static u64 powmod(u64 a, u64 e, u64 m){ u64 r=1; a%=m; while(e){ if(e&1) r=mulmod(r,a,m); a=mulmod(a,a,m); e>>=1;} return r; }
static int is_prime(u64 n){
  if(n<2) return 0;
  static const u64 bs[]={2,3,5,7,11,13,17,19,23,29,31,37};
  for(int i=0;i<12;i++){ if(n%bs[i]==0) return n==bs[i]; }
  u64 d=n-1; int s=0; while(!(d&1)){d>>=1;s++;}
  for(int i=0;i<12;i++){
    u64 x=powmod(bs[i],d,n); if(x==1||x==n-1) continue;
    int ok=0; for(int r=1;r<s;r++){ x=mulmod(x,x,n); if(x==n-1){ok=1;break;} }
    if(!ok) return 0;
  }
  return 1;
}
static u64 gcd(u64 a,u64 b){ while(b){u64 t=a%b;a=b;b=t;} return a; }
static u64 rho(u64 n){
  for(u64 c=1;;c++){
    u64 x=2,y=2,d=1,q=1,ys=2; u64 m=128,r=1;
    do{ x=y; for(u64 i=0;i<r;i++) y=(mulmod(y,y,n)+c)%n;
        u64 k=0; do{ ys=y; for(u64 i=0;i<m && i<r-k;i++){ y=(mulmod(y,y,n)+c)%n; q=mulmod(q, x>y?x-y:y-x, n);} d=gcd(q,n); k+=m; }while(k<r && d==1);
        r<<=1; }while(d==1);
    if(d==n){ do{ ys=(mulmod(ys,ys,n)+c)%n; d=gcd(x>ys?x-ys:ys-x,n);}while(d==1); }
    if(d!=n) return d;
  }
}
// least prime factor of n with no prime factor < B
static u64 lpf_big(u64 n){
  if(is_prime(n)) return n;
  u64 d=rho(n); u64 a=lpf_big(d), b=lpf_big(n/d); return a<b?a:b;
}
#define NP 168
static u64 primes[NP];
static u64 lpf(u64 n){
  if(!(n&1)) return 2;
  for(int i=1;i<NP;i++){ u64 p=primes[i]; if(p*p>n) return n; if(n%p==0) return p; }
  return lpf_big(n);
}
static u64 T(u64 n){ return n + n/lpf(n) - (n+1)/lpf(n+1); }

#define NB 24
#define TMAX 4096
static u64 cnt[2][NB], sumL[2][NB], tau[TMAX+1];

int main(int argc,char**argv){
  u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10);
  int k=0; for(u64 p=2;k<NP;p++){ int pr=1; for(u64 q=2;q*q<=p;q++) if(p%q==0){pr=0;break;} if(pr) primes[k++]=p; }
  for(u64 n=lo;n<hi;n++){
    u64 x=n, s=0, chk=n, pw=1, lam=0;
    for(;;){
      x=T(x); s++; lam++;
      if(x!=n){ u64 d = x>n ? x-n : n-x; if(d < 64) printf("D %lld %llu %llu\n",(long long)x-(long long)n,(unsigned long long)n,(unsigned long long)s); if(d < ((u64)1<<NB)){ int b=63-__builtin_clzll(d); cnt[x>n][b]++; sumL[x>n][b]+=s; } }
      if(x<=n || x > ((u64)1<<62)) break;
      if(x==chk) break;
      if(lam==pw){ chk=x; pw<<=1; lam=0; }
    }
    if(x==n) printf("CYCLE %llu len %llu\n",(unsigned long long)n,(unsigned long long)s);
    if(x > ((u64)1<<62)) printf("OVERFLOW %llu\n",(unsigned long long)n);
    tau[s<TMAX?s:TMAX]++;
  }
  printf("RANGE %llu %llu\n",(unsigned long long)lo,(unsigned long long)hi);
  for(int g=0;g<2;g++) for(int b=0;b<NB;b++) if(cnt[g][b]) printf("H %d %d %llu %llu\n",g,b,(unsigned long long)cnt[g][b],(unsigned long long)sumL[g][b]);
  for(int t=0;t<=TMAX;t++) if(tau[t]) printf("TAU %d %llu\n",t,(unsigned long long)tau[t]);
}
