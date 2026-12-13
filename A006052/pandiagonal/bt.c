// Backtracking counter / tree-size estimator for pandiagonal squares, driven by a generated plan header.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#ifndef PLAN
#define PLAN "plan7_greedy.h"   /* default; the Makefile sets this per binary */
#endif
#include PLAN
typedef unsigned long long u64;
static u64 rs[2];
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static inline u64 rnd(void){u64 s0=rs[0],s1=rs[1],r=s0+s1;s1^=s0;rs[0]=rotl(s0,24)^s1^(s1<<16);rs[1]=rotl(s1,37);return r;}
static inline u64 below(u64 n){return (u64)(((unsigned __int128)rnd()*n)>>64);}

static int x[NFREE]; static u64 used; static int fval[NFREE][MAXF];
static double nodes[NFREE+1];           // exhaustive counts below the prefix (per probe accumulator)
// apply forced cells of level k; returns 1 if all valid (and marks them used), else 0 (nothing left marked)
static inline int forced(int k){
  int m=nforced[k];
  for(int j=0;j<m;j++){
    long num=fconst[k][j]; const int*cf=fcoef[k][j];
    for(int t=0;t<=k;t++) num+=(long)cf[t]*x[t];
    int den=fden[k][j]; long v;
    if(den!=1){ if(num%den){ for(int i=0;i<j;i++) used&=~(1ULL<<fval[k][i]); return 0;} v=num/den; } else v=num;
    if(v<1||v>NN||((used>>v)&1)){ for(int i=0;i<j;i++) used&=~(1ULL<<fval[k][i]); return 0; }
    fval[k][j]=(int)v; used|=1ULL<<v;
  }
  return 1;
}
static inline void unforced(int k){ for(int j=0;j<nforced[k];j++) used&=~(1ULL<<fval[k][j]); }
static void dfs(int k){
  if(k==NFREE) return;
  for(int v=1;v<=NN;v++){
    if((used>>v)&1) continue;
    x[k]=v; used|=1ULL<<v;
    if(forced(k)){ nodes[k]+=1; dfs(k+1); unforced(k); }
    used&=~(1ULL<<v);
  }
}
int main(int argc,char**argv){
  int L=argc>1?atoi(argv[1]):1; long probes=argc>2?atol(argv[2]):1; u64 seed=argc>3?strtoull(argv[3],0,10):1;
  rs[0]=0x9E3779B97F4A7C15ULL^seed; rs[1]=0xD1B54A32D192ED03ULL+seed*0x2545F4914F6CDD1DULL; for(int i=0;i<20;i++) rnd();
  static double sum[NFREE+1],sum2[NFREE+1]; double hits=0;
  for(long p=0;p<probes;p++){
    used=0; double w=1; int ok=1; memset(nodes,0,sizeof nodes);
    static double pref[NFREE+1]; memset(pref,0,sizeof pref);
    x[0]=1; used|=2ULL; if(!forced(0)) ok=0; else pref[0]=1;
    for(int k=1;k<L&&ok;k++){
      int cnt=NN-__builtin_popcountll(used); u64 r=below(cnt); int v=0;
      for(int u=1;u<=NN;u++) if(!((used>>u)&1)){ if(r==0){v=u;break;} r--; }
      x[k]=v; used|=1ULL<<v; w*=cnt;
      if(!forced(k)) ok=0; else pref[k]=w;
    }
    if(ok){ hits+=1; dfs(L); }
    for(int k=0;k<NFREE;k++){ double val=(k<L)?pref[k]:(ok?w*nodes[k]:0); sum[k]+=val; sum2[k]+=val*val; }
  }
  printf("prefix depth %d, probes %ld, valid prefixes %.0f\n",L,probes,hits);
  double tot=0;
  for(int k=0;k<NFREE;k++){ double m=sum[k]/probes, var=sum2[k]/probes-m*m; if(var<0)var=0; tot+=m;
    printf("level %2d: nodes %.4e +- %.1e\n",k,m,sqrt(var/probes)); }
  printf("TOTAL nodes %.4e   SOLUTIONS (value 1 at origin) %.6e\n",tot,sum[NFREE-1]/probes);
  return 0;
}
