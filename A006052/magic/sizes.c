// Sizing quantities for magic-square enumeration, orders 4..7.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
typedef unsigned long long u64;
typedef unsigned __int128 u128;

static u64 rng_s[2] = {0x9E3779B97F4A7C15ULL, 0xD1B54A32D192ED03ULL};
static inline u64 rotl(u64 x, int k){ return (x<<k)|(x>>(64-k)); }
static inline u64 rnd(void){ u64 s0=rng_s[0], s1=rng_s[1], r=s0+s1; s1^=s0; rng_s[0]=rotl(s0,24)^s1^(s1<<16); rng_s[1]=rotl(s1,37); return r; }
static inline u64 rnd_below(u64 n){ return (u64)(((u128)rnd()*n)>>64); }

static void print_u128(u128 v){ char b[64]; int i=63; b[i]=0; if(!v){printf("0");return;} while(v){ b[--i]='0'+(int)(v%10); v/=10; } printf("%s", b+i); }

// number of k-subsets of {1..N} with sum S
static u128 subset_count(int N,int k,int S){
  static u128 dp[64][2048]; memset(dp,0,sizeof dp); dp[0][0]=1;
  for(int e=1;e<=N;e++) for(int c=(k<e?k:e);c>=1;c--) for(int s=S;s>=e;s--) dp[c][s]+=dp[c-1][s-e];
  return dp[k][S];
}

// DP layers for counting n-subsets with sum Mg among elems[0..L)
static u64 lay[50][8][176];
static u64 build(const int*el,int L,int n,int Mg){
  memset(lay[0],0,sizeof lay[0]); lay[0][0][0]=1;
  for(int i=0;i<L;i++){ int e=el[i]; memcpy(lay[i+1],lay[i],sizeof lay[0]);
    for(int c=1;c<=n;c++) for(int s=e;s<=Mg;s++) lay[i+1][c][s]+=lay[i][c-1][s-e]; }
  return lay[L][n][Mg];
}
static void sample(const int*el,int L,int n,int Mg,char*pick){
  int c=n,s=Mg; memset(pick,0,50);
  for(int i=L;i>=1&&c>0;i--){ int e=el[i-1]; u64 tot=lay[i][c][s]; u64 inc=(s>=e)?lay[i-1][c-1][s-e]:0;
    if(rnd_below(tot)<inc){ pick[i-1]=1; c--; s-=e; } }
}
static void sis(int n,long samples){
  int N=n*n, Mg=n*(N+1)/2; double acc[8]={0},acc2[8]={0};
  for(long t=0;t<samples;t++){
    int el[50],L=N; for(int i=0;i<N;i++) el[i]=i+1; double w=1; char pick[50];
    for(int k=1;k<=n;k++){
      u64 cnt=build(el,L,n,Mg); w*=(double)cnt; acc[k]+=w; acc2[k]+=w*w; if(!cnt) break;
      sample(el,L,n,Mg,pick); int m=0; for(int i=0;i<L;i++) if(!pick[i]) el[m++]=el[i]; L=m;
    }
  }
  double f=1;
  for(int k=1;k<=n;k++){ f*=k; double m=acc[k]/samples, v=acc2[k]/samples-m*m; if(v<0)v=0;
    printf("   k=%d ordered=%.4e +-%.1e  unordered=%.4e\n",k,m,sqrt(v/samples),m/f); }
}

// exact count of unordered partitions of [n^2] into n magic series (small n)
static u64 ser[40000]; static int nser; static int N_,n_,Mg_;
static void gen(int start,int left,int sum,u64 mask){
  if(left==0){ if(sum==Mg_) ser[nser++]=mask; return; }
  for(int x=start;x<=N_-left+1;x++){ if(sum+x>Mg_) break; gen(x+1,left-1,sum+x,mask|(1ULL<<(x-1))); }
}
static u64 rec(u64 used,int left){
  if(!left) return 1; u64 freeb=~used & ((N_==64)?~0ULL:((1ULL<<N_)-1)); u64 low=freeb&(~freeb+1); u64 t=0;
  for(int i=0;i<nser;i++) if((ser[i]&low) && !(ser[i]&used)) t+=rec(used|ser[i],left-1);
  return t;
}
int main(void){
  printf("magic series  n=6: "); print_u128(subset_count(36,6,111)); printf("   n=7: "); print_u128(subset_count(49,7,175)); printf("\n");
  printf("n=6: 18-subsets of [36], sum 333: "); print_u128(subset_count(36,18,333)); printf("  (Ripatti: 113093022)\n");
  printf("n=7: 21-subsets of [49], sum 525: "); print_u128(subset_count(49,21,525)); printf("\n");
  printf("n=7: 14-subsets of [49], sum 350: "); print_u128(subset_count(49,14,350)); printf("\n");
  for(int n=4;n<=5;n++){ N_=n*n; n_=n; Mg_=n*(N_+1)/2; nser=0; gen(1,n,0,0);
    printf("n=%d: series=%d  exact unordered magic partitions=%llu\n",n,nser,rec(0,n)); sis(n,200000); }
  printf("n=6 SIS (2e6 samples)\n"); sis(6,2000000);
  printf("n=7 SIS (2e6 samples)\n"); sis(7,2000000);
  return 0;
}
