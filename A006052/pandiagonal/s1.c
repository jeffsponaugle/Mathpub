// Stage-1 tree size: depth-first enumeration of mod-7 patterns Y in 3+N' with pruning "no residue used more than 7 times".
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "nprime7.h"
#define NN 49
typedef unsigned long long u64;
static u64 rs[2]={0x9E3779B97F4A7C15ULL,0xD1B54A32D192ED03ULL};
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static inline u64 rnd(void){u64 s0=rs[0],s1=rs[1],r=s0+s1;s1^=s0;rs[0]=rotl(s0,24)^s1^(s1<<16);rs[1]=rotl(s1,37);return r;}
int main(int argc,char**argv){
  long probes=argc>1?atol(argv[1]):1000000;
  int piv[NB], lvl[NN];
  for(int k=0;k<NB;k++){ for(int c=0;c<NN;c++) if(nprime[k][c]){ piv[k]=c; break; } }
  for(int c=0;c<NN;c++){ lvl[c]=-1; for(int k=0;k<NB;k++) if(nprime[k][c]) lvl[c]=k; }
  int done[NB]; for(int k=0;k<NB;k++){ done[k]=0; for(int c=0;c<NN;c++) if(lvl[c]>=0&&lvl[c]<=k) done[k]++; }
  int ncst=0; for(int c=0;c<NN;c++) if(lvl[c]<0) ncst++;
  printf("cells fixed by the coset alone: %d; cells determined after each free digit:",ncst); for(int k=0;k<NB;k++) printf(" %d",done[k]+ncst); printf("\n");
  static double alive[NB];
  for(long p=0;p<probes;p++){
    int t[NB]; int cnt[7]={0}; int val[NN]; int ok=1;
    for(int c=0;c<NN;c++) val[c]=3;
    for(int c=0;c<NN;c++) if(lvl[c]<0){ if(++cnt[3]>7) ok=0; }
    for(int k=0;k<NB&&ok;k++){
      t[k]=(int)(rnd()%7);
      for(int c=0;c<NN;c++) if(nprime[k][c]) val[c]=(val[c]+t[k]*nprime[k][c])%7;
      for(int c=0;c<NN;c++) if(lvl[c]==k){ if(++cnt[val[c]]>7){ ok=0; break; } }
      if(ok) alive[k]+=1;
    }
  }
  double tot=0;
  for(int k=0;k<NB;k++){ double n=pow(7,k+1)*alive[k]/probes; tot+=n; printf("level %2d: survival %.3e  nodes %.3e\n",k,alive[k]/probes,n); }
  printf("TOTAL stage-1 nodes (no symmetry) %.3e ; divided by 4704: %.3e\n",tot,tot/4704);
  return 0;
}
