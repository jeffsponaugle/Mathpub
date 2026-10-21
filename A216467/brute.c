// Independent brute force: row k has an isolated visible point (m,k) iff some m in [0,P)
// works, where P = product of distinct primes dividing (k-1)k(k+1).
#include <stdio.h>
#include <stdlib.h>
static int primes_of(long n,long*p){int c=0;for(long d=2;d*d<=n;d++)if(n%d==0){p[c++]=d;while(n%d==0)n/=d;}if(n>1)p[c++]=n;return c;}
// does x share a factor with row whose primes are ps? residues r[i] = x mod ps[i]
int main(int argc,char**argv){
  long K=atol(argv[1]);
  for(long k=2;k<=K;k++){
    long pa[3][16];int na[3];
    for(int j=0;j<3;j++) na[j]=primes_of(k-1+j,pa[j]);
    // period
    long P=1; long all[48];int nall=0;
    for(int j=0;j<3;j++)for(int i=0;i<na[j];i++){int dup=0;for(int t=0;t<nall;t++)if(all[t]==pa[j][i])dup=1;if(!dup){all[nall++]=pa[j][i];P*=pa[j][i];}}
    if(na[0]==0){continue;} // k-1 = 1: row 1, everything visible
    long r[3][16]; for(int j=0;j<3;j++)for(int i=0;i<na[j];i++) r[j][i]=0; // m mod p
    long found=-1;
    for(long m=0;m<P;m++){
      // helper: shares(j, offset) : exists i with (m+off) % p == 0
      #define SH(j,off) ({int s=0;for(int i=0;i<na[j];i++){long p=pa[j][i];if((r[j][i]+off+p)%p==0){s=1;break;}}s;})
      if(!SH(1,0) && SH(1,-1) && SH(1,1) && SH(0,-1)&&SH(0,0)&&SH(0,1) && SH(2,-1)&&SH(2,0)&&SH(2,1)){found=m;break;}
      for(int j=0;j<3;j++)for(int i=0;i<na[j];i++){if(++r[j][i]==pa[j][i])r[j][i]=0;}
    }
    if(found>=0){ if(found<=k) found+=P*((k-found)/P+1); printf("%ld %ld\n",k,found);}
  }
}
