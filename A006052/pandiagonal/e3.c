// Faster stage-2 kernel: for a given mod-7 digit pattern Y, count high-digit arrays X bit by bit using GF(2) linear algebra.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include "nprime7.h"
#define N 7
#define NN 49
#define NL 28
typedef unsigned long long u64; typedef uint32_t u32;
#define PC(x) __builtin_popcountll(x)
#define PAR(x) (__builtin_popcountll(x)&1)
static u64 rs[2];
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static inline u64 rnd(void){u64 s0=rs[0],s1=rs[1],r=s0+s1;s1^=s0;rs[0]=rotl(s0,24)^s1^(s1<<16);rs[1]=rotl(s1,37);return r;}
static inline u32 below(u32 n){return (u32)(((u64)(u32)(rnd()>>32)*n)>>32);}
static int lines[NL][N]; static u32 lmask[NN]; static u64 LM[NL];
static int rank_; static int pivcell[NL]; static u64 rowmask[NL]; static u32 rowcomb[NL]; static int nzero; static u32 zerocomb[NL];
static int nfree; static int freecell[NN]; static u64 nvec[32]; static u64 T[3][256];
static inline u64 cellsOf(u32 z){ return T[0][z&255]^T[1][(z>>8)&255]^T[2][z>>16]; }
static void init_lines(void){
  int nl=0; int nrm[4][2]={{1,0},{0,1},{1,1},{1,6}};
  for(int d=0;d<4;d++) for(int t=0;t<N;t++){ int m=0; for(int i=0;i<N;i++) for(int j=0;j<N;j++) if((nrm[d][0]*i+nrm[d][1]*j)%N==t) lines[nl][m++]=i*N+j; nl++; }
  for(int l=0;l<NL;l++) for(int j=0;j<N;j++){ int c=lines[l][j]; lmask[c]|=1u<<l; LM[l]|=1ULL<<c; }
  u64 r[NL]; u32 cb[NL]; for(int l=0;l<NL;l++){ r[l]=LM[l]; cb[l]=1u<<l; }
  rank_=0;
  for(int c=0;c<NN;c++){ int p=-1; for(int i=rank_;i<NL;i++) if((r[i]>>c)&1){p=i;break;} if(p<0) continue;
    u64 tr=r[p]; r[p]=r[rank_]; r[rank_]=tr; u32 tc=cb[p]; cb[p]=cb[rank_]; cb[rank_]=tc;
    for(int i=0;i<NL;i++) if(i!=rank_ && ((r[i]>>c)&1)){ r[i]^=r[rank_]; cb[i]^=cb[rank_]; }
    pivcell[rank_]=c; rank_++; }
  for(int i=0;i<rank_;i++){ rowmask[i]=r[i]; rowcomb[i]=cb[i]; }
  nzero=0; for(int i=rank_;i<NL;i++) zerocomb[nzero++]=cb[i];
  u64 pm=0; for(int i=0;i<rank_;i++) pm|=1ULL<<pivcell[i];
  nfree=0; for(int c=0;c<NN;c++) if(!((pm>>c)&1)){ u64 v=1ULL<<c; for(int i=0;i<rank_;i++) if((rowmask[i]>>c)&1) v|=1ULL<<pivcell[i]; freecell[nfree]=c; nvec[nfree++]=v; }
  for(int b=0;b<3;b++) for(int z=0;z<256;z++){ u64 v=0; for(int q=0;q<8;q++) if((z>>q)&1) v^=nvec[b*8+q]; T[b][z]=v; }
}
static inline int particular(u32 rhs,u64*p){ for(int j=0;j<nzero;j++) if(PAR((u64)(zerocomb[j]&rhs))) return 0; u64 v=0; for(int i=0;i<rank_;i++) if(PAR((u64)(rowcomb[i]&rhs))) v|=1ULL<<pivcell[i]; *p=v; return 1; }
// solve group-parity equations in the 24 free parameters; returns dimension d (or -1 if inconsistent), base and basis in cell space
static int group_solve(int m,const u64*G,const int*tg,u64 p,u64*base,u64*v){
  u32 prow[24]; int prhs[24]; int pbit[24]; int np=0;
  for(int e=0;e<m;e++){
    u32 cf=0; for(int f=0;f<nfree;f++) if(PAR(nvec[f]&G[e])) cf|=1u<<f;
    int rh=tg[e]^PAR(p&G[e]);
    for(int i=0;i<np;i++) if((cf>>pbit[i])&1){ cf^=prow[i]; rh^=prhs[i]; }
    if(!cf){ if(rh) return -1; continue; }
    int b=__builtin_ctz(cf);
    for(int i=0;i<np;i++) if((prow[i]>>b)&1){ prow[i]^=cf; prhs[i]^=rh; }
    prow[np]=cf; prhs[np]=rh; pbit[np]=b; np++;
  }
  u32 q=0, pm=0; for(int i=0;i<np;i++){ pm|=1u<<pbit[i]; if(prhs[i]) q|=1u<<pbit[i]; }
  *base=p^cellsOf(q); int d=0;
  for(int g=0;g<nfree;g++) if(!((pm>>g)&1)){ u32 z=1u<<g; for(int i=0;i<np;i++) if((prow[i]>>g)&1) z|=1u<<pbit[i]; v[d++]=cellsOf(z); }
  return d;
}
static int Y[NN]; static u64 Lm[N]; static int kk[NL];
static u64 st_x0,st_x1,st_sol;
static void check_square(u64 x0,u64 x1,u64 x2){
  int a[NN]; u64 seen=0;
  for(int c=0;c<NN;c++){ int X=((x0>>c)&1)+2*((x1>>c)&1)+4*((x2>>c)&1); a[c]=7*X+Y[c]+1; if(a[c]<1||a[c]>49||((seen>>a[c])&1)){ fprintf(stderr,"BAD perm\n"); exit(1);} seen|=1ULL<<a[c]; }
  for(int l=0;l<NL;l++){ int s=0; for(int j=0;j<N;j++) s+=a[lines[l][j]]; if(s!=175){ fprintf(stderr,"BAD sum\n"); exit(1);} }
}
static void solve_Y(void){
  for(int y=0;y<N;y++) Lm[y]=0; for(int c=0;c<NN;c++) Lm[Y[c]]|=1ULL<<c;
  u32 t0=0; for(int l=0;l<NL;l++){ int s=0; for(int j=0;j<N;j++) s+=Y[lines[l][j]]; kk[l]=24-s/7; if(kk[l]&1) t0|=1u<<l; }
  u64 p0; if(!particular(t0,&p0)) return;
  int tg7[N]; for(int y=0;y<N;y++) tg7[y]=1;
  u64 base0, v0[24]; int d0=group_solve(N,Lm,tg7,p0,&base0,v0); if(d0<0) return;
  u64 x0=base0;
  for(u32 it=0;;){
    int ok=1; for(int y=0;y<N;y++) if(PC(x0&Lm[y])!=3){ ok=0; break; }
    if(ok){
      st_x0++;
      int d[NL]; u32 t1=0; int bad=0;
      for(int l=0;l<NL;l++){ d[l]=kk[l]-PC(x0&LM[l]); if(d[l]<0){bad=1;break;} if((d[l]>>1)&1) t1|=1u<<l; }
      u64 p1;
      if(!bad && particular(t1,&p1)){
        u64 G[14]; int tg[14]; for(int y=0;y<N;y++){ G[2*y]=Lm[y]&~x0; tg[2*y]=0; G[2*y+1]=Lm[y]&x0; tg[2*y+1]=1; }
        u64 base1, v1[24]; int d1=group_solve(14,G,tg,p1,&base1,v1);
        if(d1>=0){
          u64 x1=base1;
          for(u32 jt=0;;){
            int ok1=1; for(int y=0;y<N;y++) if(PC(x1&G[2*y])!=2||PC(x1&G[2*y+1])!=1){ ok1=0; break; }
            if(ok1){
              st_x1++;
              int need[NL]; int feas=1; u32 r=0;
              for(int l=0;l<NL;l++){ int e=d[l]-2*PC(x1&LM[l]); if(e<0){feas=0;break;} need[l]=e>>2; if(need[l]&1) r|=1u<<l; }
              if(feas){
                // pairs: within each level the two cells of each (x0,x1) class except (1,1)
                u64 cls[3]={~x0&~x1, ~x0&x1, x0&~x1}; u64 Bm=0; u32 col[21]; u64 Dm[21]; int np=0;
                for(int y=0;y<N;y++) for(int q=0;q<3;q++){ u64 m=Lm[y]&cls[q]; int a=__builtin_ctzll(m); m&=m-1; int b=__builtin_ctzll(m);
                  Bm|=1ULL<<b; r^=lmask[b]; col[np]=lmask[a]^lmask[b]; Dm[np]=(1ULL<<a)|(1ULL<<b); np++; }
                // solve XOR_{j in u} col[j] = r
                u32 bas[21]; u32 bcomb[21]; int bbit[21]; int nb=0; u32 freecomb[21]; int nfr=0;
                for(int j=0;j<21;j++){ u32 c=col[j], cm=1u<<j; for(int i=0;i<nb;i++) if((c>>bbit[i])&1){ c^=bas[i]; cm^=bcomb[i]; }
                  if(!c){ freecomb[nfr++]=cm; continue; } bas[nb]=c; bcomb[nb]=cm; bbit[nb]=__builtin_ctz(c); nb++; }
                u32 rr=r, um=0; for(int i=0;i<nb;i++) if((rr>>bbit[i])&1){ rr^=bas[i]; um^=bcomb[i]; }
                if(!rr){
                  for(u32 s=0;s<(1u<<nfr);s++){
                    u32 u=um; for(int i=0;i<nfr;i++) if((s>>i)&1) u^=freecomb[i];
                    u64 x2=Bm; for(int j=0;j<21;j++) if((u>>j)&1) x2^=Dm[j];
                    int good=1; for(int l=0;l<NL;l++) if(PC(x2&LM[l])!=need[l]){ good=0; break; }
                    if(good){ st_sol++; if(st_sol<=20) check_square(x0,x1,x2); }
                  }
                }
              }
            }
            jt++; if(jt>>d1) break; x1^=v1[__builtin_ctz(jt)];
          }
        }
      }
    }
    it++; if(it>>d0) break; x0^=v0[__builtin_ctz(it)];
  }
}
int main(int argc,char**argv){
  long want=argc>1?atol(argv[1]):10; u64 seed=argc>2?strtoull(argv[2],0,10):1; int quiet=(argc>3&&argv[3][0]=='q');
  rs[0]=0x9E3779B97F4A7C15ULL^(seed*0x9E3779B97F4A7C15ULL); rs[1]=0xD1B54A32D192ED03ULL+seed; for(int i=0;i<20;i++) rnd();
  init_lines();
  if(!quiet) printf("line system rank over GF(2): %d, free cells %d\n",rank_,nfree);
  u64 draws=0; long got=0; double s2=0; double tsolve=0;
  while(got<want){
    draws++; int t[NB]; for(int k=0;k<NB;k++) t[k]=below(7);
    int cnt[N]={0}; int ok=1;
    for(int c=0;c<NN;c++){ int v=3; for(int k=0;k<NB;k++) v+=t[k]*nprime[k][c]; v%=7; Y[c]=v; if(++cnt[v]>7){ ok=0; break; } }
    if(!ok) continue;
    got++; u64 a0=st_x0,a1=st_x1,a2=st_sol; clock_t c0=clock();
    solve_Y(); tsolve+=(double)(clock()-c0)/CLOCKS_PER_SEC;
    double ns=(double)(st_sol-a2); s2+=ns*ns;
    if(!quiet) printf("Y#%ld: x0-patterns %llu, (x0,x1)-patterns %llu, squares %llu\n",got,st_x0-a0,st_x1-a1,st_sol-a2);
  }
  printf("RESULT seed %llu draws %llu balanced %ld sum_x0 %llu sum_x1 %llu sum_sol %llu sumsq_sol %.6e solve_ms_per_Y %.2f\n",seed,draws,got,st_x0,st_x1,st_sol,s2,1000*tsolve/got);
  return 0;
}
