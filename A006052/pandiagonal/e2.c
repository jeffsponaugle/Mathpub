// Pandiagonal 7x7: sample the mod-7 digit pattern Y uniformly from its affine space, keep balanced ones,
// and count all high-digit arrays X (a = 7X + Y + 1) by bitwise meet-in-the-middle. Estimates the total count.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "nprime7.h"
#define N 7
#define NN 49
#define NL 28
typedef unsigned long long u64; typedef uint32_t u32;
static u64 rs[2];
static inline u64 rotl(u64 x,int k){return (x<<k)|(x>>(64-k));}
static inline u64 rnd(void){u64 s0=rs[0],s1=rs[1],r=s0+s1;s1^=s0;rs[0]=rotl(s0,24)^s1^(s1<<16);rs[1]=rotl(s1,37);return r;}
static inline u32 below(u32 n){return (u32)(((u64)(u32)(rnd()>>32)*n)>>32);}
static int lines[NL][N]; static u32 lmask[NN]; static int clines[NN][4];
static int sub3[35][3], pair4[6][2];
static int Y[NN], L[N][N], kk[NL];
// hash-chain table for MITM
#define HB 22
static int head[1<<HB]; static int nxt[1600000]; static u32 keyv[1600000];
static inline u32 hsh(u32 k){ return (k*2654435761u)>>(32-HB); }
static u64 st_x0, st_x1, st_sol; static int printed=0;
static int X[NN];
// x2 stage
static int pr[21][2]; static int rem[22][NL]; static int need[NL]; static u64 solcount; static int x2c[21];
static void verify_and_maybe_print(void){
  int a[NN]; u64 seen=0;
  for(int c=0;c<NN;c++){ a[c]=7*X[c]+Y[c]+1; if(a[c]<1||a[c]>49||((seen>>a[c])&1)){ fprintf(stderr,"BAD: not a permutation\n"); exit(1);} seen|=1ULL<<a[c]; }
  for(int l=0;l<NL;l++){ int s=0; for(int j=0;j<N;j++) s+=a[lines[l][j]]; if(s!=175){ fprintf(stderr,"BAD: line sum %d\n",s); exit(1);} }
  if(printed<2){ printed++; printf("sample square:\n"); for(int i=0;i<N;i++){ for(int j=0;j<N;j++) printf("%3d",a[i*N+j]); printf("\n"); } }
}
static void dfs2(int i){
  if(i==21){ for(int l=0;l<NL;l++) if(need[l]) return; solcount++;
    if(solcount<=3){ for(int j=0;j<21;j++){ X[pr[j][x2c[j]]]+=4; } verify_and_maybe_print(); for(int j=0;j<21;j++){ X[pr[j][x2c[j]]]-=4; } }
    return; }
  for(int ch=0;ch<2;ch++){
    int c=pr[i][ch]; int ok=1;
    for(int q=0;q<4;q++) need[clines[c][q]]--;
    for(int q=0;q<4&&ok;q++) if(need[clines[c][q]]<0) ok=0;
    if(ok){ for(int l=0;l<NL;l++) if(need[l]>rem[i+1][l]){ ok=0; break; } }
    if(ok){ x2c[i]=ch; dfs2(i+1); }
    for(int q=0;q<4;q++) need[clines[c][q]]++;
  }
}
static void solve_Y(void){
  int cnt[N]={0};
  for(int c=0;c<NN;c++) L[Y[c]][cnt[Y[c]]++]=c;
  for(int l=0;l<NL;l++){ int s=0; for(int j=0;j<N;j++) s+=Y[lines[l][j]]; if(s%7){ fprintf(stderr,"line sum of Y not divisible by 7\n"); exit(1);} kk[l]=24-s/7; }
  // ---- stage x0: per level choose the 3 cells with odd X
  static u32 m0[N][35]; u32 tgt=0;
  for(int l=0;l<NL;l++) if(kk[l]&1) tgt|=1u<<l;
  for(int y=0;y<N;y++) for(int o=0;o<35;o++) m0[y][o]=lmask[L[y][sub3[o][0]]]^lmask[L[y][sub3[o][1]]]^lmask[L[y][sub3[o][2]]];
  memset(head,-1,sizeof head); int ne=0;
  for(int a=0;a<35;a++) for(int b=0;b<35;b++){ u32 kab=m0[0][a]^m0[1][b]; for(int c=0;c<35;c++){ u32 kc=kab^m0[2][c]; for(int d=0;d<35;d++){ u32 k=kc^m0[3][d]; u32 h=hsh(k); keyv[ne]=k; nxt[ne]=head[h]; head[h]=ne; ne++; } } }
  static int x0sol[400000][7]; int nx0=0;
  for(int e=0;e<35;e++) for(int f=0;f<35;f++) for(int g=0;g<35;g++){
    u32 k=tgt^m0[4][e]^m0[5][f]^m0[6][g];
    for(int p=head[hsh(k)];p>=0;p=nxt[p]) if(keyv[p]==k){ if(nx0<400000){ int q=p; x0sol[nx0][3]=q%35; q/=35; x0sol[nx0][2]=q%35; q/=35; x0sol[nx0][1]=q%35; q/=35; x0sol[nx0][0]=q; x0sol[nx0][4]=e; x0sol[nx0][5]=f; x0sol[nx0][6]=g; } nx0++; }
  }
  if(nx0>400000){ fprintf(stderr,"x0 overflow %d\n",nx0); exit(1); }
  st_x0+=nx0;
  // ---- stage x1 for each x0
  static int h1[1<<17]; static int n1[110000]; static u32 k1[110000];
  for(int s=0;s<nx0;s++){
    int E[N][4],O[N][3]; int cnt0[NL]={0}; int x0[NN]={0};
    for(int y=0;y<N;y++){ int o=x0sol[s][y]; int isodd[N]={0}; for(int q=0;q<3;q++) isodd[sub3[o][q]]=1; int ne2=0,no=0; for(int q=0;q<N;q++){ int c=L[y][q]; if(isodd[q]){ O[y][no++]=c; x0[c]=1; for(int z=0;z<4;z++) cnt0[clines[c][z]]++; } else E[y][ne2++]=c; } }
    u32 t1=0; int bad=0;
    for(int l=0;l<NL;l++){ int d=kk[l]-cnt0[l]; if(d<0||(d&1)){ bad=1; break; } if((d>>1)&1) t1|=1u<<l; }
    if(bad) continue;
    static u32 m1[N][18];
    for(int y=0;y<N;y++) for(int p=0;p<6;p++) for(int o=0;o<3;o++) m1[y][p*3+o]=lmask[E[y][pair4[p][0]]]^lmask[E[y][pair4[p][1]]]^lmask[O[y][o]];
    memset(h1,-1,sizeof h1); int n=0;
    for(int a=0;a<18;a++) for(int b=0;b<18;b++){ u32 kab=m1[0][a]^m1[1][b]; for(int c=0;c<18;c++){ u32 kc=kab^m1[2][c]; for(int d=0;d<18;d++){ u32 k=kc^m1[3][d]; u32 h=(k*2654435761u)>>15; k1[n]=k; n1[n]=h1[h]; h1[h]=n; n++; } } }
    for(int e=0;e<18;e++) for(int f=0;f<18;f++) for(int g=0;g<18;g++){
      u32 k=t1^m1[4][e]^m1[5][f]^m1[6][g];
      for(int p=h1[(k*2654435761u)>>15];p>=0;p=n1[p]) if(k1[p]==k){
        st_x1++;
        int ch[N]; int q=p; ch[3]=q%18; q/=18; ch[2]=q%18; q/=18; ch[1]=q%18; q/=18; ch[0]=q; ch[4]=e; ch[5]=f; ch[6]=g;
        int cnt1[NL]={0}; int x1[NN]={0};
        for(int y=0;y<N;y++){ int pp=ch[y]/3, oo=ch[y]%3; int cs[3]={E[y][pair4[pp][0]],E[y][pair4[pp][1]],O[y][oo]}; for(int z=0;z<3;z++){ x1[cs[z]]=1; for(int w=0;w<4;w++) cnt1[clines[cs[z]][w]]++; } }
        int ok=1; for(int l=0;l<NL;l++){ int d=kk[l]-cnt0[l]-2*cnt1[l]; if(d<0||(d&3)){ ok=0; break; } need[l]=d>>2; }
        if(!ok) continue;
        // pairs for x2
        int np=0;
        for(int y=0;y<N;y++){ int e0[2],e1[2],o0[2]; int a0=0,a1=0,b0=0;
          for(int z=0;z<4;z++){ int c=E[y][z]; if(x1[c]) e1[a1++]=c; else e0[a0++]=c; }
          for(int z=0;z<3;z++){ int c=O[y][z]; if(!x1[c]) o0[b0++]=c; }
          pr[np][0]=e0[0]; pr[np][1]=e0[1]; np++; pr[np][0]=e1[0]; pr[np][1]=e1[1]; np++; pr[np][0]=o0[0]; pr[np][1]=o0[1]; np++; }
        memset(rem[21],0,sizeof rem[21]);
        for(int i=20;i>=0;i--){ memcpy(rem[i],rem[i+1],sizeof rem[i]); u32 mm=lmask[pr[i][0]]|lmask[pr[i][1]]; for(int l=0;l<NL;l++) if((mm>>l)&1) rem[i][l]++; }
        int feas=1; for(int l=0;l<NL;l++) if(need[l]>rem[0][l]){ feas=0; break; }
        if(!feas) continue;
        for(int c=0;c<NN;c++) X[c]=x0[c]+2*x1[c];
        u64 before=solcount; dfs2(0); st_sol+=solcount-before;
      }
    }
  }
}
int main(int argc,char**argv){
  long want=argc>1?atol(argv[1]):10; u64 seed=argc>2?strtoull(argv[2],0,10):1; int quiet=(argc>3&&argv[3][0]=='q');
  rs[0]=0x9E3779B97F4A7C15ULL^(seed*0x9E3779B97F4A7C15ULL); rs[1]=0xD1B54A32D192ED03ULL+seed; for(int i=0;i<20;i++) rnd();
  int nl=0; int nrm[4][2]={{1,0},{0,1},{1,1},{1,6}};
  for(int d=0;d<4;d++) for(int t=0;t<N;t++){ int m=0; for(int i=0;i<N;i++) for(int j=0;j<N;j++) if((nrm[d][0]*i+nrm[d][1]*j)%N==t) lines[nl][m++]=i*N+j; nl++; }
  int cl[NN]={0}; for(int l=0;l<NL;l++) for(int j=0;j<N;j++){ int c=lines[l][j]; lmask[c]|=1u<<l; clines[c][cl[c]++]=l; }
  int ns=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) for(int c=b+1;c<N;c++){ sub3[ns][0]=a; sub3[ns][1]=b; sub3[ns][2]=c; ns++; }
  int np=0; for(int a=0;a<4;a++) for(int b=a+1;b<4;b++){ pair4[np][0]=a; pair4[np][1]=b; np++; }
  u64 draws=0; long got=0; double s1=0,s2=0;
  if(argc>3 && !strcmp(argv[3],"bal")){   // balance probability only
    u64 hit=0; for(u64 d=0;d<(u64)want;d++){ int t[NB]; for(int k=0;k<NB;k++) t[k]=below(7); int cnt[N]={0}; int ok=1;
      for(int c=0;c<NN;c++){ int v=3; for(int k=0;k<NB;k++) v+=t[k]*nprime[k][c]; v%=7; if(++cnt[v]>7){ ok=0; break; } } hit+=ok; }
    printf("BAL seed %llu draws %ld balanced %llu\n",seed,want,hit); return 0; }
  int selftest = (argc>3 && !strcmp(argv[3],"self"));
  while(got<want){
    draws++; int t[NB]; for(int k=0;k<NB;k++) t[k]=below(7);
    int cnt[N]={0}; int ok=1;
    for(int c=0;c<NN;c++){ int v=3; for(int k=0;k<NB;k++) v+=t[k]*nprime[k][c]; v%=7; Y[c]=v; if(++cnt[v]>7){ ok=0; break; } }
    if(!ok) continue;
    got++; u64 a0=st_x0,a1=st_x1,a2=st_sol;
    solve_Y();
    double ns2=(double)(st_sol-a2); s1+=ns2; s2+=ns2*ns2;
    if(!quiet) printf("Y#%ld: x0-patterns %llu, (x0,x1)-patterns %llu, squares %llu\n",got,st_x0-a0,st_x1-a1,st_sol-a2);
    if(selftest){
      int Y0[NN]; memcpy(Y0,Y,sizeof Y0); const char*nm[5]={"complement","transpose","scale by 2","rows<->diagonals map","translation"};
      for(int tr=0;tr<5;tr++){
        for(int i=0;i<N;i++) for(int j=0;j<N;j++){ int v;
          if(tr==0) v=6-Y0[i*N+j]; else if(tr==1) v=Y0[j*N+i]; else if(tr==2) v=Y0[((2*i)%N)*N+(2*j)%N];
          else if(tr==3) v=Y0[((i+j)%N)*N+((j-i+N)%N)]; else v=Y0[((i+1)%N)*N+((j+3)%N)];
          Y[i*N+j]=v; }
        u64 b0=st_x0,b1=st_x1,b2=st_sol; solve_Y();
        printf("    %-22s x0 %llu  (x0,x1) %llu  squares %llu  %s\n",nm[tr],st_x0-b0,st_x1-b1,st_sol-b2,(st_sol-b2)==(u64)ns2?"ok":"MISMATCH");
      }
    }
    fflush(stdout);
  }
  printf("RESULT seed %llu draws %llu balanced %ld sum_x0 %llu sum_x1 %llu sum_sol %llu sumsq_sol %.6e\n",seed,draws,got,st_x0,st_x1,st_sol,s2);
  return 0;
}
