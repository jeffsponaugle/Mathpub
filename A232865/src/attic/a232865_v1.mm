// a232865: search for primes p = prime(m) such that m | sum_{k<=m} prime(k)^7  (OEIS A232865 / A125826).
//
// State (x, m, S): all primes <= x have been processed, m = pi(x), S = sum_{p<=x} p^7 (exact, 512-bit).
// Work proceeds in batches of K sub-blocks of L numbers each:
//   * CPU threads sieve sub-blocks with primesieve and write u16 prime gaps + group descriptors
//     (G primes per group) straight into shared Metal buffers.
//   * GPU kernel 1 computes the exact sum of p^7 for every group.
//   * CPU forms the exact prefix sums (S before each group).
//   * GPU kernel 2 walks every group again, keeps the running exact S, and tests m | S for odd m
//     (even m can never divide S because S(m) == m-1 (mod 2)). It also writes each group's final S,
//     which must equal the next group's prefix: a full consistency check between the two kernels.
//   * A few random groups per batch are recomputed on the CPU and compared with the GPU sums.
// The GPU of batch k overlaps with the CPU sieving of batch k+1 (double buffering).
#import <Metal/Metal.h>
#import <Foundation/Foundation.h>
#include <primesieve.hpp>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <thread>
#include <atomic>
#include <chrono>
#include <random>
#include <unistd.h>

typedef unsigned __int128 u128; typedef uint64_t u64; typedef uint32_t u32; typedef uint16_t u16;

struct Group { u64 anchor; u64 pidx; u32 gstart; u32 count; };   // must match MSL struct

struct Big { u64 w[8]; };
static inline void big_add(Big& a, const u64* b){ u64 c=0; for(int i=0;i<8;i++){ u128 z=(u128)a.w[i]+b[i]+c; a.w[i]=(u64)z; c=(u64)(z>>64);} }
static std::string big_hex(const Big& a){ char buf[8*16+1]; std::string s; for(int i=7;i>=0;i--){ snprintf(buf,sizeof buf,"%016llx",(unsigned long long)a.w[i]); s+=buf;} size_t k=s.find_first_not_of('0'); return k==std::string::npos? "0": s.substr(k); }
static bool big_from_hex(Big& a, const std::string& h){ memset(&a,0,sizeof a); int n=(int)h.size(); if(n>128) return false; for(int i=0;i<n;i++){ char ch=h[n-1-i]; int v; if(ch>='0'&&ch<='9')v=ch-'0'; else if(ch>='a'&&ch<='f')v=ch-'a'+10; else if(ch>='A'&&ch<='F')v=ch-'A'+10; else return false; a.w[i/16]|=(u64)v<<(4*(i%16)); } return true; }

// ---- CPU reference arithmetic (used for spot checks / --verify) ----
static inline void pow7_cpu(u64 p, u64 r[7]){
  u128 t=(u128)p*p; u64 a[2]={(u64)t,(u64)(t>>64)};
  u64 b[3]; { u128 x=(u128)a[0]*p; b[0]=(u64)x; x>>=64; x+=(u128)a[1]*p; b[1]=(u64)x; b[2]=(u64)(x>>64); }
  u64 c[6]={0,0,0,0,0,0};
  for(int i=0;i<3;i++){ u128 cy=0; for(int j=0;j<3;j++){ u128 z=(u128)b[i]*b[j]+c[i+j]+cy; c[i+j]=(u64)z; cy=z>>64;} c[i+3]=(u64)cy; }
  u128 cy=0; for(int i=0;i<6;i++){ u128 z=(u128)c[i]*p+cy; r[i]=(u64)z; cy=z>>64; } r[6]=(u64)cy;
}
static inline u64 inv64(u64 m){ u64 x=(3*m)^2; x*=2-m*x; x*=2-m*x; x*=2-m*x; x*=2-m*x; return x; }
static inline bool divides_cpu(const u64*S,u64 m){ u64 mi=inv64(m); u64 c=0; for(int i=0;i<8;i++){u64 s=S[i]; u64 x=s-c; u64 b=s<c; u64 q=x*mi; c=(u64)(((u128)q*m)>>64)+b;} return c==0; }

static const char* kShaderSrc = R"MSL(
#include <metal_stdlib>
using namespace metal;
struct Group { ulong anchor; ulong pidx; uint gstart; uint count; };

template<int N, int M>
inline void mul_nm(thread const uint* a, thread const uint* b, thread uint* r) {
  for (int k = 0; k < N + M; k++) r[k] = 0;
  for (int i = 0; i < N; i++) {
    ulong carry = 0;
    for (int j = 0; j < M; j++) {
      ulong t = (ulong)a[i] * (ulong)b[j] + (ulong)r[i + j] + carry;
      r[i + j] = (uint)t; carry = t >> 32;
    }
    r[i + M] = (uint)carry;
  }
}
// p < 2^64 ; result 14 limbs (p^7 < 2^448)
inline void pow7(ulong p, thread uint* r) {
  uint a[2] = { (uint)p, (uint)(p >> 32) };
  uint p2[4]; mul_nm<2,2>(a, a, p2);
  uint p3[6]; mul_nm<4,2>(p2, a, p3);
  uint p6[12]; mul_nm<6,6>(p3, p3, p6);
  mul_nm<12,2>(p6, a, r);
}
inline void add_to(thread uint* acc, thread const uint* r) {
  ulong c = 0;
  for (int i = 0; i < 14; i++) { c += (ulong)acc[i] + (ulong)r[i]; acc[i] = (uint)c; c >>= 32; }
  for (int i = 14; i < 16; i++) { c += (ulong)acc[i]; acc[i] = (uint)c; c >>= 32; }
}
inline bool divides7(thread const uint* S, ulong m) {
  ulong inv = (3 * m) ^ 2;
  inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv; inv *= 2 - m * inv;
  ulong c = 0;
  for (int i = 0; i < 8; i++) {
    ulong s = (ulong)S[2 * i] | ((ulong)S[2 * i + 1] << 32);
    ulong x = s - c; ulong b = (s < c) ? 1ul : 0ul;
    ulong q = x * inv;
    c = mulhi(q, m) + b;
  }
  return c == 0;
}
kernel void group_sums(device const ushort* gaps [[buffer(0)]],
                       device const Group* groups [[buffer(1)]],
                       device uint* sums [[buffer(2)]],
                       constant uint& ngroups [[buffer(3)]],
                       uint gid [[thread_position_in_grid]]) {
  if (gid >= ngroups) return;
  Group g = groups[gid];
  uint acc[16];
  for (int i = 0; i < 16; i++) acc[i] = 0;
  ulong p = g.anchor;
  for (uint k = 0; k < g.count; k++) {
    p += gaps[g.gstart + k];
    uint r[14]; pow7(p, r);
    add_to(acc, r);
  }
  for (int i = 0; i < 16; i++) sums[gid * 16 + i] = acc[i];
}
kernel void group_test(device const ushort* gaps [[buffer(0)]],
                       device const Group* groups [[buffer(1)]],
                       device const uint* pre [[buffer(2)]],
                       device uint* ends [[buffer(3)]],
                       device atomic_uint* nhits [[buffer(4)]],
                       device ulong* hits [[buffer(5)]],
                       constant uint& ngroups [[buffer(6)]],
                       constant ulong& mbatch [[buffer(7)]],
                       uint gid [[thread_position_in_grid]]) {
  if (gid >= ngroups) return;
  Group g = groups[gid];
  uint S[16];
  for (int i = 0; i < 16; i++) S[i] = pre[gid * 16 + i];
  ulong p = g.anchor;
  ulong m = mbatch + g.pidx;
  for (uint k = 0; k < g.count; k++) {
    p += gaps[g.gstart + k];
    uint r[14]; pow7(p, r);
    add_to(S, r);
    m += 1;
    if ((m & 1ul) && divides7(S, m)) {
      uint h = atomic_fetch_add_explicit(nhits, 1u, memory_order_relaxed);
      if (h < 1024) { hits[2 * h] = m; hits[2 * h + 1] = p; }
    }
  }
  for (int i = 0; i < 16; i++) ends[gid * 16 + i] = S[i];
}
)MSL";

struct Opts {
  u64 x=0, m=0; Big S{}; bool haveS=false;
  u64 endx=0; int threads=0; u64 L=1ull<<31; int K=16; u32 G=512;
  std::string state, log, hitsfile; bool verify=false; int spot=8; int maxbatches=0;
};

static FILE* g_log=nullptr;
static void logmsg(const char* fmt, ...) __attribute__((format(printf,1,2)));
static void logmsg(const char* fmt, ...){
  char buf[4096]; va_list ap; va_start(ap,fmt); vsnprintf(buf,sizeof buf,fmt,ap); va_end(ap);
  time_t t=time(nullptr); char ts[64]; strftime(ts,sizeof ts,"%Y-%m-%d %H:%M:%S",localtime(&t));
  fprintf(stderr,"[%s] %s\n",ts,buf); fflush(stderr);
  if(g_log){ fprintf(g_log,"[%s] %s\n",ts,buf); fflush(g_log); }
}

static bool load_state(const std::string& fn, Opts& o){
  FILE* f=fopen(fn.c_str(),"r"); if(!f) return false;
  char key[64], val[256]; bool hx=false,hm=false,hs=false;
  while(fscanf(f,"%63s %255s",key,val)==2){
    if(!strcmp(key,"x")){ o.x=strtoull(val,0,10); hx=true; }
    else if(!strcmp(key,"m")){ o.m=strtoull(val,0,10); hm=true; }
    else if(!strcmp(key,"S")){ hs=big_from_hex(o.S,val); }
  }
  fclose(f); o.haveS=hs; return hx&&hm&&hs;
}
static void save_state(const std::string& fn, u64 x, u64 m, const Big& S){
  std::string tmp=fn+".tmp";
  FILE* f=fopen(tmp.c_str(),"w"); if(!f){ logmsg("ERROR cannot write %s",tmp.c_str()); exit(2); }
  fprintf(f,"x %llu\nm %llu\nS %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  fflush(f); fsync(fileno(f)); fclose(f);
  if(rename(tmp.c_str(),fn.c_str())!=0){ logmsg("ERROR rename state"); exit(2); }
}

struct BatchBuf {
  id<MTLBuffer> gaps, groups, sums, pre, ends;
  u64 base=0, len=0;           // numbers [base, base+len)
  int nsub=0;
  std::vector<u64> subcount;   // primes per sub-block
  u64 total=0;
};

int main(int argc, char** argv){
  @autoreleasepool {
  Opts o;
  for(int i=1;i<argc;i++){
    std::string a=argv[i]; auto nx=[&](){ if(i+1>=argc){fprintf(stderr,"missing value for %s\n",a.c_str()); exit(1);} return std::string(argv[++i]); };
    if(a=="--x") o.x=strtoull(nx().c_str(),0,10);
    else if(a=="--m") o.m=strtoull(nx().c_str(),0,10);
    else if(a=="--S"){ if(!big_from_hex(o.S,nx())){fprintf(stderr,"bad S\n");return 1;} o.haveS=true; }
    else if(a=="--end") o.endx=strtoull(nx().c_str(),0,10);
    else if(a=="--threads") o.threads=atoi(nx().c_str());
    else if(a=="--L") o.L=strtoull(nx().c_str(),0,10);
    else if(a=="--K") o.K=atoi(nx().c_str());
    else if(a=="--G") o.G=(u32)atoi(nx().c_str());
    else if(a=="--state") o.state=nx();
    else if(a=="--log") o.log=nx();
    else if(a=="--hits") o.hitsfile=nx();
    else if(a=="--verify") o.verify=true;
    else if(a=="--spot") o.spot=atoi(nx().c_str());
    else if(a=="--maxbatches") o.maxbatches=atoi(nx().c_str());
    else { fprintf(stderr,"unknown option %s\n",a.c_str()); return 1; }
  }
  if(!o.log.empty()) g_log=fopen(o.log.c_str(),"a");
  if(!o.state.empty()){
    Opts s=o; if(load_state(o.state,s)){ o.x=s.x; o.m=s.m; o.S=s.S; o.haveS=true; logmsg("resumed from %s: x=%llu m=%llu",o.state.c_str(),(unsigned long long)o.x,(unsigned long long)o.m); }
  }
  if(!o.haveS || o.endx<=o.x){ fprintf(stderr,"need --x --m --S (or a state file) and --end > x\n"); return 1; }
  if(o.L > (1ull<<32) - 4096){ fprintf(stderr,"L too large\n"); return 1; }
  if(o.threads<=0) o.threads=(int)std::thread::hardware_concurrency();
  primesieve::set_sieve_size(2048);

  id<MTLDevice> dev = MTLCreateSystemDefaultDevice();
  if(!dev){ fprintf(stderr,"no Metal device\n"); return 1; }
  NSError* err=nil;
  MTLCompileOptions* copt=[MTLCompileOptions new];
  id<MTLLibrary> lib=[dev newLibraryWithSource:[NSString stringWithUTF8String:kShaderSrc] options:copt error:&err];
  if(!lib){ fprintf(stderr,"shader compile failed: %s\n",[[err description] UTF8String]); return 1; }
  id<MTLComputePipelineState> psSum=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"group_sums"] error:&err];
  id<MTLComputePipelineState> psTest=[dev newComputePipelineStateWithFunction:[lib newFunctionWithName:@"group_test"] error:&err];
  if(!psSum||!psTest){ fprintf(stderr,"pipeline failed: %s\n",[[err description] UTF8String]); return 1; }
  id<MTLCommandQueue> q=[dev newCommandQueue];

  // capacities
  double lnx = log((double)std::max<u64>(o.x, 1000));
  u64 gapcap = (u64)((double)o.L/ (lnx-1.2) * 1.06) + 20000;   // per sub-block, generous
  u64 grpcap = gapcap / o.G + 2;
  u64 totGaps = gapcap*o.K, totGrp = grpcap*o.K;
  if(totGaps >= (1ull<<32)){ fprintf(stderr,"gap buffer too large for u32 index; reduce K or L\n"); return 1; }
  logmsg("device %s; threads=%d L=%llu K=%d G=%u gapcap=%llu grpcap=%llu (%.2f GB/buffer set)",
       [[dev name] UTF8String], o.threads,(unsigned long long)o.L,o.K,o.G,(unsigned long long)gapcap,(unsigned long long)grpcap,
       (totGaps*2.0 + totGrp*(sizeof(Group)+64*3.0))/1e9);
  BatchBuf bufs[2];
  for(int b=0;b<2;b++){
    bufs[b].gaps=[dev newBufferWithLength:totGaps*2 options:MTLResourceStorageModeShared];
    bufs[b].groups=[dev newBufferWithLength:totGrp*sizeof(Group) options:MTLResourceStorageModeShared];
    bufs[b].sums=[dev newBufferWithLength:totGrp*64 options:MTLResourceStorageModeShared];
    bufs[b].pre=[dev newBufferWithLength:totGrp*64 options:MTLResourceStorageModeShared];
    bufs[b].ends=[dev newBufferWithLength:totGrp*64 options:MTLResourceStorageModeShared];
    if(!bufs[b].gaps||!bufs[b].groups||!bufs[b].sums||!bufs[b].pre||!bufs[b].ends){ fprintf(stderr,"buffer alloc failed\n"); return 1; }
    bufs[b].subcount.assign(o.K,0);
  }
  id<MTLBuffer> hitsBuf=[dev newBufferWithLength:1024*16 options:MTLResourceStorageModeShared];
  id<MTLBuffer> nhitsBuf=[dev newBufferWithLength:16 options:MTLResourceStorageModeShared];

  // ---- sieve a batch into buffer b ----
  std::atomic<bool> sieve_error{false};
  auto sieve_batch=[&](BatchBuf& B, u64 base, u64 len){
    B.base=base; B.len=len; B.nsub=(int)((len + o.L - 1)/o.L); if(B.nsub>o.K){ fprintf(stderr,"nsub>K\n"); exit(3);}
    u16* gaps=(u16*)[B.gaps contents]; Group* grp=(Group*)[B.groups contents];
    std::atomic<int> next{0};
    auto work=[&](){
      for(;;){
        int s=next++; if(s>=B.nsub) return;
        u64 a=base+(u64)s*o.L, b=std::min(base+len, a+o.L);
        u16* gp=gaps+(u64)s*gapcap; Group* gr=grp+(u64)s*grpcap;
        u32 goff=(u32)((u64)s*gapcap);
        primesieve::iterator it(a, b);
        u64 prev=a, c=0; u32 ng=0; u64 ganchor=a; u32 gcount=0; u64 gstart=0; bool done=false;
        for(;;){
          it.generate_next_primes();
          const u64* P=it.primes_; size_t n=it.size_;
          for(size_t i=0;i<n;i++){
            u64 p=P[i]; if(p>=b){ done=true; break; }
            u64 d=p-prev; if(d>65535 || c>=gapcap){ sieve_error=true; return; }
            gp[c++]=(u16)d; prev=p;
            if(++gcount==o.G){ gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount}; ganchor=p; gstart=c; gcount=0; }
          }
          if(done) break;
        }
        if(gcount) gr[ng++]=Group{ganchor,0,(u32)(goff+gstart),gcount};
        if(ng>grpcap){ sieve_error=true; return; }
        for(u64 k=ng;k<grpcap;k++) gr[k]=Group{0,0,goff,0};
        B.subcount[s]=c;
      }
    };
    std::vector<std::thread> th; for(int t=0;t<o.threads;t++) th.emplace_back(work); for(auto& t:th) t.join();
    // fill prime indices
    u64 pidx=0;
    for(int s=0;s<o.K;s++){
      Group* gr=grp+(u64)s*grpcap;
      if(s>=B.nsub){ for(u64 k=0;k<grpcap;k++) gr[k]=Group{0,0,(u32)((u64)s*gapcap),0}; B.subcount[s]=0; continue; }
      for(u64 k=0;k<grpcap;k++){ gr[k].pidx=pidx; pidx+=gr[k].count; }
    }
    B.total=pidx;
  };

  auto t_start=std::chrono::steady_clock::now();
  std::mt19937_64 rng(12345);
  u64 x=o.x, m=o.m; Big S=o.S;
  u64 batches=0; double sum_gpu=0, sum_wait=0;
  u64 x0=x;

  // first batch
  int cur=0;
  auto next_len=[&](u64 from)->u64{ u64 want=(u64)o.K*o.L; return std::min(want, o.endx - from); };
  u64 len0=next_len(x);
  sieve_batch(bufs[cur], x+1, len0);
  while(true){
    BatchBuf& B=bufs[cur];
    if(sieve_error){ logmsg("ERROR: sieve buffer overflow / gap too large"); return 4; }
    u64 bend = B.base + B.len - 1;  // last number covered by this batch
    // launch sieve of the next batch in background
    std::thread bg; bool havenext=false; u64 nbase=bend+1;
    if(bend < o.endx && !(o.maxbatches && (int)batches+1>=o.maxbatches)){
      u64 nl=next_len(bend);
      if(nl>0){ havenext=true; bg=std::thread([&,nbase,nl](){ sieve_batch(bufs[cur^1], nbase, nl); }); }
    }
    auto g0=std::chrono::steady_clock::now();
    u32 ngroups=(u32)totGrp;
    // kernel 1: group sums
    {
      id<MTLCommandBuffer> cb=[q commandBuffer]; id<MTLComputeCommandEncoder> enc=[cb computeCommandEncoder];
      [enc setComputePipelineState:psSum];
      [enc setBuffer:B.gaps offset:0 atIndex:0]; [enc setBuffer:B.groups offset:0 atIndex:1]; [enc setBuffer:B.sums offset:0 atIndex:2];
      [enc setBytes:&ngroups length:4 atIndex:3];
      NSUInteger tg=std::min<NSUInteger>(256, psSum.maxTotalThreadsPerThreadgroup);
      [enc dispatchThreads:MTLSizeMake(ngroups,1,1) threadsPerThreadgroup:MTLSizeMake(tg,1,1)];
      [enc endEncoding]; [cb commit]; [cb waitUntilCompleted];
      if(cb.status!=MTLCommandBufferStatusCompleted){ logmsg("ERROR GPU kernel1 status %ld",(long)cb.status); return 5; }
    }
    // CPU prefix
    const u64* sums=(const u64*)[B.sums contents]; u64* pre=(u64*)[B.pre contents];
    Big run=S;
    for(u32 g=0; g<ngroups; g++){ memcpy(pre+8*(u64)g, run.w, 64); big_add(run, sums+8*(u64)g); }
    // kernel 2: tests
    *(u32*)[nhitsBuf contents]=0;
    {
      u64 mb=m;
      id<MTLCommandBuffer> cb=[q commandBuffer]; id<MTLComputeCommandEncoder> enc=[cb computeCommandEncoder];
      [enc setComputePipelineState:psTest];
      [enc setBuffer:B.gaps offset:0 atIndex:0]; [enc setBuffer:B.groups offset:0 atIndex:1]; [enc setBuffer:B.pre offset:0 atIndex:2];
      [enc setBuffer:B.ends offset:0 atIndex:3]; [enc setBuffer:nhitsBuf offset:0 atIndex:4]; [enc setBuffer:hitsBuf offset:0 atIndex:5];
      [enc setBytes:&ngroups length:4 atIndex:6]; [enc setBytes:&mb length:8 atIndex:7];
      NSUInteger tg=std::min<NSUInteger>(256, psTest.maxTotalThreadsPerThreadgroup);
      [enc dispatchThreads:MTLSizeMake(ngroups,1,1) threadsPerThreadgroup:MTLSizeMake(tg,1,1)];
      [enc endEncoding]; [cb commit]; [cb waitUntilCompleted];
      if(cb.status!=MTLCommandBufferStatusCompleted){ logmsg("ERROR GPU kernel2 status %ld",(long)cb.status); return 5; }
    }
    auto g1=std::chrono::steady_clock::now();
    sum_gpu+=std::chrono::duration<double>(g1-g0).count();
    // consistency: ends[g] == pre[g+1], and final == run
    const u64* ends=(const u64*)[B.ends contents];
    for(u32 g=0; g+1<ngroups; g++){ if(memcmp(ends+8*(u64)g, pre+8*(u64)(g+1), 64)!=0){ logmsg("ERROR: kernel mismatch at group %u",g); return 6; } }
    if(memcmp(ends+8*(u64)(ngroups-1), run.w, 64)!=0){ logmsg("ERROR: final S mismatch"); return 6; }
    // CPU spot checks of random non-empty groups
    const Group* grp=(const Group*)[B.groups contents]; const u16* gaps=(const u16*)[B.gaps contents];
    for(int t=0;t<o.spot;t++){
      u32 g=(u32)(rng()%ngroups); if(grp[g].count==0) continue;
      Big acc{}; u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gaps[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(acc,r); }
      if(memcmp(acc.w, sums+8*(u64)g, 64)!=0){ logmsg("ERROR: GPU/CPU group sum mismatch at group %u",g); return 7; }
    }
    // full CPU verification (testing only)
    if(o.verify){
      Big s2=S; u64 mm=m; u64 nh=0;
      for(u32 g=0; g<ngroups; g++){ u64 p=grp[g].anchor; for(u32 k=0;k<grp[g].count;k++){ p+=gaps[grp[g].gstart+k]; u64 r[8]={0}; pow7_cpu(p,r); big_add(s2,r); mm++; if((mm&1) && divides_cpu(s2.w,mm)){ nh++; logmsg("  cpu-verify hit m=%llu p=%llu",(unsigned long long)mm,(unsigned long long)p);} } }
      if(memcmp(s2.w,run.w,64)!=0 || mm!=m+B.total){ logmsg("ERROR: CPU verify mismatch"); return 8; }
      logmsg("  cpu-verify ok (%llu hits)",(unsigned long long)nh);
    }
    // hits
    u32 nh=*(u32*)[nhitsBuf contents]; const u64* hv=(const u64*)[hitsBuf contents];
    for(u32 h=0; h<nh && h<1024; h++){
      logmsg("HIT m=%llu p=%llu",(unsigned long long)hv[2*h],(unsigned long long)hv[2*h+1]);
      if(!o.hitsfile.empty()){ FILE* f=fopen(o.hitsfile.c_str(),"a"); if(f){ fprintf(f,"%llu %llu\n",(unsigned long long)hv[2*h],(unsigned long long)hv[2*h+1]); fclose(f);} }
    }
    // advance state
    S=run; m+=B.total; x=bend; batches++;
    if(!o.state.empty()) save_state(o.state,x,m,S);
    double el=std::chrono::duration<double>(std::chrono::steady_clock::now()-t_start).count();
    auto w0=std::chrono::steady_clock::now();
    if(havenext) bg.join();
    sum_wait+=std::chrono::duration<double>(std::chrono::steady_clock::now()-w0).count();
    logmsg("batch %llu: x=%llu m=%llu primes=%llu hits=%u | %.3e num/s overall, gpu %.2fs/batch, sieve-wait %.2fs/batch",
         (unsigned long long)batches,(unsigned long long)x,(unsigned long long)m,(unsigned long long)B.total,nh,
         (double)(x-x0)/el, sum_gpu/batches, sum_wait/batches);
    if(!havenext) break;
    cur^=1;
  }
  logmsg("DONE x=%llu m=%llu S=%s",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  printf("FINAL x %llu m %llu S %s\n",(unsigned long long)x,(unsigned long long)m,big_hex(S).c_str());
  }
  return 0;
}
