# usage: mkq_chk2.py N REFN chkstats-file gmem gcost prefix    (tiers by estimated memory; see mkq_chk.py)
import sys
n=int(sys.argv[1]); ref=int(sys.argv[2]); gm=float(sys.argv[4])**(n-ref); gc=float(sys.argv[5])**(n-ref); prefix=sys.argv[6]
mem={}; tr={}
for l in open(sys.argv[3]):
    f=l.split(); w,h=map(int,f[0].split('x')); mem[(w,h)]=int(f[3])/1024.0; tr[(w,h)]=int(f[2])
def est(w,h):
    hh=min(h,ref); lo=max(hh,min(ref,round(w*ref/n))); hi=max(lo,min(ref,w))
    ks=[(x,hh) for x in range(lo,hi+1)]
    return max(mem[k] for k in ks)*gm, max(tr[k] for k in ks)*gc
cl=[]
for w in range(1,n+1):
    for h in range(1,w+1):
        m,c=est(w,h); cl.append((m,c,w,h))
names=['M3','A1','A2','B','C']; lim=[40,12,5.5,1.3]
tiers={k:[] for k in names}
for m,c,w,h in cl:
    t=names[4]
    for i,L in enumerate(lim):
        if m>=L: t=names[i]; break
    tiers[t].append((c,m,w,h))
tot=sum(c for m,c,w,h in cl)
for t in names:
    tiers[t].sort(reverse=True)
    open(prefix+t,'w').write(''.join('%dx%d\n'%(w,h) for c,m,w,h in tiers[t]))
    print('%-2s: %3d classes, %4.1f%% of est. transitions (%.3g), mem est. %.1f..%.1f GB: %s'%(t,len(tiers[t]),100*sum(x[0] for x in tiers[t])/tot,sum(x[0] for x in tiers[t]),min([x[1] for x in tiers[t]] or [0]),max([x[1] for x in tiers[t]] or [0]),' '.join('%dx%d(%.0f)'%(w,h,m) for c,m,w,h in tiers[t][:34])))
print('total est. transitions %.3g'%tot)
