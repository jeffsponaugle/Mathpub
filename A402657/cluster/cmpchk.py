# usage: cmpchk.py N checker-file[,checker-file...] main-file...   compares the checker's class values with the main program's (w >= h)
# A checker file may also hold a class in parts, as lines "WxH_W2xH2 value ms cores GB time" (from reducedclass N W H W2 H2: the
# second rectangle of the bottom row is W2 x H2).  Such a class counts once all its parts are there, W2 = 1..min(W, N-W) and
# H2 = 1..H, and its value is the sum of the parts.
import sys
n=int(sys.argv[1])
def load(fns):
    d={}; cs=0.0; dup=[]; parts={}
    for fn in fns:
        for l in open(fn):
            f=l.split()
            if len(f)<5 or 'x' not in f[0] or f[0].startswith('POOL'): continue
            cs+=int(f[2])*int(f[3])/1000.0
            if '_' in f[0]:
                c,p=f[0].split('_'); parts.setdefault(tuple(map(int,c.split('x'))),{})[tuple(map(int,p.split('x')))]=f[1]; continue
            w,h=map(int,f[0].split('x'))
            if (w,h) in d and d[(w,h)]!=f[1]: dup.append(f[0])
            d[(w,h)]=f[1]
    done=[]; inc=[]
    for (w,h),p in sorted(parts.items()):
        need=[(a,b) for a in range(1,min(w,n-w)+1) for b in range(1,h+1)]
        if sorted(p)!=need: inc.append('%dx%d (%d of %d parts)'%(w,h,len([k for k in need if k in p]),len(need))); continue
        v='FAILED' if any(not x.isdigit() for x in p.values()) else str(sum(int(x) for x in p.values()))
        if (w,h) in d and d[(w,h)]!=v: dup.append('%dx%d'%(w,h))
        d[(w,h)]=v; done.append('%dx%d (%d parts)'%(w,h,len(need)))
    return d,cs,dup,done,inc
chk,ccs,cd,cdone,cinc=load(sys.argv[2].split(',')); main,mcs,md,mdone,minc=load(sys.argv[3:])
wide=[(w,h) for w in range(1,n+1) for h in range(1,w+1)]
miss=[k for k in wide if k not in chk]; fail=[k for k in wide if chk.get(k)=='FAILED']
bad=[k for k in wide if k in chk and chk[k]!='FAILED' and chk[k]!=main.get(k)]
print('n=%d: checker has %d of %d wide classes; missing %s; FAILED %s; different from the main program: %s; conflicting duplicates: %s %s'%(n,len(wide)-len(miss),len(wide),miss[:12],fail,bad,cd,md))
if cdone or cinc: print('checker classes added up from parts: %s; incomplete, not counted: %s'%(cdone,cinc))
if not miss and not fail:
    a=sum((2 if w>h else 1)*int(chk[(w,h)]) for (w,h) in wide); b=sum((2 if w>h else 1)*int(main[(w,h)]) for (w,h) in wide)
    print('a(%d) from the checker = %d ; from the main program = %d ; %s'%(n,a,b,'EQUAL' if a==b else 'DIFFERENT'))
elif all(main.get(k,'').isdigit() for k in wide):
    wt=lambda k: (2 if k[0]>k[1] else 1)*int(main[k])
    b=sum(wt(k) for k in wide); ok=[k for k in wide if chk.get(k)==main[k]]
    print('the two programs agree on %d classes, which make up %.4f%% of a(%d) = %d'%(len(ok),100.0*sum(wt(k) for k in ok)/b,n,b))
print('checker core-seconds %.0f'%ccs)
