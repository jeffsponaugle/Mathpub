# Residue dynamics of f(n)=n+s(n), s = second-smallest non-divisor, modulo M=lcm(1..K)
import sys, math
from functools import reduce
K=int(sys.argv[1]) if len(sys.argv)>1 else 8
M=reduce(lambda a,b:a*b//math.gcd(a,b), range(1,K+1))
def s_mod(r):
    c=0
    for k in range(2,K+1):
        if r%k:
            c+=1
            if c==2: return k
    return None  # special: second non-divisor > K, not determined mod M
succ=[None]*M
special=[]
for r in range(M):
    sv=s_mod(r)
    if sv is None: special.append(r)
    else: succ[r]=(r+sv)%M
print("K=%d M=%d special residues: %d"%(K,M,len(special)))
# find cycles in the deterministic part
color=[0]*M  # 0 unvisited, 1 in progress, 2 done
cycles=[]
for r0 in range(M):
    if color[r0]: continue
    path=[];r=r0
    while r is not None and color[r]==0:
        color[r]=1; path.append(r); r=succ[r]
    if r is not None and color[r]==1:
        i=path.index(r); cyc=path[i:]; cycles.append(cyc)
    for x in path: color[x]=2
print("number of cycles:",len(cycles))
for c in cycles:
    tot=sum((succ[x]-x)%M for x in c)
    print(" cycle length",len(c),"total advance",tot,"min residue",min(c), "advance/len=%.4f"%(tot/len(c)))
