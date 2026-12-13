# For M=840: which residues' deterministic path hits a special residue before the trunk cycle?
import math
M=840
def s_mod(r):
    c=0
    for k in range(2,9):
        if r%k:
            c+=1
            if c==2: return k
    return None
succ=[None]*M; special=[]
for r in range(M):
    v=s_mod(r)
    if v is None: special.append(r)
    else: succ[r]=(r+v)%M
# cycle
r=1
seen=set()
for _ in range(5000): r=succ[r]
cyc=set(); x=r
while True:
    cyc.add(x); x=succ[x]
    if x==r: break
print("special:",special)
print("cycle size",len(cyc), "special on cycle:",[x for x in special if x in cyc])
# for each residue, deterministic path -> 'C' (cycle) or special residue hit
res={}
for r0 in range(M):
    x=r0; steps=0
    while True:
        if x in cyc: res[r0]=('C',steps); break
        if succ[x] is None: res[r0]=('S',x,steps); break
        x=succ[x]; steps+=1
bad=[r for r in range(M) if res[r][0]=='S' and r not in special]
print("non-special residues leading to a special residue before cycle:",len(bad))
from collections import Counter
print(Counter(res[r][1] for r in bad))
# possible jumps
possible={}
for r in special:
    if r%168==0 and r%5: possible[r]=[9,10]
    elif r%120==0 and r%7: possible[r]=[9,11,13,14]
    elif r==420: possible[r]=[9,11,13,16]
for r,ss in possible.items():
    print(r, [(sv, res[(r+sv)%M]) for sv in ss])
# r=0: jumps s are prime powers >=9 or 2*odd prime power; residues
def is_pp(n):
    for p in range(2,int(n**0.5)+1):
        if n%p==0:
            while n%p==0: n//=p
            return n==1
    return n>1
targets=Counter()
for sv in range(9,200000):
    if is_pp(sv) or (sv%2==0 and sv//2%2==1 and is_pp(sv//2)):
        targets[sv%M]+=1
badt=[t for t in targets if res[t][0]=='S']
print("r=0: distinct jump residues",len(targets),"of which lead to special:",sorted(badt)[:50], len(badt))
for t in sorted(badt)[:20]: print(t,res[t])
