def s(n):
    c=0;k=2
    while True:
        if n%k:
            c+=1
            if c==2: return k
        k+=1
def f(n): return n+s(n)
N=60
trunk=[1]
while trunk[-1]<500: trunk.append(f(trunk[-1]))
print("trunk:",trunk[:30])
img=set(f(n) for n in range(1,N+1))
leaves=[n for n in range(1,N+1) if n not in img]
print("leaves<=%d:"%N,leaves)
# row(n) = min m whose trajectory contains n
row={}
for m in range(1,N+1):
    x=m
    while x<=N+20:
        if x not in row: row[x]=m
        x=f(x)
for l in leaves:
    seg=[x for x in range(1,N+1) if row.get(x)==l]
    nxt=f(seg[-1])
    print(f"row {l}: {seg} -> attaches at {nxt} (row {row.get(nxt)})")
print("check floor(n/4) cols: f(n) always in later bin:", all(f(n)//4>n//4 for n in range(1,100000)))
