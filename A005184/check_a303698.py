# A303698 = all k (any parity) whose 3x+1 trajectory contains another multiple of k.
# For k = 2^e*k' (k' odd) the trajectory is k, k/2, ..., k', traj(k'), so k qualifies iff some z in traj(k')
# with z > k is divisible by 2^e*k'.  Enumerate from the 7 odd terms of A005184 and all multiples in their
# full trajectories; also brute-force A303698 directly below 2^22 as a cross-check.
known=[31,83,293,347,671,19151,2025797]
def traj(n):
    t=[n]
    while n!=1:
        n = n//2 if n%2==0 else 3*n+1
        t.append(n)
    return t
terms=set()
for k in known:
    t=traj(k)
    mult=[(z, z//k) for z in t[1:] if z%k==0]
    print(k, "multiples (z/k):", [r for _,r in mult], " first ratio even:", mult[0][1]%2==0)
    e=0
    while True:
        K=k<<e
        if any(z%K==0 and z>K for z,_ in mult): terms.add(K); e+=1
        else: break
print(sorted(terms))
oeis=[31,62,83,166,293,347,586,671,694,1342,2684,19151,38302,2025797,4051594]
print("matches A303698 data:", sorted(terms)==oeis)
# brute force check below 2^22
bf=[]
for k in range(2,1<<22):
    n=k
    while n!=1:
        n = n//2 if n%2==0 else 3*n+1
        if n%k==0 and n!=k: bf.append(k); break
print("brute force <2^22:", bf, bf==[t for t in oeis if t< (1<<22)])
