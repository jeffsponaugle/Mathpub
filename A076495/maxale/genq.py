# Job set for sigma(x) = k*x + c, k = 1..16, x <= 10^E, for the shared queue (qpop.sh / qworker.sh).
#   python3 genq.py c E QDIR [KS]  writes QDIR/jobs/NAME.job (lines "k c U Q S"), QDIR/queue (heaviest first)
# k = KS (default 3) is split into slices x = Q*y with gcd(y, S) = 1 (see slice.sage):
#   odd x, v3(x) = b <= 30:  Q = 3^b 5^e, S = 30   (one job per (b, e) for e <= 8; e >= 9 in one job per b)
#   odd x, v3(x) = b > 30:   Q = 3^b, S = 6        (b <= 45 one job each; b > 45 in one job)
#   even x, v2(x) = m >= 1:  Q = 2^m, S = 2        (4 jobs, m interleaved)
# These cover every x <= U exactly once.  The other k run unsplit (Q = 1, S = 1).
import os, sys
c, E, qdir = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
ks = int(sys.argv[4]) if len(sys.argv) > 4 else 3
kb = 2 if ks == 3 else 3      # the other heavy k, unsplit in one job
U = 10**E
L = lambda k, Q, S: f"{k} {c} {U} {Q} {S}"
# rough order of the heavy powers of 3 (c = 5 profile at 10^32 and 10^34); others follow by b
heavy = [6, 3, 10, 13, 12, 4, 16, 7, 8, 9, 18, 21, 22, 25]
rank = lambda b: heavy.index(b) if b in heavy else len(heavy) + b
jobs = [((-1, 0), f"k{kb}_all", [L(kb, 1, 1)])]
b = 0
tail = []
while 3**b <= U:
    if b <= 30:
        e, rest = 0, []
        while 3**b * 5**e <= U:
            Q = 3**b * 5**e
            if e <= 8:
                jobs.append(((rank(b), e), f"k{ks}_b{b}_e{e}", [L(ks, Q, 30)]))
            else:
                rest.append(L(ks, Q, 30))
            e += 1
        if rest:
            jobs.append(((rank(b), 9), f"k{ks}_b{b}_e9up", rest))
    elif b <= 45:
        jobs.append(((rank(b), 0), f"k{ks}_b{b}", [L(ks, 3**b, 6)]))
    else:
        tail.append(L(ks, 3**b, 6))
    b += 1
if tail:
    jobs.append(((1000, 0), f"k{ks}_b46up", tail))
ms = [m for m in range(1, 400) if 2**m <= U]
for i in range(4):
    jobs.append(((len(heavy) + 5, i), f"k{ks}_even{i}", [L(ks, 2**m, 2) for m in ms[i::4]]))
jobs.append(((len(heavy) + 6, 0), "k_other", [L(k, 1, 1) for k in range(1, 17) if k not in (2, 3)]))
os.makedirs(f"{qdir}/jobs", exist_ok=True)
os.makedirs(f"{qdir}/done", exist_ok=True)
jobs.sort()
with open(f"{qdir}/queue", "w") as q:
    for _, name, lines in jobs:
        with open(f"{qdir}/jobs/{name}.job", "w") as f:
            f.write("\n".join(lines) + "\n")
        q.write(name + "\n")
open(f"{qdir}/claimed", "a").close()
print(f"{len(jobs)} jobs, {sum(len(l) for _, _, l in jobs)} slices, U = 10^{E}, c = {c}")
