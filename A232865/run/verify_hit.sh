#!/bin/zsh
# verify_hit.sh -- independent confirmation of a reported hit (m, p), using no sieving code at all.
# Runs lucy7 on the studio at x = p (two rounds of 5 tasks, to bound memory) and at x = p-1 (count
# only), copies the output to data/lucy_<p>.txt, then checks with src/crt.py:
#   pi(p) = m,   pi(p) - pi(p-1) = 1 (p is prime),   S7(p) == 0 (mod m),   CRT consistency checks.
# Prints CONFIRMED or NOT CONFIRMED. Usage: run/verify_hit.sh <m> <p>   (about 1-2 h near 1e17 with the
# studio otherwise idle; much slower if a niced search competes, see README). Needs ssh to the studio.
# Failure modes: ssh/scp errors exit 1; a lucy7 failure leaves an incomplete file and the check fails.
cd "${0:A:h}/.."
m=$1; p=$2
[[ -n "$m" && -n "$p" ]] || { echo "usage: $0 m p"; exit 1; }
S="ssh -o BatchMode=yes jeffsponauglejbs@10.1.10.6"
F=data/lucy_$p.txt
$=S "cd ~/A232865 && ./bin/lucy7 $p 5 c,0,1,2,3 > $F 2>/dev/null && ./bin/lucy7 $p 5 4,5,6,7,w >> $F 2>/dev/null && ./bin/lucy7 $((p-1)) 1 c >> $F 2>/dev/null" || exit 1
scp -q jeffsponauglejbs@10.1.10.6:~/A232865/$F data/ || exit 1
python3 - "$F" "$m" "$p" <<'EOF'
import sys
sys.path.insert(0, 'src')
from crt import combine
F, m, p = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
res = combine(open(F).read().splitlines())
pi, S, okb, okw, n = res[p]
pim1 = res[p-1][0]
print(f"pi({p}) = {pi}  (claimed m = {m})")
print(f"pi({p-1}) = {pim1}  -> p is {'prime' if pi - pim1 == 1 else 'NOT prime'}")
print(f"CRT checks: bound_ok={okb} mod2^64_ok={okw} moduli={n}")
print(f"S7(p) mod m = {S % m}")
ok = (pi == m) and (pi - pim1 == 1) and okb and okw and S % m == 0
print("CONFIRMED" if ok else "NOT CONFIRMED")
EOF
