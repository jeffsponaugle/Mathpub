#!/bin/bash
# Final assembly of the up-to-symmetry sequence for n <= 36 (A398777):
# wait for n=33-34 (math3), n=35 (math1), R90+R180 of n=36 (math2) and D(36) (math3), merge, finish here.
cd "$(dirname "$0")"
q() { ssh -n -o BatchMode=yes -o ConnectTimeout=20 "$1" "$2" 2>/dev/null; }
until q jbs@math3.local "grep -q '^34 ' ~/a086832/symmetry_counts.txt" && \
      q jbs@10.1.30.2 "grep -q '^35 ' ~/a086832/symmetry_counts.txt" && \
      q jbs@math2.local "grep -q '^R180 36 ' ~/a086832/sym36_parts.log" && \
      q jbs@math3.local "grep -q '^D 36 ' ~/a086832/sym36_D.log"; do sleep 900; done
mkdir -p remote
scp -o BatchMode=yes -q jbs@math2.local:a086832/sym_residues.txt remote/symres_math2.txt
scp -o BatchMode=yes -q jbs@math3.local:a086832/sym_residues.txt remote/symres_math3.txt
python3 - <<'PY'
seen = {}
for fn in ['sym_residues.txt', 'remote/symres_math2.txt', 'remote/symres_math3.txt']:
    for line in open(fn):
        f = line.split()
        k = (f[0], f[1], f[2])
        if k in seen and seen[k].split()[3] != f[3]:
            raise SystemExit(f'conflicting residues {k}')
        seen.setdefault(k, line.strip())
open('sym_residues.txt', 'w').write('\n'.join(seen.values()) + '\n')
print('merged residues:', len(seen))
PY
python3 symrun.py 36 36
./collect_sym.sh
