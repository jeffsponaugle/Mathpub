#!/bin/bash
# Collect everything and rebuild both b-files: b220614.txt (antidiagonals 1..D) and b086832.txt
cd "$(dirname "$0")"
D=${1:-72}
./collect_table.sh "$D" | tail -2
scp -q jeffsponauglejbs@10.1.10.6:a086832/residues.txt remote/studio.txt
for m in math1:jbs@10.1.30.2 math2:jbs@math2.local math3:jbs@math3.local; do scp -q "${m#*:}:a086832/residues.txt" "remote/${m%%:*}.txt"; done
python3 - <<'PY'
import glob
with open('remote/diag_from_table.txt', 'w') as f:
    for fn in ['table_residues.txt'] + glob.glob('remote/tab_*.txt'):
        for line in open(fn):
            x = line.split()
            if len(x) >= 4 and x[0] == x[1]:
                f.write(f'{x[0]} 0 {x[2]} {x[3]}\n')
PY
python3 make_bfile.py residues.txt remote/studio.txt remote/math1.txt remote/math2.txt remote/math3.txt remote/diag_from_table.txt | tail -2
