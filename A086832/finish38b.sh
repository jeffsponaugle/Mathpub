#!/bin/bash
# a(38): once math2/math3 finish the extra 8-bit moduli, assemble from all residues as soon as the
# moduli suffice (make_bfile checks the rigorous bound and the spare moduli), then stop math1's run.
cd "$(dirname "$0")"
fin() { ssh -n -o ConnectTimeout=20 -o BatchMode=yes "$1" "grep -q -E 'residues done|FAIL|missing' ~/a086832/log38_8w.txt"; }
until fin jbs@math2.local && fin jbs@math3.local; do sleep 300; done
echo "$(date -u +%H:%M) 8-bit moduli done"
while :; do
    for m in math1:jbs@10.1.30.2 math2:jbs@math2.local math3:jbs@math3.local; do
        scp -o BatchMode=yes -q "${m#*:}:a086832/residues.txt" "remote/${m%%:*}.txt"
    done
    out=$(python3 make_bfile.py residues.txt remote/studio.txt remote/math1.txt remote/math2.txt remote/math3.txt remote/diag_from_table.txt)
    echo "$out" | grep "n=38"
    if echo "$out" | grep -q "n = 1..38"; then
        ssh -n -o BatchMode=yes jbs@10.1.30.2 'pkill -f "[r]un.py 38"; sleep 1; pkill -f "[a]086832_16t 38"'
        echo "$(date -u +%H:%M) a(38) assembled; math1 run stopped"
        echo "$out" | tail -2
        break
    fi
    sleep 600
done
