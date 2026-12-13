#!/bin/bash
# Grab math2/math3 residue files whenever they are reachable; when math1's a(38) run is done
# and both files are in hand, rebuild b086832.txt.
cd "$(dirname "$0")"
got2=0; got3=0
while :; do
    [ $got2 = 0 ] && scp -o ConnectTimeout=10 -o BatchMode=yes -q jbs@math2.local:a086832/residues.txt remote/math2.new && mv remote/math2.new remote/math2.txt && got2=1 && echo "$(date -u +%H:%M) got math2"
    [ $got3 = 0 ] && scp -o ConnectTimeout=10 -o BatchMode=yes -q jbs@math3.local:a086832/residues.txt remote/math3.new && mv remote/math3.new remote/math3.txt && got3=1 && echo "$(date -u +%H:%M) got math3"
    ssh -n -o ConnectTimeout=20 -o BatchMode=yes jbs@10.1.30.2 "grep -q -E 'residues done|FAIL|missing' ~/a086832/log38.txt" && done1=1 || done1=0
    [ $got2 = 1 ] && [ $got3 = 1 ] && [ $done1 = 1 ] && break
    sleep 300
done
scp -o BatchMode=yes -q jbs@10.1.30.2:a086832/residues.txt remote/math1.txt
python3 make_bfile.py residues.txt remote/studio.txt remote/math1.txt remote/math2.txt remote/math3.txt remote/diag_from_table.txt | tail -3
