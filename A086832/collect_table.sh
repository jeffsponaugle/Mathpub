#!/bin/bash
# Pull the table residue caches from all machines and assemble b220614.txt (antidiagonals 1..D)
cd "$(dirname "$0")"
D=${1:-72}
mkdir -p remote
scp -q jeffsponauglejbs@10.1.10.6:a086832/table_residues.txt remote/tab_studio.txt
scp -q jbs@10.1.30.2:a086832/table_residues.txt remote/tab_math1.txt
scp -q jbs@math2.local:a086832/table_residues.txt remote/tab_math2.txt
scp -q jbs@math3.local:a086832/table_residues.txt remote/tab_math3.txt
python3 table.py bfile "$D" table_residues.txt remote/tab_*.txt
