#!/bin/bash
# Pull the residue caches from all machines and rebuild b086832.txt from all of them.
cd "$(dirname "$0")"
mkdir -p remote
scp -q jeffsponauglejbs@10.1.10.6:a086832/residues.txt remote/studio.txt
scp -q jbs@math2.local:a086832/residues.txt remote/math2.txt
scp -q jbs@math3.local:a086832/residues.txt remote/math3.txt
scp -q jbs@10.1.30.2:a086832/residues.txt remote/math1.txt
python3 make_bfile.py residues.txt remote/*.txt
