#!/bin/sh
# Pull the current b-file + per-term log from the M5 coordinator and re-run the semiprime analysis.
cd "$(dirname "$0")"
scp -q jbs@10.1.1.212:a398436/m5run.bfile.txt results/b398436.txt
scp -q jbs@10.1.1.212:a398436/m5run.log.tsv results/a398436_log.tsv
ssh jbs@10.1.1.212 'tail -1 ~/a398436/m5run.out'
python3 analyze.py results/b398436.txt results/a398436_log.tsv
