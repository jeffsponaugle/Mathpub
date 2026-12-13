#!/bin/bash
# Per-slice cost of sigma(x) = k*x + 5, x <= 10^E: x = Q*y with Q S-smooth and gcd(y, S) = 1,
# one core per slice (runjob.sh), heaviest (smallest Q) first.
#   usage: c5prof.sh NAME E S K1,K2,...     (NP=... parallel jobs, default nproc)
# Jobs in ~/maxale/out/NAME/; summary line in ~/maxale/c5prof.log.
set -u
M=~/maxale
NAME=$1; E=$2; S=$3; KS=$4
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
D=$M/out/$NAME
mkdir -p $D
python3 - $E $S $KS > $D/jobs.txt << 'PY'
import sys
E, S, ks = int(sys.argv[1]), int(sys.argv[2]), [int(k) for k in sys.argv[3].split(',')]
U = 10**E
ps = [p for p in (2, 3, 5, 7, 11, 13) if S % p == 0]
Qs = [1]
for p in ps:
    Qs = [q * p**e for q in Qs for e in range(200) if q * p**e <= U]
for Q in sorted(Qs):
    for k in ks:
        print(f"k{k}_q{Q} {k} 5 {U} {Q} {S}")
PY
NP=${NP:-$(nproc)}
rm -f $D/FAILED
t0=$(date +%s)
echo "$(date '+%F %T') start $NAME: 10^$E S=$S k=$KS, $(wc -l < $D/jobs.txt) jobs on $NP cores" >> $M/c5prof.log
xargs -P $NP -L 1 $M/runjob.sh $D < $D/jobs.txt
cat $D/*.out > $M/out/$NAME.txt
echo "$(date '+%F %T') end   $NAME: $(grep -c '^JOB' $M/out/$NAME.txt) JOB lines, $(grep -c '^SOL' $M/out/$NAME.txt) SOL," \
     "$(cat $D/FAILED 2> /dev/null | wc -l) failed, wall $(( $(date +%s) - t0 )) s" >> $M/c5prof.log
