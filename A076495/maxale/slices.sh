#!/bin/bash
# Every slice x = 2^m * odd of sigma(x) = k*x + c, k = 1..7 (enough for x < 1.9*10^42), x <= U.
# The odd slice of k = 2, by far the heaviest, runs first on all cores (the tool's own
# map_reduce); the other slices run one core each (runjob.sh), heaviest first.  Slices already
# done by an earlier run (a JOB line in NAME/*.out) are skipped, so a stopped run can be resumed.
#   usage: slices.sh NAME c U        (U an exact integer; NP=... to use fewer cores)
# Jobs in ~/maxale/out/NAME/; merged output ~/maxale/out/NAME.txt; log ~/maxale/slices.log.
set -u
M=~/maxale
O=$M/out
log() { echo "$(date '+%F %T') $*" >> $M/slices.log; }
NAME=$1; C=$2; U=$3
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
D=$O/$NAME
mkdir -p $D
python3 - $C $U > $D/jobs.txt << 'EOF'
import sys
c, U = int(sys.argv[1]), int(sys.argv[2])
for k in (2, 3, 4, 1, 5, 6, 7):          # heaviest first
    m = 0
    while 2**m <= U:
        print(f"k{k}_m{m} {k} {c} {U} {2**m} 2")
        m += 1
EOF
n=$(wc -l < $D/jobs.txt)
NP=${NP:-$(nproc)}       # NP=... to use fewer cores
rm -f $D/FAILED
while read -r name rest; do grep -qs "^JOB" $D/$name.out || echo "$name $rest"; done < $D/jobs.txt > $D/todo.txt
log "start $NAME: c=$C U=$U, $(wc -l < $D/todo.txt) of $n jobs to do, on $NP cores"
t0=$(date +%s)
if [ "$(head -1 $D/todo.txt | cut -d' ' -f1)" = k2_m0 ]; then
  NCPU=$NP $M/runjob.sh $D $(head -1 $D/todo.txt)
  tail -n +2 $D/todo.txt | xargs -P $NP -L 1 $M/runjob.sh $D
else
  xargs -P $NP -L 1 $M/runjob.sh $D < $D/todo.txt
fi
cat $D/*.out > $O/$NAME.txt
least=$(python3 -c "import sys; v = [int(l.split()[2]) for l in open(sys.argv[1]) if l.startswith('SOL')]; print(min(v) if v else 'none')" $O/$NAME.txt)
log "end   $NAME: $(grep -c '^JOB' $O/$NAME.txt)/$n jobs, $(grep -c '^SOL' $O/$NAME.txt) solutions, least $least," \
    "$(cat $D/FAILED 2> /dev/null | wc -l) failed, $(grep -l 'is skipped' $D/*.out 2> /dev/null | wc -l) skipped families," \
    "wall $(( $(date +%s) - t0 )) s"
