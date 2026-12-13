#!/bin/bash
# Spark queue for Max Alekseyev's tool (the copy with Sean Sullivan's fix, ~/maxale/fixed).
# Waits for this host's a(5) 10^32 parts, checks the slicing once (splitcheck.sage), then times the
# a(2518) search, all k = 1..7, sliced by the power of 2 (x = 2^m * odd, one job per k and m,
# one core per job, heaviest first), for each bound U in turn.
#   usage: setsid nohup ~/maxale/sparkq.sh TAG U1 [U2 ...] > /dev/null 2>&1 &   (TAG atom1|atom2, U like 1e18)
# Log ~/maxale/sparkq.log; jobs in ~/maxale/out/ladder_U/; merged output ~/maxale/out/ladder_U.txt.
set -u
M=~/maxale
O=$M/out
mkdir -p $O
log() { echo "$(date '+%F %T') $*" >> $M/sparkq.log; }
TAG=$1; shift
log "queue start ($*), waiting for the 10^32 parts (work.${TAG}_32.log)"
while ! grep -q "worker finished" ~/A076495/runs/k3/work.${TAG}_32.log 2> /dev/null; do sleep 60; done
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
cd $M/fixed
NP=$(nproc)

if ! grep -q "CHECK finished: 0 mismatches" $O/splitcheck.txt 2> /dev/null; then
  log "start splitcheck"
  setsid sage ../splitcheck.sage > $O/splitcheck.txt 2>&1 &
  pid=$!
  wait $pid
  kill -9 -- -$pid 2> /dev/null
  log "end   splitcheck: $(tail -1 $O/splitcheck.txt)"
  grep -q "CHECK finished: 0 mismatches" $O/splitcheck.txt || { log "splitcheck failed, stopping"; exit 1; }
fi

for UE in "$@"; do
  U=$(python3 -c "import sys; m, e = sys.argv[1].split('e'); print(int(m) * 10**int(e))" $UE)
  D=$O/ladder_$UE
  mkdir -p $D
  python3 - $U > $D/jobs.txt << 'EOF'
import sys
U = int(sys.argv[1])
for k in (2, 3, 4, 1, 5, 6, 7):          # heaviest first
    m = 0
    while 2**m <= U:
        print(f"k{k}_m{m} {k} 2518 {U} {2**m} 2")
        m += 1
EOF
  n=$(wc -l < $D/jobs.txt)
  log "start ladder U=$UE: $n jobs on $NP cores"
  t0=$(date +%s)
  xargs -P $NP -L 1 $M/runjob.sh $D < $D/jobs.txt
  cat $D/*.out > $O/ladder_$UE.txt
  log "end   ladder U=$UE: $(grep -c '^JOB' $O/ladder_$UE.txt)/$n jobs, $(grep -c '^SOL' $O/ladder_$UE.txt) solutions," \
      "$(cat $D/FAILED 2> /dev/null | wc -l) failed, $(grep -l WARNING $D/*.out 2> /dev/null | wc -l) warnings, wall $(( $(date +%s) - t0 )) s"
done
log "queue finished"
