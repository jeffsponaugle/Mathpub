#!/bin/bash
# Both row steps on the boards whose layers had not been compared by checksum yet (math3,
# 2026-11-14): 11 x 11 and 12 x 12 paths, 11 x 11 to 13 x 13 closed tours.  Each board is
# computed from nothing twice, with the split row step (the default) and with the older one
# (-nosplit), keeping the layers (-cache), and the two sets of layer files are compared by count
# and checksum (cmpcache.py).  Every -T question must be answered no.  The layers go to
# ~/a003192_twostep (about 80 GB; /big is not mounted).
#   bash run_twostep_m3.sh
cd ~/src/math/A003192
S=~/a003192_twostep
one() {   # cols rows kind target
  local name=${1}x${2}_${3}_T${4}
  for step in split plain; do
    local opt=""
    [ $step = plain ] && opt=-nosplit
    mkdir -p $S/${name}_$step
    echo "$(date -u)  $name, $step step"
    numactl --interleave=all ./uk $1 $2 $3 $opt -T $4 -cache $S/${name}_$step > results/${name}_twostep_$step.txt 2> logs/${name}_twostep_$step.log
    echo "  exit code $?: $(cat results/${name}_twostep_$step.txt)"
  done
  python3 cmpcache.py $S/${name}_split $S/${name}_plain > logs/cmpcache_${name}_twostep.log 2>&1
  echo "  comparison exit code $? ($(grep -c identical logs/cmpcache_${name}_twostep.log) files identical, $(grep -c -v identical logs/cmpcache_${name}_twostep.log) not)"
  python3 layerhdr.py $S/${name}_split $S/${name}_plain > logs/layerhdr_${name}_twostep.txt
}
echo "start $(date -u)"
one 11 11 open 77
one 12 12 open 95
one 11 11 closed 71
one 12 12 closed 87
one 13 13 closed 107
du -sh $S
echo "end $(date -u)"
