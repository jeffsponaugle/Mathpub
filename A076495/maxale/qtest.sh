#!/bin/bash
# Check the shared-queue job set (genq.py) and workers (qworker.sh) against the unsplit tool:
# sigma(x) = k*x + c, k = 1..16, x <= 10^12, splitting k = KS.   Log ~/maxale/qtest.log.
export PATH=$HOME/miniforge3/envs/sage/bin:$PATH
PY=$HOME/miniforge3/envs/sage/bin/python
M=~/maxale
for spec in 2:90 2:150 2:462 2:1170 3:24 3:2518; do
  ks=${spec%:*}; c=${spec#*:}; Q=t12_k${ks}_c$c
  rm -rf $M/q/$Q $M/qrun/$Q
  python3 $M/genq.py $c 12 $M/q/$Q $ks > /dev/null
  for i in $(seq 18); do $M/qworker.sh $Q w$i 1 & done; wait
  cat $M/q/$Q/done/*.out | awk '/^SOL/ {print $2, $3}' | sort -u > $M/q/$Q/split.sols
  (cd $M/fixed && exec $PY -c 'import os, sys; os.setsid(); os.execvp(sys.argv[1], sys.argv[1:])' \
     sage ../bench.sage 18 $c 10^12 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16) > $M/q/$Q/bench.txt 2>&1 &
  pid=$!; wait $pid; kill -9 -- -$pid 2> /dev/null
  python3 -c "
import re, sys
for l in open(sys.argv[1]):
    m = re.match(r'BENCH c=\d+ k=(\d+) .*: \[(.*)\] \(', l)
    if m:
        for x in m.group(2).split(','):
            if x.strip(): print(m.group(1), x.strip())
" $M/q/$Q/bench.txt | sort -u > $M/q/$Q/bench.sols
  nj=$(cat $M/q/$Q/done/*.out | grep -c '^JOB'); ns=$(cat $M/q/$Q/jobs/*.job | grep -c .)
  if cmp -s $M/q/$Q/split.sols $M/q/$Q/bench.sols && [ $nj = $ns ]; then r=same; else r=DIFFERENT; fi
  echo "$(date '+%F %T') $Q: $nj/$ns slices, split $(wc -l < $M/q/$Q/split.sols) solutions, unsplit $(wc -l < $M/q/$Q/bench.sols): $r;" \
       "odd k=$ks: $(awk -v k=$ks '$1==k && $2%2 {n++} END {print n+0}' $M/q/$Q/split.sols); failed $(cat $M/q/$Q/failed 2> /dev/null | wc -l)" >> $M/qtest.log
done
echo "$(date '+%F %T') qtest finished" >> $M/qtest.log
