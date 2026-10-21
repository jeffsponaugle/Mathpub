#!/bin/zsh
# studio_chain.sh (runs ON the studio, ~/A232865) -- does the studio's assigned ranges one after another:
#   stage A: run/A       (47679208766178859, 64999999999999999]  [former laptop range]  check data/state_X1.txt
#   stage B: run/studio  (current x,        97999999999999999]                          check data/state_97999999999999999.txt
# stage(): skip if the state already reaches the end. Otherwise start the search in the foreground
# (only one search at a time on this machine) and retry up to 5 times if it exits early (crash, GPU
# error). If it still has not finished, stop the chain (exit 1) instead of moving on. When a stage
# completes, compare its final (x, m, S) with the independent Lucy state at the boundary and log
# "BOUNDARY CHECK OK/FAILED" to the stage's log.txt.
# Re-running the script is safe: it resumes from the state files. Usage (on the studio):
#   nohup ./run/studio_chain.sh >> run/studio_chain.log 2>&1 &      (restart_studio.sh does this)
cd ~/A232865
stage() {   # dir end checkfile
  local dir=$1 end=$2 ck=$3 x attempt
  for attempt in 1 2 3 4 5; do
    x=$(awk "/^x/{print \$2}" $dir/state.txt)
    [[ "$x" == "$end" ]] && break
    pkill -f "bin/a232865 --state" && sleep 5          # only one search at a time on this machine
    echo "$(date) starting $dir at x=$x (attempt $attempt)"
    caffeinate -is nice -n 10 ./bin/a232865 --state $dir/state.txt --end $end --gpu ${GPU:-8} --threads ${THREADS:-20} \
      --log $dir/log.txt --hits $dir/hits.txt --checkpoints $dir/checkpoints.txt --logevery 600 >> $dir/stdout.txt 2>&1
    echo "$(date) $dir search exited with code $?"
    sleep 30
  done
  x=$(awk "/^x/{print \$2}" $dir/state.txt)
  if [[ "$x" != "$end" ]]; then echo "$(date) $dir did not complete (x=$x); stopping chain"; exit 1; fi
  echo "$(date) $dir complete at x=$end"
  while [[ ! -f $ck ]]; do echo "$(date) waiting for $ck"; sleep 600; done
  if diff <(awk "{print \$1, \$2}" $dir/state.txt) <(awk "{print \$1, \$2}" $ck) >/dev/null; then
    echo "$(date) BOUNDARY CHECK OK: $dir final state == $ck" | tee -a $dir/log.txt
  else
    echo "$(date) BOUNDARY CHECK FAILED: $dir final state != $ck" | tee -a $dir/log.txt; diff $dir/state.txt $ck
  fi
}
stage run/A 64999999999999999 data/state_X1.txt
stage run/studio 97999999999999999 data/state_97999999999999999.txt
echo "$(date) studio chain complete"
