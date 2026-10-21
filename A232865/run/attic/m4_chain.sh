#!/bin/zsh
# Chain of ranges for the local machine. Each stage waits for the previous run to finish, checks its final
# state against the independent Lucy state at that boundary (when available), then starts the next range.
#   stage 1: run/m4   (a19, 64999999999999999]                 check data/state_X1.txt
#   stage 2: run/m4b  (91499999999999999, 97999999999999999]   check data/state_97999999999999999.txt
#   stage 3: run/m4c  (99499999999999999, 99999999999999999]   (check later against Lucy at 1e17)
# Usage: nohup run/m4_chain.sh > run/m4_chain.log 2>&1 &
cd "${0:A:h}/.."
wait_done() {   # dir endx
  while true; do
    local x=$(awk '/^x/{print $2}' $1/state.txt 2>/dev/null)
    if [[ "$x" == "$2" ]] && ! pgrep -f "bin/a232865 --state $1/" >/dev/null; then break; fi
    sleep 60
  done
  echo "$(date) $1 finished at x=$2"
}
check() {       # dir lucy_state_file
  if [[ ! -f $2 ]]; then echo "$(date) no Lucy state $2 to check $1 against"; return; fi
  if diff <(awk '{print $1, $2}' $1/state.txt) <(awk '{print $1, $2}' $2) >/dev/null; then
    echo "$(date) BOUNDARY CHECK OK: $1 final state == $2" | tee -a $1/log.txt
  else
    echo "$(date) BOUNDARY CHECK FAILED: $1 final state != $2" | tee -a $1/log.txt
    diff $1/state.txt $2
  fi
}
start() {       # dir start_state endx
  while [[ ! -f $2 ]]; do echo "$(date) waiting for $2"; sleep 600; done
  mkdir -p $1
  [[ -f $1/state.txt ]] || cp $2 $1/state.txt
  nohup caffeinate -is nice -n 10 ./bin/a232865 --state $1/state.txt --end $3 --gpu ${GPU:-6} --threads ${THREADS:-12} \
    --log $1/log.txt --hits $1/hits.txt --checkpoints $1/checkpoints.txt --logevery 600 > $1/stdout.txt 2>&1 &
  sleep 5; tail -2 $1/log.txt
}
wait_done run/m4 64999999999999999;   check run/m4 data/state_X1.txt
start run/m4b data/state_Y2.txt 97999999999999999
wait_done run/m4b 97999999999999999;  check run/m4b data/state_97999999999999999.txt
start run/m4c data/state_Z.txt 99999999999999999
wait_done run/m4c 99999999999999999
echo "$(date) chain complete"
