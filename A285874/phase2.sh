#!/bin/bash
# On a server in the distributed A285874 a(13) run: after this machine's current part
# finishes, computes its phase-2 tasks, appending to the same checkpoint file.
# Usage: HASH=<MB> setsid nohup ./phase2.sh NAME CKPT > runs/phase2.out 2>&1 < /dev/null &
#
# Inputs:  NAME selects the task list tasks_NAME.txt (e.g. mathd2); CKPT is this machine's
#          checkpoint (e.g. runs/norooks_d13_seed1.ckpt). HASH: table size in MB (default
#          614400, i.e. 600 GB).
# Output:  appends to runs/norooks_d13_seed1.<NAME without a trailing 2>.log and to CKPT.
# Failure modes: it waits for any process matching "perft --variant norooks --depth 13"
#          (perft or perft3), so an unrelated run with those options also delays it.
#          Requires numactl. A wrong task file or checkpoint makes perft exit with an error
#          in the log.
cd ~/src/math/A285874 || exit 1
while pgrep -f "[p]erft3* --variant norooks --depth 13" > /dev/null; do sleep 60; done
numactl --interleave=all nice -n 10 ./perft --variant norooks --depth 13 --split 5 --seed 1 \
  --hash "${HASH:-614400}" --report 300 --tasks "tasks_$1.txt" --ckpt "$2" < /dev/null \
  >> "runs/norooks_d13_seed1.${1%2}.log" 2>&1
