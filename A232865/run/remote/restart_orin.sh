#!/bin/bash
# restart_orin.sh (runs ON the Orin, ~/A232865) -- (re)start the Orin search from run/orin/state.txt.
# Range end defaults to 99999999999999999 (override with END=...), CPU threads 6 and GPU sieve producers
# 2 (THREADS=, GPU=). The process is detached with setsid + nohup, so it survives ssh logout, and runs at
# nice 10. Kills a running instance first; the run resumes exactly from its state file.
cd ~/A232865
pkill -f "bin/a232865_cuda --state run/orin" && sleep 3
nohup setsid nice -n 10 ./bin/a232865_cuda --state run/orin/state.txt --end ${END:-99999999999999999} --threads ${THREADS:-6} --gpu ${GPU:-2} \
  --log run/orin/log.txt --hits run/orin/hits.txt --checkpoints run/orin/checkpoints.txt --logevery 600 > run/orin/stdout.txt 2>&1 < /dev/null &
sleep 3; tail -2 run/orin/log.txt
