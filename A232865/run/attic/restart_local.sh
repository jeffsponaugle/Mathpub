#!/bin/zsh
# (Re)start the local search; resumes from run/m4/state.txt.
cd "${0:A:h}/.."
pkill -f "bin/a232865 --state run/m4" && sleep 3
nohup caffeinate -is nice -n 10 ./bin/a232865 --state run/m4/state.txt --end ${END:-64999999999999999} --gpu ${GPU:-6} --threads ${THREADS:-12} \
  --log run/m4/log.txt --hits run/m4/hits.txt --checkpoints run/m4/checkpoints.txt --logevery 600 > run/m4/stdout.txt 2>&1 &
sleep 2; tail -2 run/m4/log.txt
