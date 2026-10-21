#!/bin/zsh
# A006558(11) search, remote CPU worker (ascending).  Runs on the second Mac; see run_a11.sh.
cd "$(dirname "$0")"
LO=2642166652554075
HI=17707503256664347
RANGE=${RANGE:-85301:219231}
THREADS=${THREADS:-8}          # light: leaves 10 of 18 cores free
export A6_EXT_INTERVAL=10
R=runs/a11
exec caffeinate -i nice -n 10 ./a006558 8 $LO $HI $THREADS 36 $R/done_remote_cpu.txt $R/runs_remote_cpu.txt \
     $R/done_local_cpu.txt,$R/done_local_gpu.txt,$R/done_remote_gpu.txt $RANGE >> $R/stdout_remote_cpu.txt 2>> $R/progress_remote_cpu.log
