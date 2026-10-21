#!/bin/zsh
# A006558(11) search, local GPU worker (descending).  See run_a11.sh.
cd "$(dirname "$0")"
LO=2642166652554075
HI=17707503256664347
RANGE=${RANGE:-85301:219231}
export A6_EXT_INTERVAL=10
R=runs/a11
exec caffeinate -i ./gpu/a006558_gpu 8 $LO $HI 36 $R/done_gpu.txt $R/runs_gpu.txt \
     $R/done.txt,$R/done_remote_cpu.txt,$R/done_remote_gpu.txt ${DIR:-desc} $RANGE >> $R/stdout_gpu.txt 2>> $R/progress_gpu.log
