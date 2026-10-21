#!/bin/zsh
# A006558(11) search, remote GPU worker (descending).  Runs on the second Mac; see run_a11.sh.
cd "$(dirname "$0")"
LO=2642166652554075
HI=17707503256664347
RANGE=${RANGE:-0:85301}
export A6_EXT_INTERVAL=10
export A6_NB=${A6_NB:-1}               # light: one 2^32 chunk per GPU submission
export A6_GPU_DUTY=${A6_GPU_DUTY:-0.6}  # light: GPU busy ~60% of the time
R=runs/a11
exec caffeinate -i ./gpu/a006558_gpu 8 $LO $HI 36 $R/done_remote_gpu.txt $R/runs_remote_gpu.txt \
     $R/done_local_cpu.txt,$R/done_local_gpu.txt,$R/done_remote_cpu.txt desc $RANGE >> $R/stdout_remote_gpu.txt 2>> $R/progress_remote_gpu.log
