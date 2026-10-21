#!/bin/zsh
# A006558(11) PASS 2, local GPU worker, descending.  See run_p2_local_cpu.sh.
cd "$(dirname "$0")"
LO=2642166652554075; HI=17707503256664347
export A6_EXT_INTERVAL=10
R=runs/a11_pass2
exec caffeinate -i ./gpu/a006558_gpu 8 $LO $HI 36 $R/done_local_gpu.txt $R/runs_local_gpu.txt \
     ${EXT:-$R/done_local_cpu.txt,$R/exclude_local.txt} ${DIR:-desc} ${RANGE:--} >> $R/stdout_local_gpu.txt 2>> $R/progress_local_gpu.log
