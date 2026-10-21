#!/bin/zsh
# A006558(11) PASS 2 (independent re-search), local CPU worker, ascending.
# Pass 2 swaps machines: this Mac re-searches the units the M5 did in pass 1
# (units assigned to the M5 in pass 2 are listed in exclude_local.txt and skipped).
cd "$(dirname "$0")"
LO=2642166652554075; HI=17707503256664347
export A6_EXT_INTERVAL=10
R=runs/a11_pass2
exec caffeinate -i ./a006558 8 $LO $HI ${THREADS:-14} 36 $R/done_local_cpu.txt $R/runs_local_cpu.txt \
     ${EXT:-$R/done_local_gpu.txt,$R/exclude_local.txt} ${RANGE:--} >> $R/stdout_local_cpu.txt 2>> $R/progress_local_cpu.log
