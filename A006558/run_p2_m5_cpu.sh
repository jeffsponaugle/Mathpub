#!/bin/zsh
# A006558(11) PASS 2, M5 CPU worker, ascending.  The M5 re-searches the units this Mac did
# in pass 1 (units assigned to the other Mac are listed in exclude_m5.txt and skipped).
cd "$(dirname "$0")"
LO=2642166652554075; HI=17707503256664347
export A6_EXT_INTERVAL=10
R=runs/a11_pass2
exec caffeinate -i nice -n 10 ./a006558 8 $LO $HI ${THREADS:-16} 36 $R/done_m5_cpu.txt $R/runs_m5_cpu.txt \
     $R/done_m5_gpu.txt,$R/exclude_m5.txt - >> $R/stdout_m5_cpu.txt 2>> $R/progress_m5_cpu.log
