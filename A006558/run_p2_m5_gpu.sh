#!/bin/zsh
# A006558(11) PASS 2, M5 GPU worker, descending, full speed.  See run_p2_m5_cpu.sh.
cd "$(dirname "$0")"
LO=2642166652554075; HI=17707503256664347
export A6_EXT_INTERVAL=10 A6_NB=4 A6_GPU_DUTY=1.0
R=runs/a11_pass2
exec caffeinate -i ./gpu/a006558_gpu 8 $LO $HI 36 $R/done_m5_gpu.txt $R/runs_m5_gpu.txt \
     $R/done_m5_cpu.txt,$R/exclude_m5.txt desc - >> $R/stdout_m5_gpu.txt 2>> $R/progress_m5_gpu.log
