#!/bin/zsh
# A006558(11) search, local CPU worker.  All workers share LO/HI and 2^36-unit numbering
# (base0 = LO & ~(2^36-1)); each appends finished units to its own done file and skips units
# in the others' done files (re-read every A6_EXT_INTERVAL s).  Resumable: just re-run.
cd "$(dirname "$0")"
LO=2642166652554075        # a(10): any 11-run starts at or after the first 10-run
HI=17707503256664347       # one past the known 11-run (Wasserman's bound), as end-to-end check
RANGE=${RANGE:-0:85301}    # units this worker may take (ascending)
THREADS=${THREADS:-14}
export A6_EXT_INTERVAL=10
R=runs/a11
exec caffeinate -i nice -n ${NICE:-10} ./a006558 8 $LO $HI $THREADS 36 $R/done.txt $R/runs.txt \
     $R/done_gpu.txt,$R/done_remote_cpu.txt,$R/done_remote_gpu.txt $RANGE >> $R/stdout.txt 2>> $R/progress.log
