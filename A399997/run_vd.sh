#!/bin/sh
# Independent value-driven checks of a(15) and a(16), one after the other, on one Spark.
#   setsid nohup ./run_vd.sh > run_vd.log 2>&1 < /dev/null &
cd ~/A399997 || exit 1
for nk in "15 14" "16 16"; do
    set -- $nk
    echo "start n=$1 K=$2 $(date)"
    ./new/a399997_vd "$1" "$2" -t 19 > "vd_$1_$2.out" 2> "vd_$1_$2.err"
    echo "done  n=$1 K=$2 $(date): $(tail -n 1 "vd_$1_$2.out")"
done
