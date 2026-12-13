#!/bin/bash
# Run each line of a job file as its own sle process (so a node the C code does not handle only stops
# that job), NP at a time.  Output: OUT.d/NNNN.out per job, merged into OUT in job order.
#   usage: runval.sh SLE JOBFILE OUT NP [sle options]
SLE=$1; JOBS=$2; OUT=$3; NP=$4; shift 4
rm -rf $OUT.d; mkdir -p $OUT.d
grep -v '^#' $JOBS | grep . | awk '{printf "%04d %s\n", NR, $0}' > $OUT.d/list
run1() {
  n=$1; shift; job="$*"; d=$OUT_D
  echo "$job" > $d/$n.job
  if ! $SLE "${OPTS[@]}" $d/$n.job > $d/$n.out 2> $d/$n.err; then echo "DIED $job: $(tail -1 $d/$n.err)" >> $d/$n.out; fi
}
export -f run1; export SLE OUT_D=$OUT.d
export OPTS_STR="$*"
cat $OUT.d/list | xargs -P $NP -L 1 bash -c 'OPTS=($OPTS_STR); run1 "$@"' _
cat $(ls $OUT.d/*.out | sort) > $OUT
