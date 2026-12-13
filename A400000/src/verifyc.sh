#!/bin/bash
# verifyc.sh RUN_DIR BIN [JOBS] -- a helper machine (mathc, mathg): memo-free recompute (BIN = city13v, n < 2^47) of
# every staged run2 segment.  A segment is staged when RUN_DIR holds its chunk seq_<start>.u8.zst and both
# checkpoints (pushed by feedc.sh on mathb).  Verdicts: vstate/<seg>.c2.ok|fail (feedc.sh copies them to mathb).
# Files of finished segments are deleted.  Stop: touch RUN_DIR/STOP_VERIFYC
RUN=${1:?run dir}; BIN=${2:?verifier}; J=${3:-24}; S=2147483648
cd $RUN || exit 1; mkdir -p vstate ckpt seq
for f in vstate/*.c2.running; do [ -e "$f" ] || continue; p=$(cat "$f" 2>/dev/null); { [ -n "$p" ] && kill -0 "$p" 2>/dev/null; } || rm -f "$f"; done
job() {   # seg a b
  local seg=$1 a=$2 b=$3 rc
  echo $BASHPID > vstate/$seg.c2.running
  zstd -q -dc --long=30 seq/seq_$seg.u8.zst | nice -n 5 $BIN -a ckpt/$a -b ckpt/$b -H 2048 -v - > vstate/$seg.c2.log 2>&1
  rc=${PIPESTATUS[1]}
  if [ "$rc" = 0 ]; then mv vstate/$seg.c2.log vstate/$seg.c2.ok; else mv vstate/$seg.c2.log vstate/$seg.c2.fail; fi
  rm -f vstate/$seg.c2.running
}
pending() { [ -e seq/seq_$1.u8.zst ] && [ ! -e vstate/$1.c2.ok ] && [ ! -e vstate/$1.c2.fail ]; }
while [ ! -e $RUN/STOP_VERIFYC ]; do
  for c in $(ls seq/ 2>/dev/null | grep '^seq_.*\.u8\.zst$' | sort); do
    seg=${c#seq_}; seg=${seg%.u8.zst}; s=$((10#$seg))
    a=$(printf "ck_%015d.bin" $((s - 1))); b=$(printf "ck_%015d.bin" $((s - 1 + S)))
    [ -e vstate/$seg.c2.ok ] || [ -e vstate/$seg.c2.fail ] || [ -e vstate/$seg.c2.running ] && continue
    [ -e ckpt/$a ] && [ -e ckpt/$b ] || continue
    [ $(ls vstate/*.c2.running 2>/dev/null | wc -l) -ge $J ] && break
    touch vstate/$seg.c2.running; job $seg $a $b &
  done
  # clean up: chunks with a verdict; a checkpoint once a neighbouring segment has a verdict here, nothing pending
  # needs it, and it is over 2 hours old (new arrivals are never touched; the dispatcher re-sends anything missing)
  for c in $(ls seq/ 2>/dev/null | grep '^seq_.*\.u8\.zst$'); do seg=${c#seq_}; seg=${seg%.u8.zst}
    { [ -e vstate/$seg.c2.ok ] || [ -e vstate/$seg.c2.fail ]; } && [ ! -e vstate/$seg.c2.running ] && rm -f seq/$c; done
  for k in $(find ckpt -name 'ck_*.bin' -mmin +120 2>/dev/null | sed 's|ckpt/||'); do n=$((10#$(echo $k | sed 's/ck_//; s/\.bin//')))
    s1=$(printf "%015d" $((n + 1))); s0=$(printf "%015d" $((n - S + 1)))
    pending $s1 || pending $s0 || [ -e vstate/$s1.c2.running ] || [ -e vstate/$s0.c2.running ] && continue
    { [ -e vstate/$s1.c2.ok ] || [ -e vstate/$s0.c2.ok ] || [ -e vstate/$s1.c2.fail ] || [ -e vstate/$s0.c2.fail ]; } && rm -f ckpt/$k; done
  echo "$(date '+%F %T') ok=$(ls vstate | grep -c 'c2.ok$') fail=$(ls vstate | grep -c 'c2.fail$') running=$(ls vstate | grep -c 'c2.running$') staged=$(ls seq | grep -c 'zst$')" > status.txt
  sleep 20
done
