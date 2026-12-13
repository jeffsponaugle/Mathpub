#!/bin/bash
# studioverify.sh JOBS FROM_SEG TO_SEG -- Studio: memo-free recompute (city10v) of run2 segments
# FROM_SEG down to TO_SEG (segment k covers (k*2^31, (k+1)*2^31]), fetching checkpoints and chunks
# from mathb; verdicts go to mathb's vstate/<seg>.c2.{ok,fail} so its own daemon skips them.
J=${1:?jobs}; HI=${2:?from}; LO=${3:?to}
BIN=~/a400000/src/city10v; W=/tmp/studioverify; mkdir -p $W
R=jbs@10.1.30.21; RD=/fast/a400000/run2; S=2147483648
one() {
  k=$1; a=$((k * S)); b=$(((k + 1) * S)); seg=$(printf "%015d" $((a + 1)))
  if ssh -o BatchMode=yes $R "test -e $RD/vstate/$seg.c2.ok -o -e $RD/vstate/$seg.c2.running"; then return; fi
  d=$W/$k; mkdir -p $d
  ca=$(printf 'ck_%015d.bin' $a); cb=$(printf 'ck_%015d.bin' $b)
  scp -q "$R:$RD/ckpt/$ca" "$R:$RD/ckpt/$cb" $d/ 2>/dev/null || { rm -rf $d; return; }
  # the Studio has no zstd: stream the decompressed chunk from mathb
  ssh -o BatchMode=yes $R "zstd -q -dc --long=30 $RD/seq/seq_$seg.u8.zst" | nice -n 10 $BIN -a $d/$ca -b $d/$cb -H 2048 -v - > $d/result.txt 2>&1
  rc=${PIPESTATUS[1]}
  if [ "$rc" = 0 ]; then kind=c2.ok; else kind=c2.fail; fi
  scp -q $d/result.txt "$R:$RD/vstate/$seg.$kind"
  echo "$(date '+%H:%M') segment $k: $(tail -1 $d/result.txt)"
  rm -rf $d
}
export -f one; export W R RD S BIN
seq $HI -1 $LO | xargs -P "$J" -I{} bash -c 'one {}'
