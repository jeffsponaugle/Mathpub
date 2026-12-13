#!/bin/bash
# lapverify.sh JOBS SEG... -- laptop: run the independent plain verifier on run2 segments.
# Segment k covers (k*2^31, (k+1)*2^31]; checkpoints and the chunk are fetched from mathb and the
# verdict is copied back to /fast/a400000/run2/vstate/<seg>.lap.{ok,fail}.
J=${1:?jobs}; shift
SRC=$(cd "$(dirname "$0")" && pwd); W=/tmp/lapverify; mkdir -p $W
R=jbs@10.1.30.21; RD=/fast/a400000/run2; S=2147483648
one() {
  k=$1; a=$((k * S)); b=$(((k + 1) * S)); seg=$(printf "%015d" $((a + 1)))
  d=$W/$k; mkdir -p $d
  scp -q "$R:$RD/ckpt/$(printf 'ck_%015d.bin' $a)" "$R:$RD/ckpt/$(printf 'ck_%015d.bin' $b)" "$R:$RD/seq/seq_$seg.u8.zst" $d/ || { echo "segment $k: fetch failed"; return; }
  zstd -q -dc --long=30 $d/seq_$seg.u8.zst | nice -n 15 $SRC/verify_h20 -a $d/$(printf 'ck_%015d.bin' $a) -b $d/$(printf 'ck_%015d.bin' $b) -H 2048 -s - > $d/result.txt 2>&1
  rc=$?
  [ $rc = 3 ] && { zstd -q -dc --long=30 $d/seq_$seg.u8.zst | nice -n 15 $SRC/verify_h20 -a $d/$(printf 'ck_%015d.bin' $a) -b $d/$(printf 'ck_%015d.bin' $b) -H 8192 -s - > $d/result.txt 2>&1; rc=$?; }
  if [ $rc = 0 ]; then kind=lap.ok; else kind=lap.fail; fi
  scp -q $d/result.txt "$R:$RD/vstate/$seg.$kind"
  echo "segment $k ($seg): $(tail -1 $d/result.txt)"
  rm -f $d/*.bin $d/*.zst
}
export -f one; export W R RD S SRC
printf "%s\n" "$@" | xargs -P "$J" -I{} bash -c 'one {}'
