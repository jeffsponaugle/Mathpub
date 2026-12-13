#!/bin/bash
# feedc.sh HOST RDIR KSTART KEND [AHEAD] -- mathb: stage run2 segments KSTART <= k < KEND on a helper machine
# (chunk + both checkpoints, via rsync; checkpoints first) for verifyc.sh there, keeping about AHEAD segments
# staged beyond the helper's verdicts, and copy the helper's verdicts (vstate/*.c2.ok|fail) into run2/vstate here
# so verifyd3.sh skips those segments.  Stop: touch run2/STOP_FEEDC
H=${1:?host}; RD=${2:?remote run dir}; K0=${3:?first segment}; K1=${4:?end segment}; AHEAD=${5:-150}
RUN=/fast/a400000/run2; S=2147483648; tag=$(echo $H | tr -c 'a-z0-9\n' '_')
cd $RUN || exit 1
while [ ! -e $RUN/STOP_FEEDC ]; do
  rsync -a --include='*.c2.ok' --include='*.c2.fail' --exclude='*' $H:$RD/vstate/ $RUN/vstate/ 2>/dev/null
  last=$(ls ckpt | tail -1); kmax=$(( 10#$(echo $last | sed 's/ck_//; s/\.bin//') / S - 1 )); [ $kmax -ge $K1 ] && kmax=$((K1 - 1))
  staged=$(cat feedc.$tag.k 2>/dev/null || echo $((K0 - 1)))
  ndone=0; for ((k = K0; k <= staged; k++)); do [ -e vstate/$(printf "%015d" $((k * S + 1))).c2.ok ] && ndone=$((ndone + 1)); done
  list=$(mktemp); k=$((staged + 1))
  while [ $k -le $kmax ] && [ $((k - K0 - ndone)) -lt $AHEAD ]; do
    seg=$(printf "%015d" $((k * S + 1)))
    if [ ! -e vstate/$seg.c2.ok ]; then
      echo "seq/seq_$seg.u8.zst" >> $list.sq
      printf "ckpt/ck_%015d.bin\nckpt/ck_%015d.bin\n" $((k * S)) $(((k + 1) * S)) >> $list.ck
    fi
    k=$((k + 1))
  done
  if [ -s $list.sq ]; then
    sort -u $list.ck -o $list.ck
    rsync -a --files-from=$list.ck $RUN/ $H:$RD/ && rsync -a --files-from=$list.sq $RUN/ $H:$RD/ && echo $((k - 1)) > feedc.$tag.k
  fi
  rm -f $list $list.ck $list.sq
  echo "$(date '+%F %T') $H: staged through k=$(cat feedc.$tag.k 2>/dev/null) of [$K0,$K1), kmax $kmax, verdicts $ndone" > feedc.$tag.status
  sleep 60
done
