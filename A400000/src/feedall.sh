#!/bin/bash
# feedall.sh KSTART -- mathb: hand run2 segments k >= KSTART to the helper machines in blocks of BLK consecutive
# segments (chunks + checkpoints via rsync, checkpoints first), keeping each helper about AHEAD segments ahead of its
# verdicts, and copy the helpers' verdicts (vstate/*.c2.ok|fail) into run2/vstate so verifyd3.sh skips them.
# Helpers run verifyc.sh.  State: run2/feed/.  Stop: touch run2/STOP_FEEDALL
K0=${1:?first segment}; RUN=/fast/a400000/run2; S=2147483648; BLK=16
HOSTS=(jbs@10.1.30.22 jbs@10.1.30.20 jbs@10.1.30.26 local)          # "local" = a staging directory on mathb itself
RDIRS=(/fast/a400000/run2 /home/jbs/a400000/run2 /home/jbs/a400000/run2 /fast/a400000/helper/run2)
AHEAD=(96 96 64 112)
cd $RUN || exit 1; mkdir -p feed
seg_of() { printf "%015d" $(($1 * S + 1)); }
while [ ! -e $RUN/STOP_FEEDALL ]; do
  last=$(ls ckpt | tail -1); kmax=$(( 10#$(echo $last | sed 's/ck_//; s/\.bin//') / S - 1 ))
  next=$(cat feed/next 2>/dev/null || echo $K0)
  line="$(date '+%F %T') next=$next kmax=$kmax"
  for i in "${!HOSTS[@]}"; do
    H=${HOSTS[$i]}; RD=${RDIRS[$i]}; tag=$(echo $H | sed 's/.*\.//')
    if [ "$H" = local ]; then DST=$RD/; mkdir -p $RD/vstate $RD/ckpt $RD/seq; else DST=$H:$RD/; fi
    rsync -a --include='*.c2.ok' --include='*.c2.fail' --exclude='*' ${DST}vstate/ $RUN/vstate/ 2>/dev/null
    touch feed/assigned.$tag
    inflight=0; : > feed/re.$tag
    while read k; do
      [ -e vstate/$(seg_of $k).c2.ok ] || [ -e vstate/$(seg_of $k).c2.fail ] && continue
      inflight=$((inflight + 1))
      printf "ckpt/ck_%015d.bin\nckpt/ck_%015d.bin\nseq/seq_%s.u8.zst\n" $((k * S)) $(((k + 1) * S)) $(seg_of $k) >> feed/re.$tag
    done < feed/assigned.$tag
    # re-send anything an unfinished segment is missing (rsync skips files already there)
    if [ -s feed/re.$tag ]; then sort -u feed/re.$tag -o feed/re.$tag; grep '^ckpt/' feed/re.$tag > feed/re.ck.$tag
      rsync -a --files-from=feed/re.ck.$tag $RUN/ $DST 2>/dev/null; grep '^seq/' feed/re.$tag > feed/re.sq.$tag; rsync -a --files-from=feed/re.sq.$tag $RUN/ $DST 2>/dev/null; fi
    : > feed/ck.$tag; : > feed/sq.$tag; : > feed/new.$tag
    while [ $inflight -lt ${AHEAD[$i]} ] && [ $((next + BLK - 1)) -le $kmax ]; do
      for ((k = next; k < next + BLK; k++)); do
        [ -e vstate/$(seg_of $k).c2.ok ] && continue
        echo "seq/seq_$(seg_of $k).u8.zst" >> feed/sq.$tag
        printf "ckpt/ck_%015d.bin\nckpt/ck_%015d.bin\n" $((k * S)) $(((k + 1) * S)) >> feed/ck.$tag
        echo $k >> feed/new.$tag; inflight=$((inflight + 1))
      done
      next=$((next + BLK))
    done
    if [ -s feed/sq.$tag ]; then
      sort -u feed/ck.$tag -o feed/ck.$tag
      if rsync -a --files-from=feed/ck.$tag $RUN/ $DST && rsync -a --files-from=feed/sq.$tag $RUN/ $DST; then
        cat feed/new.$tag >> feed/assigned.$tag; echo $next > feed/next
      else
        next=$(cat feed/next 2>/dev/null || echo $K0)          # retry this block next round
      fi
    fi
    line="$line | $tag inflight=$inflight assigned=$(wc -l < feed/assigned.$tag)"
  done
  echo "$line" > feed/status
  sleep 60
done
