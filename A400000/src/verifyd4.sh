#!/bin/bash
# verifyd4.sh RUN_DIR [C2_JOBS] [PLAIN_JOBS] [PLAIN_EVERY] [V2] [C2_BELOW] -- runs on mathb (verifyd3.sh with a much cheaper
# scan: running jobs are counted once per scan and the loop forks nothing; memo-free jobs only for segments starting
# below C2_BELOW, since feedall.sh hands the segments above it to the helper machines).
# Segments ending at n >= 1.7e13 use city12v (memo-free city12, n < 2^46) instead of V2; plain samples use
# verify_h20x (verify.c with the 128-bit switch at 2^17, n < 2^46) everywhere.
# (run2: city5v = memo-free city5, verify_h20 = plain verifier; height cap 2^20)
# For consecutive checkpoints (A, B] with a stored sequence chunk:
#   * every segment is recomputed by city2 (no memo layer): vstate/<seg>.c2.{ok,fail}
#   * every PLAIN_EVERY-th segment, and the first 16, also by the fully independent plain
#     verifier (verify.c): vstate/<seg>.pl.{ok,fail}   (older runs left these as <seg>.ok)
# Both check the stored terms, the stats and the sight-line state at B.  status.txt sums it up.
RUN=${1:?run dir}; J2=${2:-24}; JP=${3:-48}; EVERY=${4:-32}; V2=${5:-city5v}; C2BELOW=${6:-999999999999999999}
SRC=$(cd "$(dirname "$0")" && pwd)
cd "$RUN" || exit 1
mkdir -p vstate
# keep markers of jobs that are still alive (a restarted daemon must not duplicate them)
for f in vstate/*.c2.running vstate/*.pl.running; do
  [ -e "$f" ] || continue
  p=$(cat "$f" 2>/dev/null); if [ -z "$p" ] || ! kill -0 "$p" 2>/dev/null; then rm -f "$f"; fi
done
nrun() { ls vstate/*."$1".running 2>/dev/null | wc -l; }
job() {   # kind a b chunk seg
  local kind=$1 a=$2 b=$3 chunk=$4 seg=$5 bin=$6 H=2048 rc
  echo $BASHPID > "vstate/$seg.$kind.running"
  while :; do
    if [ "$kind" = c2 ]; then zstd -q -dc --long=30 "$chunk" | nice -n 5 "$SRC/$bin" -a "$a" -b "$b" -H $H -v - > "vstate/$seg.$kind.log" 2>&1
    else zstd -q -dc --long=30 "$chunk" | nice -n 10 "$SRC/verify_h20x" -a "$a" -b "$b" -H $H -s - > "vstate/$seg.$kind.log" 2>&1; fi
    rc=${PIPESTATUS[1]}
    if [ "$rc" = 3 ] && [ $H -lt 1048575 ]; then H=$((H * 4)); [ $H -gt 1048575 ] && H=1048575; continue; fi
    if [ "$kind" = c2 ] && [ "$rc" = 2 ] && grep -q "height cap" "vstate/$seg.$kind.log" && [ $H -lt 1048575 ]; then H=$((H * 4)); [ $H -gt 1048575 ] && H=1048575; continue; fi
    break
  done
  if [ "$rc" = 0 ]; then mv "vstate/$seg.$kind.log" "vstate/$seg.$kind.ok"; else mv "vstate/$seg.$kind.log" "vstate/$seg.$kind.fail"; fi
  rm -f "vstate/$seg.$kind.running"
}
while true; do
  prev=0; pn=0; idx=0; c2upto=0; gap=0; c2ok=0; c2fail=0; plok=0; plfail=0; nc2=$(nrun c2); npl=$(nrun pl)
  for c in $(ls ckpt/ck_*.bin 2>/dev/null | sort); do
    b=${c##*/}; b=${b#ck_}; b=${b%.bin}; n=$((10#$b))
    printf -v seg "%015d" $((pn + 1))
    chunk="seq/seq_$seg.u8.zst"
    [ -e "vstate/$seg.ok" ] && [ ! -e "vstate/$seg.pl.ok" ] && mv "vstate/$seg.ok" "vstate/$seg.pl.ok"
    [ -e "vstate/$seg.fail" ] && [ ! -e "vstate/$seg.pl.fail" ] && mv "vstate/$seg.fail" "vstate/$seg.pl.fail"
    if [ -e "vstate/$seg.c2.ok" ]; then c2ok=$((c2ok + 1)); [ $gap = 0 ] && c2upto=$n
    else
      gap=1
      [ -e "vstate/$seg.c2.fail" ] && c2fail=$((c2fail + 1))
      if [ $pn -lt $C2BELOW ] && [ ! -e "vstate/$seg.c2.fail" ] && [ ! -e "vstate/$seg.c2.running" ] && [ -e "$chunk" ] && [ $nc2 -lt $J2 ]; then
        nc2=$((nc2 + 1))
        v2=$V2; [ $n -ge 17000000000000 ] && v2=city12v
        touch "vstate/$seg.c2.running"; job c2 "$prev" "$c" "$chunk" "$seg" "$v2" &
      fi
    fi
    if [ $idx -lt 16 ] || [ $((idx % EVERY)) = 0 ]; then
      if [ -e "vstate/$seg.pl.ok" ]; then plok=$((plok + 1))
      elif [ -e "vstate/$seg.pl.fail" ]; then plfail=$((plfail + 1))
      elif [ ! -e "vstate/$seg.pl.running" ] && [ ! -e "vstate/$seg.running" ] && [ -e "$chunk" ] && [ $npl -lt $JP ]; then
        npl=$((npl + 1))
        touch "vstate/$seg.pl.running"; job pl "$prev" "$c" "$chunk" "$seg" verify_h20x &
      fi
    fi
    prev=$c; pn=$n; idx=$((idx + 1))
  done
  echo "$(date '+%F %T') memo-free recompute ($V2) verified without gaps through n=$c2upto (ok=$c2ok fail=$c2fail running=$(nrun c2)); plain-verifier sample ok=$plok fail=$plfail running=$(( $(nrun pl) + $(ls vstate/*[0-9].running 2>/dev/null | wc -l) )); checkpoints=$idx" > status.txt
  [ -e STOP_VERIFYD ] && exit 0
  sleep 20
done
