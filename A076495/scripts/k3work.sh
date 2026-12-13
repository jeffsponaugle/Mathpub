#!/bin/bash
# Odd case of a(5) (sigma(x) = 3x + 5, x odd, x <= N), split into NPART parts with
# `a5 kdfs --part i/NPART`.  Runs the parts listed in runs/k3/todo.TAG one at a time.
#
# usage: scripts/k3work.sh TAG N NPART THREADS
#   * waits first until no brute-force worker (scripts/bfworker.sh) is running here;
#   * runs/k3/todo.TAG (part numbers, whitespace separated) is re-read before each part,
#     so parts can be added or moved between machines while it runs;
#   * a part is skipped if its output is complete, or runs/k3/skip/N_NPART_PART exists
#     (a failed part gets runs/k3/failed/N_NPART_PART);
#   * runs/k3/STOP makes it exit before starting another part;
#   * log: runs/k3/work.TAG.log.
set -u
cd "$(dirname "$0")/.."
TAG=$1; N=$2; NPART=$3; T=$4
D=runs/k3
mkdir -p $D/skip $D/failed
log() { echo "$(date '+%F %T') $*" >> $D/work.$TAG.log; }
while pgrep -f "[b]fworker\.sh" > /dev/null; do sleep 60; done
log "worker start N=$N parts=$NPART threads=$T"
while :; do
  [ -e $D/STOP ] && { log "STOP file present, exiting"; break; }
  next=""
  for p in $(cat $D/todo.$TAG 2>/dev/null); do
    out=$D/k3odd_${N}_p${p}of${NPART}.txt
    [ -e $D/skip/${N}_${NPART}_$p ] || [ -e $D/failed/${N}_${NPART}_$p ] || [ -s $out ] && continue
    next=$p
    break
  done
  [ -z "$next" ] && break
  out=$D/k3odd_${N}_p${next}of${NPART}.txt
  err=$D/k3odd_${N}_p${next}of${NPART}.err
  log "start part $next/$NPART"
  ./bin/a5 kdfs --N $N --K 3 --odd --cmin 5 --cmax 5 --threads $T --top 1e16 --blk 8 --plimit 1e9 \
    --part $next/$NPART > $out.part 2> $err && mv $out.part $out
  rc=$?
  log "end   part $next/$NPART: exit $rc $(tail -1 $err)"
  [ $rc -ne 0 ] && { touch $D/failed/${N}_${NPART}_$next; log "FAILED part $next"; }
done
log "worker finished"
