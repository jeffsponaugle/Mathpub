#!/bin/bash
# ship.sh RUN_DIR REMOTE REMOTE_DIR [JOBS] -- runs on the compute machine (Studio).
# Each completed sequence chunk is gzip'ed on the fly and streamed to mathb (recv2.sh stores it
# zstd-compressed and reports the MD5 of what it decompressed); the local chunk is deleted only
# when that matches the local MD5.  Up to JOBS chunks are in flight at once.  Checkpoints and
# logs are mirrored with rsync; locally only the newest 3 checkpoints are kept.
RUN=${1:?run dir}; REMOTE=${2:?user@host}; RDIR=${3:?remote dir}; MAXJ=${4:-3}
RECV=/fast/a400000/src/recv2.sh
log() { echo "$(date '+%F %T') $*"; }
ship_one() {
  local f=$1 b lsum rsum
  b=$(basename "$f")
  ( openssl dgst -md5 -r "$f" | cut -d' ' -f1 > "$f.lsum" ) &
  rsum=$(gzip -1 -c "$f" | ssh -o BatchMode=yes "$REMOTE" "$RECV '$RDIR/seq' '$b'")
  wait
  lsum=$(cat "$f.lsum" 2>/dev/null)
  if [ -n "$lsum" ] && [ "$lsum" = "$rsum" ]; then rm -f "$f" "$f.lsum" "$f.shipping"; log "shipped $b"
  else rm -f "$f.lsum" "$f.shipping"; log "ship/checksum problem for $b (local=$lsum remote=$rsum), will retry"; fi
}
ssh -o BatchMode=yes "$REMOTE" "mkdir -p '$RDIR/seq' '$RDIR/ckpt'" || exit 1
rm -f "$RUN"/seq/*.shipping "$RUN"/seq/*.lsum
while true; do
  for f in "$RUN"/seq/seq_*.u8; do
    [ -e "$f" ] || continue
    [ -e "$f.shipping" ] && continue
    while [ "$(jobs -rp | wc -l)" -ge "$MAXJ" ]; do sleep 0.5; done
    touch "$f.shipping"
    ship_one "$f" &
  done
  cks=( $(ls "$RUN"/ckpt/ck_*.bin 2>/dev/null | sort) )
  if [ ${#cks[@]} -gt 0 ] && rsync -a "${cks[@]}" "$REMOTE:$RDIR/ckpt/"; then
    for ((k = 0; k < ${#cks[@]} - 3; k++)); do rm -f "${cks[$k]}"; done
  fi
  rsync -a "$RUN"/events.log "$RUN"/progress.log "$REMOTE:$RDIR/" 2>/dev/null
  [ -e "$RUN/STOP_SHIPPER" ] && { log "stop requested"; wait; exit 0; }
  sleep 1
done
