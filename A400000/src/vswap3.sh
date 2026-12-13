#!/bin/bash
cd /fast/a400000/run2 || exit 1
touch STOP_VERIFYD
for k in $(seq 1 60); do pgrep -f "verifyd2.sh /fast/a400000/run2" > /dev/null || break; sleep 1; done
sleep 2
# the old daemon left markers without PIDs: attach the PID of each segment's worker process
for f in vstate/*.c2.running vstate/*.pl.running; do
  [ -e "$f" ] || continue
  seg=$(basename "$f" | cut -d. -f1); start=$((10#$seg)); end=$((start + 2147483648 - 1))
  pid=$(pgrep -f -- "-b ckpt/$(printf 'ck_%015d.bin' $end)" | head -1)
  if [ -n "$pid" ]; then echo "$pid" > "$f"; else rm -f "$f"; fi
done
echo "live markers: $(ls vstate/*.running 2>/dev/null | wc -l)"
rm -f STOP_VERIFYD
nohup /fast/a400000/src/verifyd3.sh /fast/a400000/run2 64 4 128 city5v > /fast/a400000/run2/verifyd.log 2>&1 < /dev/null &
sleep 30; cat status.txt
