#!/bin/bash
# rstatus.sh (runs on each machine): progress of the campaign queues in ~/dbpal-dev/results
cd ~/dbpal-dev/results 2>/dev/null || exit
shopt -s nullglob
now=$(date +%s)
for f in $(ls -t b11L5*.progress b13L4*.progress b13L5*.progress b10v1*.progress a477*.progress c*.progress 2>/dev/null | head -3); do
  t=${f%.progress}
  echo "-- $t: $(grep -c "end " $f) ended; last: $(tail -1 $f)"
  [ -s $t.queue ] && echo "   queue: $(tr "\n" " " < $t.queue)"
done
for f in b11L5*.failed b13L4*.failed b13L5*.failed b10v1*.failed a477*.failed c*.failed; do echo "   !!! failed marker: $f"; done
e=$(ls -t b11L5*.err b13L4*.err b13L5*.err b10v1*.err a477*.err c*.err 2>/dev/null | head -1); [ -n "$e" ] && echo "   now: $(tail -c 220 $e | tr "\r" "\n" | tail -1)"
h=0; pr=0; for f in b11L5*.tsv b13L4*.tsv b13L5*.tsv b10v1*.tsv a477*.tsv c*.tsv; do h=$((h + $(grep -c . $f))); pr=$((pr + $(awk -F'\t' '$2==1' $f | wc -l))); done
echo "   hits in campaign files: $h ($pr prime)"
command -v nvidia-smi >/dev/null && nvidia-smi --query-gpu=index,utilization.gpu,memory.used --format=csv,noheader | sed "s/^/   gpu /"
