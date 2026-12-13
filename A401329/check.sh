#!/bin/sh
# Collect remote outputs and report chunks done / findings.
cd /Users/jbs/src/math/A401329
for h in math2.local math3.local jeffsponauglejbs@10.1.10.6; do scp -q -o ConnectTimeout=5 "${h}:A401329/out/*.txt" out/ < /dev/null; done
done=$(grep -l '^DONE' out/chunk_*.txt | wc -l)
echo "done $done"
grep -hE '^(CYCLE|ABOVE|CAP|OVERFLOW)' out/*.txt
