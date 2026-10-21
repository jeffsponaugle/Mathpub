#!/bin/bash
# health.sh: one-screen health summary of the A263541 run
cd /Users/jbs/src/math/A263541
echo "$(date '+%H:%M:%S') main: $(head -1 status.txt | cut -c21-) "
sed -n 2p status.txt
grep -E "ALERT|^ERR" status.txt | head -5
awk '/hits/{f=1;next} f && $1>3635990471985 {print "NEW HIT:", $0}' status.txt
head -2 vstatus.txt | tr '\n' ' '; echo
for h in jbs@10.1.30.36 jbs@10.1.30.37 jeffsponauglejbs@10.1.10.6 jbs@10.1.1.212; do
  ssh -o BatchMode=yes -o ConnectTimeout=8 $h 'echo "$(hostname -s): gpu $(pgrep -f "[g]pu_driver.py" | wc -l | tr -d " ")/$(pgrep -x gpu_a263541 | wc -l | tr -d " ")$(pgrep -x mtl_a263541 | wc -l | tr -d " ") verify-chunks $(pgrep -x chunk | wc -l | tr -d " ") gpu-errs $(grep -c ^ERR A263541/grun/results.log)"' 2>&1 | tail -1
done
echo "local: gpu $(pgrep -f '[g]pu_driver.py' | wc -l | tr -d ' ')/$(pgrep -x mtl_a263541 | wc -l | tr -d ' ') verify-chunks $(pgrep -x chunk | wc -l | tr -d ' ') coord $(pgrep -f '[c]oord2.py' | wc -l | tr -d ' ') verifier $(pgrep -f '[v]erify.py' | wc -l | tr -d ' ') gpu-errs $(grep -c ^ERR grun/results.log)"
