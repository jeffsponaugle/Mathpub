#!/bin/zsh
# Independently verify a production checkpoint line "x X m M S HEX": Lucy at x on the studio (two rounds
# of 5 tasks), CRT, and compare pi(x) and S(x) with the checkpoint.
# Usage: run/verify_checkpoint.sh "<checkpoint line>"
cd "${0:A:h}/.."
line=$1
x=$(echo $line | awk '{print $2}'); m=$(echo $line | awk '{print $4}'); sh=$(echo $line | awk '{print $6}')
[[ -n "$x" && -n "$m" && -n "$sh" ]] || { echo "bad checkpoint line"; exit 1; }
S="ssh -o BatchMode=yes jeffsponauglejbs@10.1.10.6"
F=data/lucy_$x.txt
while $=S "pgrep lucy7 >/dev/null"; do sleep 60; done     # one Lucy run at a time on the studio
$=S "cd ~/A232865 && ./bin/lucy7 $x 5 c,0,1,2,3 > $F 2>/dev/null && ./bin/lucy7 $x 5 4,5,6,7,w >> $F 2>/dev/null" || exit 1
scp -q jeffsponauglejbs@10.1.10.6:~/A232865/$F data/ || exit 1
python3 src/crt.py $F > data/crt_$x.txt
pi=$(awk -F'pi=' '/^x=/{split($2,a," "); print a[1]}' data/crt_$x.txt)
lh=$(awk -F= '/^S7hex=/{print $2}' data/crt_$x.txt)
grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$x.txt || { echo "$(date) x=$x CRT CHECK FAILED"; exit 2; }
if [[ "$pi" == "$m" && "$lh" == "$sh" ]]; then echo "$(date) CHECKPOINT VERIFIED x=$x (pi and S match Lucy)"
else echo "$(date) CHECKPOINT MISMATCH x=$x: run m=$m S=$sh ; Lucy pi=$pi S=$lh"; fi
