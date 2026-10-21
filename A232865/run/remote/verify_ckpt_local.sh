#!/bin/zsh
# verify_ckpt_local.sh (runs ON the studio) -- check one production checkpoint (line of
# run/studio/checkpoints.txt) against an independent Lucy computation at the same x. Waits until no
# other lucy7 is running (memory), runs lucy7 in two rounds of 5 tasks, combines with crt.py, and prints
# "CHECKPOINT VERIFIED" if pi(x) and the full S(x) equal the run's values, else "CHECKPOINT MISMATCH".
# The same check was also run from the laptop (run/attic/local_ckpt_verify.sh): VERIFIED for
# x = 65190000763240447 on 2026-10-12.
cd ~/A232865
line="x 65190000763240447 m 1729728778505855 S 5f42f172f3c904514fa94faf198b778ad976abb59d5f082da9976e53d9ae3ab2cf72c88c8361ecedb793b3e9dc7b323027fd3fb561c25c"
x=$(echo $line | awk "{print \$2}"); m=$(echo $line | awk "{print \$4}"); sh=$(echo $line | awk "{print \$6}")
while pgrep -x lucy7 >/dev/null; do sleep 60; done
./bin/lucy7 $x 5 c,0,1,2,3 > data/lucy_$x.txt 2>/dev/null && ./bin/lucy7 $x 5 4,5,6,7,w >> data/lucy_$x.txt 2>/dev/null
python3 src/crt.py data/lucy_$x.txt > data/crt_$x.txt
pi=$(awk -F"pi=" "/^x=/{split(\$2,a,\" \"); print a[1]}" data/crt_$x.txt)
lh=$(awk -F= "/^S7hex=/{print \$2}" data/crt_$x.txt)
if grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$x.txt && [[ "$pi" == "$m" && "$lh" == "$sh" ]]; then echo "$(date) CHECKPOINT VERIFIED x=$x"
else echo "$(date) CHECKPOINT MISMATCH x=$x run m=$m Lucy pi=$pi"; fi
