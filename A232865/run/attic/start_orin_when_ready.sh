#!/bin/zsh
# Wait for the studio Lucy run at Y (10 RES lines), build the exact state with CRT, sanity-check it,
# install it as the Orin's start state and start the Orin search.
cd "${0:A:h}/.."
Y=97999999999999999
F=data/lucy_$Y.txt
until [[ "$(ssh -o BatchMode=yes jeffsponauglejbs@10.1.10.6 "grep -c '^RES' ~/A232865/$F" 2>/dev/null)" == "10" ]]; do sleep 60; done
scp -q jeffsponauglejbs@10.1.10.6:~/A232865/$F data/ || exit 1
python3 src/crt.py $F > data/crt_$Y.txt
cat data/crt_$Y.txt
grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$Y.txt || { echo "CRT CHECK FAILED"; exit 2; }
pi=$(awk -F'pi=' '/^x=/{split($2,a," "); print a[1]}' data/crt_$Y.txt)
sh=$(awk -F= '/^S7hex=/{print $2}' data/crt_$Y.txt)
printf "x %s\nm %s\nS %s\n" $Y $pi $sh > data/state_$Y.txt
cat data/state_$Y.txt
scp -q data/state_$Y.txt jeffsponauglejbs@10.1.10.6:~/A232865/data/
scp -q data/state_$Y.txt jbs@10.1.30.40:~/A232865/data/
ssh -o BatchMode=yes jbs@10.1.30.40 "cd ~/A232865 && [ -f run/orin/state.txt ] || cp data/state_$Y.txt run/orin/state.txt; ./run/restart_orin.sh"
echo "$(date) Orin started"
