#!/bin/zsh
# After the Lucy run for the Orin boundary finishes on the studio:
#   1. run Lucy at Y2 on the studio (two rounds of 5 tasks to bound memory),
#   2. build + check the exact state (CRT), save as data/state_Y2.txt,
#   3. restart the studio search with END=Y2,
#   4. start run/m4_chain.sh (local second range Y2 .. 97999999999999999 after the first range ends).
cd "${0:A:h}/.."
Y2=91499999999999999
F=data/lucy_$Y2.txt
S="ssh -o BatchMode=yes jeffsponauglejbs@10.1.10.6"
until [[ "$($=S "grep -c '^RES' ~/A232865/data/lucy_97999999999999999.txt" 2>/dev/null)" == "10" ]] && ! $=S "pgrep lucy7 >/dev/null"; do sleep 60; done
echo "$(date) starting Lucy at $Y2"
$=S "cd ~/A232865 && (nohup sh -c './bin/lucy7 $Y2 5 c,0,1,2,3 > $F 2> data/lucy_$Y2.log; ./bin/lucy7 $Y2 5 4,5,6,7,w >> $F 2>> data/lucy_$Y2.log' > /dev/null 2>&1 < /dev/null &)"
sleep 30
until [[ "$($=S "grep -c '^RES' ~/A232865/$F" 2>/dev/null)" == "10" ]]; do sleep 60; done
scp -q jeffsponauglejbs@10.1.10.6:~/A232865/$F data/ || exit 1
python3 src/crt.py $F > data/crt_$Y2.txt
cat data/crt_$Y2.txt
grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$Y2.txt || { echo "CRT CHECK FAILED"; exit 2; }
pi=$(awk -F'pi=' '/^x=/{split($2,a," "); print a[1]}' data/crt_$Y2.txt)
sh=$(awk -F= '/^S7hex=/{print $2}' data/crt_$Y2.txt)
printf "x %s\nm %s\nS %s\n" $Y2 $pi $sh > data/state_$Y2.txt
cp data/state_$Y2.txt data/state_Y2.txt
cat data/state_Y2.txt
scp -q data/state_$Y2.txt jeffsponauglejbs@10.1.10.6:~/A232865/data/
$=S "cd ~/A232865 && END=$Y2 ./run/restart_studio.sh"
echo "$(date) studio end set to $Y2"
nohup ./run/m4_chain.sh > run/m4_chain.log 2>&1 &
echo "$(date) m4 chain armed"
