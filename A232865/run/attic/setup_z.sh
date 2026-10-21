#!/bin/zsh
# After the checkpoint verifications: Lucy at Z on the studio -> data/state_Z.txt (start of local stage 3,
# end of the Orin range). Then wait for the Orin to finish and check its final state against it.
cd "${0:A:h}/.."
Z=99499999999999999
F=data/lucy_$Z.txt
S="ssh -o BatchMode=yes jeffsponauglejbs@10.1.10.6"
until grep -q "m4 chain armed" run/setup_y2.log 2>/dev/null; do sleep 60; done
while pgrep -f "run/verify_queue.sh" >/dev/null; do sleep 60; done
while $=S "pgrep lucy7 >/dev/null"; do sleep 60; done
echo "$(date) starting Lucy at $Z"
$=S "cd ~/A232865 && ./bin/lucy7 $Z 5 c,0,1,2,3 > $F 2> data/lucy_$Z.log && ./bin/lucy7 $Z 5 4,5,6,7,w >> $F 2>> data/lucy_$Z.log" || exit 1
scp -q jeffsponauglejbs@10.1.10.6:~/A232865/$F data/ || exit 1
python3 src/crt.py $F > data/crt_$Z.txt
cat data/crt_$Z.txt
grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$Z.txt || { echo "CRT CHECK FAILED"; exit 2; }
pi=$(awk -F'pi=' '/^x=/{split($2,a," "); print a[1]}' data/crt_$Z.txt)
sh=$(awk -F= '/^S7hex=/{print $2}' data/crt_$Z.txt)
printf "x %s\nm %s\nS %s\n" $Z $pi $sh > data/state_$Z.txt
cp data/state_$Z.txt data/state_Z.txt
echo "$(date) state_Z ready"; cat data/state_Z.txt
# check the Orin's final state when it is done
O="ssh -o BatchMode=yes jbs@10.1.30.40"
until [[ "$($=O "awk '/^x/{print \$2}' ~/A232865/run/orin/state.txt" 2>/dev/null)" == "$Z" ]] && ! $=O "pgrep -f 'bin/a232865_cuda --state run/orin' >/dev/null"; do sleep 300; done
scp -q jbs@10.1.30.40:~/A232865/run/orin/state.txt data/orin_final_state.txt
if diff <(awk '{print $1, $2}' data/orin_final_state.txt) <(awk '{print $1, $2}' data/state_Z.txt) >/dev/null; then
  echo "$(date) BOUNDARY CHECK OK: Orin final state == Lucy state at Z"
else
  echo "$(date) BOUNDARY CHECK FAILED: Orin final state != Lucy state at Z"; diff data/orin_final_state.txt data/state_Z.txt
fi
