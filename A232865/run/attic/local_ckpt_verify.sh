#!/bin/zsh
# After the overnight re-scan: verify a studio production checkpoint (range B) with Lucy on this laptop.
cd "${0:A:h}/.."
while pgrep -f "a232865_verify --state run/verify" >/dev/null; do sleep 60; done
line="x 65190000763240447 m 1729728778505855 S 5f42f172f3c904514fa94faf198b778ad976abb59d5f082da9976e53d9ae3ab2cf72c88c8361ecedb793b3e9dc7b323027fd3fb561c25c"
x=$(echo $line | awk '{print $2}'); m=$(echo $line | awk '{print $4}'); sh=$(echo $line | awk '{print $6}')
F=data/lucy_$x.txt
caffeinate -is ./bin/lucy7 $x 5 c,0,1,2,3 > $F 2>/dev/null && caffeinate -is ./bin/lucy7 $x 5 4,5,6,7,w >> $F 2>/dev/null
python3 src/crt.py $F > data/crt_$x.txt
pi=$(awk -F'pi=' '/^x=/{split($2,a," "); print a[1]}' data/crt_$x.txt)
lh=$(awk -F= '/^S7hex=/{print $2}' data/crt_$x.txt)
if grep -qF "bound_ok=True mod2^64_ok=True" data/crt_$x.txt && [[ "$pi" == "$m" && "$lh" == "$sh" ]]; then echo "$(date) CHECKPOINT VERIFIED x=$x (studio range B production matches Lucy)"
else echo "$(date) CHECKPOINT MISMATCH x=$x run m=$m Lucy pi=$pi"; fi
