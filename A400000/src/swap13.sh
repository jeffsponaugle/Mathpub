#!/bin/bash
# swap run2 from city12 (n < 2^46) to city13 (n < 2^47): stop watchdog, test city13 against run2,
# swap the generator, restart the watchdog with the new target
cd ~/a400000 || exit 1
NEW=100000000000000
touch run2/STOP_WATCHDOG
for k in $(seq 1 90); do pgrep -f watchdog2.sh > /dev/null || break; sleep 1; done
echo "watchdog running: $(pgrep -f watchdog2.sh | wc -l)"; rm -f run2/STOP_WATCHDOG
cd src && clang -O3 -mcpu=native -fno-math-errno -DLEVEL_INT=1 -DHMAX=1048575 -DTIERS=24,64,128,192,768,4096 -DMAINT_MUL=16 -DMAINT_ADD=262144 -Wno-unused-function -Wno-gnu-folding-constant -o city13 city13.c || exit 1
c=$(ls ~/a400000/run2/ckpt/ck_*.bin | sort | head -1); n=$(basename $c .bin | sed 's/ck_0*//')
rm -rf /tmp/r12 && mkdir -p /tmp/r12/ckpt && cp $c /tmp/r12/ckpt/ && echo /tmp/r12/ckpt/$(basename $c) > /tmp/r12/ckpt/latest
./city13 -N $(( n + 2 * 2147483648 )) -d /tmp/r12 -r -c 2147483648 2>&1 | tail -1
ok=1; m=0
for x in $(grep -o "n=[0-9]* " /tmp/r12/progress.log | sed 's/n=//'); do
  a=$(grep -o "n=$x [0-9.]* ns/term hash=[0-9a-f]*" /tmp/r12/progress.log | awk '{print $4}')
  b=$(grep -o "n=$x [0-9.]* ns/term hash=[0-9a-f]*" ~/a400000/run2/progress.log | tail -1 | awk '{print $4}')
  echo "n=$x $a $b"; [ "$a" = "$b" ] || ok=0; m=$((m + 1))
done
[ $m -ge 4 ] || ok=0
if [ $ok != 1 ]; then echo "MISMATCH -- not swapping"; nohup ~/a400000/watchdog2.sh ~/a400000/run2/city12.bin 70000000000000 > /dev/null 2>&1 < /dev/null & exit 1; fi
cd ~/a400000
pkill -f run2/city12.bin; sleep 2; echo "old city12 running: $(pgrep -f run2/city12.bin | wc -l)"
cp src/city13 run2/city13.bin && cp src/city13.c run2/
echo "resuming from: $(cat run2/ckpt/latest)"
nohup caffeinate -i ~/a400000/run2/city13.bin -N $NEW -d ~/a400000/run2 -c 2147483648 -s -r > ~/a400000/run2/run13.out 2>&1 < /dev/null &
nohup ~/a400000/watchdog2.sh ~/a400000/run2/city13.bin $NEW > /dev/null 2>&1 < /dev/null &
sleep 45
pgrep -fl city13.bin; pgrep -fl "src/ship.sh" | head -1; pgrep -fl watchdog
grep -o "n=[0-9]* [0-9.]* ns/term" run2/progress.log | tail -3 | tr "\n" " "; echo; tail -2 run2/watchdog.log
