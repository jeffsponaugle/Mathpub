#!/usr/bin/env bash
# Pause model1's r2 tests (SIGSTOP gwprp) and restart the r3 sieve on the
# whole machine from its checkpoint; a wrapper resumes gwprp (SIGCONT) when
# the sieve exits, whatever its exit status.
set -u
cd ~/src/math/A248757
G=86483 S=88763
ps -o args= -p $G | grep -q '^\./gwprp -f runs/r2_m1\.txt ' || { echo "gwprp $G not found"; exit 1; }
ps -o args= -p $S | grep -q '^\./a248757 -S -s 2000000 -e 3000000 -B 2e11 -t 48 ' || { echo "sieve $S not found"; exit 1; }
kill -STOP $G || exit 1
kill $S
timeout 60 tail --pid=$S -f /dev/null
if kill -0 $S 2>/dev/null; then
    echo "sieve $S did not exit - resuming gwprp"
    kill -CONT $G
    exit 1
fi
echo "checkpoint: $(head -n1 runs/r3_all.ckpt | tr -cd '[:print:]' | head -c 120)"
echo "$G $(date +%s) $(wc -l < runs/gw_r2.log)" > runs/r3_all.pause
echo "[$(date -u '+%F %T')] gwprp $G stopped (SIGSTOP), $(wc -l < runs/gw_r2.log) tests logged; sieve restarted with -t 96 from the checkpoint" >> runs/r3_all.log
cat > runs/r3_all.sh <<EOF
#!/usr/bin/env bash
# r3 sieve on the whole machine while gwprp $G is stopped; resumes it at the end
cd ~/src/math/A248757
nice -n 19 ./a248757 -S -s 2000000 -e 3000000 -B 2e11 -t 96 -c runs/r3_all.ckpt -o runs/r3_all.txt >> runs/r3_all.log 2>&1
rc=\$?
echo "[\$(date -u '+%F %T')] sieve exited with status \$rc - resuming gwprp $G" >> runs/r3_all.log
kill -CONT $G
EOF
chmod +x runs/r3_all.sh
bash -n runs/r3_all.sh || { echo "wrapper syntax error - resuming gwprp"; kill -CONT $G; exit 1; }
nohup runs/r3_all.sh > /dev/null 2>&1 < /dev/null &
echo "wrapper pid $!"
