#!/bin/bash
# Settle the five open n <= 10^4 whose 2^k*p bound is below 2.4*10^21 (no x <= 2*10^20 from our
# own search): search every x up to the bound B(n) = 2^k * (2^(k+1) - 1 - n), inclusive, so the
# least solution found is a(n) (B(n) itself if nothing smaller turns up).
#   usage: setsid -f nohup ~/maxale/settle5.sh > /dev/null 2>&1 < /dev/null
set -u
for nk in 5826:34 6546:34 4258:35 5722:35 7018:35; do
  n=${nk%:*}; k=${nk#*:}
  B=$(python3 -c "print(2**$k * (2**($k + 1) - 1 - $n))")
  ~/maxale/slices.sh settle_$n $n $B
done
echo "$(date '+%F %T') settle5 finished" >> ~/maxale/slices.log
