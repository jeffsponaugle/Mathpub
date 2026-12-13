#!/bin/bash
# Settle open n of A076495 with Max Alekseyev's tool: for each n:k, search every x up to the bound
# B(n) = 2^k * (2^(k+1) - 1 - n), inclusive (2^(k+1) - 1 - n prime, so sigma(B) = 2B + n).  The
# least solution found is a(n); it is B(n) itself if nothing smaller turns up.
#   usage: setsid -f nohup ~/maxale/settle.sh n:k [n:k ...] > /dev/null 2>&1 < /dev/null
# Log ~/maxale/slices.log ("settle finished (...)" at the end); outputs ~/maxale/out/settle_n.txt.
set -u
for nk in "$@"; do
  n=${nk%:*}; k=${nk#*:}
  B=$(python3 -c "print(2**$k * (2**($k + 1) - 1 - $n))")
  ~/maxale/slices.sh settle_$n $n $B
done
echo "$(date '+%F %T') settle finished ($*)" >> ~/maxale/slices.log
