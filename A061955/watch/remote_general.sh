cd ~/src/math/A061955 || exit 1
echo "BUSY $(ps -o args= -u jbs | grep -cE '^sh work[.]sh|conca[t] search')"
ls runs/*/done_* 2>/dev/null | grep -vE 'A0(61955|29519|29495|61931)/' | sed -n 's#runs/\(A[0-9]*\)/done_\([0-9]\{12\}\)_\([0-9]*\)$#DONE \1 \2 \3#p'
pgrep -x brute2 > /dev/null || { ps -o stat= -C concat | grep -q T && echo PAUSED; }
