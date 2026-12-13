#!/bin/bash
# Prints the indices (lo / 1e11) of the certified units with LO <= index < HI that the given
# gilbreath logs hold, as sorted ranges "a b" (the indices a..b-1, each once), then one line
# "END <ranges> <E lines> <indices>".
#
#   units.sh LO HI FILE...                        on this machine
#   ssh HOST bash -s -- LO HI < units.sh          on a worker: every *.log of ~/gapgap/run
#
# It only reads.
lo=$1; hi=$2; shift 2
if [ $# -eq 0 ]; then
    cd ~/gapgap/run 2>/dev/null || { echo "END norun"; exit 0; }
    set -- *.log
fi
[ -e "$1" ] || { echo "END nologs"; exit 0; }
cat "$@" 2>/dev/null | awk -v a="$lo" -v b="$hi" '
    /^E / { e++; next }
    /^U lo=/ && / ok=1 / {
        s = $2; n = length(s)
        if (n > 14 && substr(s, n - 10) == "00000000000") {
            i = substr(s, 4, n - 14) + 0
            if (i >= a && i < b) print i
        }
    }
    END { print -1, e + 0 }' | sort -n -u | awk '
    $1 == -1 { e = $2; next }
    {
        c++
        if (have && $1 == end) { end++; next }
        if (have) { print start, end; r++ }
        start = $1; end = $1 + 1; have = 1
    }
    END {
        if (have) { print start, end; r++ }
        print "END", r + 0, e + 0, c + 0
    }'
