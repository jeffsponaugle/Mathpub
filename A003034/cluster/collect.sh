#!/bin/sh
# collect.sh -- run on the Mac: fetch the reports of all finished jobs from the three VMs
# into verify/results/, merge the 21-line levels that were searched in parts, test what
# was found for realizability, and print one summary.
#
# The ssh tunnel to the VMs needs a valid gcloud login (it expires 16 hours after
# `gcloud auth login`); the jobs on the VMs keep running without it.
#
#   cluster/collect.sh           fetch, then summary
#   cluster/collect.sh -local    summary of the reports already here (no ssh)
#
# Environment:  VMUSER   login name on the VMs (default Jeff.Sponaugle)
#               R        directory of the reports (default verify/results)
#
# Files written: $R/n21_T12_fast_merged.out, $R/n21_T12_lexmax_merged.out,
# $R/n21_T13_fast_merged.out, $R/n21_T13_lexmax_merged.out and $R/n21_T14_fast_merged.out
# -- the output of merge_parts.py in the format of an unpartitioned run.  A level with
# parts still missing is merged as far as it goes and marked PARTIAL in the second line.
# results/n21_T13_lexmax_iso.txt -- the types of the second run of level 13 matched
# against those of the first (verify/iso_check.py, with the bijection of the lines).
cd "$(dirname "$0")/.." || exit 1
R=${R:-verify/results}
U=${VMUSER:-Jeff.Sponaugle}

if [ "$1" != "-local" ]; then
    for h in 1 2 3; do
        H="$U@jeff-model${h}"
        if ! ssh -o BatchMode=yes -o ConnectTimeout=20 "$H" true 2>/dev/null; then
            echo "jeff-model$h: not reachable (gcloud auth login needed?)"
            continue
        fi
        # only finished jobs (.done marker); file names end in _vm<h>, so nothing collides
        ssh -o BatchMode=yes -o ConnectTimeout=20 "$H" '
            cd ~/src/math/A003034/verify/results || exit 1
            for d in *.done; do
                b=${d%.done}
                [ -f "$b.out" ] && echo "$b.out"
                [ -f "$b.err" ] && echo "$b.err"
            done > ../collect.lst
            tar cf - -T ../collect.lst
            rm -f ../collect.lst
        ' 2>/dev/null | tar xf - -C "$R"
        echo "jeff-model$h: $(ls "$R" | grep -c "_vm$h\.out\$") finished report(s) here"
    done
    echo
fi

# what the realizability tests say about a class list: realize.py, and independently of
# it certify.py (Pappus / Desargues certificates) with realize_check.py for the rest
tests() {
    python3 realize.py "$1" | grep -E "REALIZABLE|structure\(s\)" | cut -c1-150 | sed 's/^/    /'
    python3 certify.py "$1" | tail -1 | sed 's/^/    /'
    python3 realize_check.py "$1" | tail -1 | sed 's/^/    /'
}

echo "== single runs"
for f in "$R"/n*_T*_vm[123].out; do
    [ -f "$f" ] || continue
    case "$f" in *of[0-9]*_vm[123].out) continue ;; esac      # a part: merged below
    printf '%-26s %s\n' "$(basename "$f" .out)" "$(head -1 "$f")"
done

c=$R/n19_T12_fast_vm3.out
if [ -f "$c" ]; then
    echo
    echo "== positive control, 19 lines with at most 12 simple points"
    tests "$c"
fi

# merge <n> <T> <file name pattern of the parts> <number of parts> <mode: fast | lexmax>
merge() {
    m=$R/n$1_T$2_$5_merged.out
    echo
    echo "== $1 lines, at most $2 simple points, $5, in $4 parts"
    set -- "$R"/n$1_T$2_$3_vm[123].out
    if [ ! -f "$1" ]; then echo "    no finished part here yet"; return; fi
    python3 cluster/merge_parts.py -allow-missing "$@" > "$m.tmp" 2> "$m.msg"
    if [ ! -s "$m.tmp" ]; then                   # merge_parts.py refused: say why
        echo "    MERGE FAILED: $(cat "$m.msg")"
        rm -f "$m.tmp" "$m.msg"
        return
    fi
    mv "$m.tmp" "$m"; rm -f "$m.msg"
    head -2 "$m" | cut -c1-150 | sed 's/^/    /'
    tail -1 "$m" | cut -c1-70 | sed 's/^/    /'
    if grep -q "blocks:" "$m"; then tests "$m"; fi
}
merge 21 12 'fast.p*of40' 40 fast
merge 21 12 'lexmax.p*of16' 16 lexmax       # the same level with the other orbit representative
merge 21 13 'fast.s4p*of240' 240 fast
merge 21 13 'lexmax.s4p*of400' 400 lexmax   # level 13 again with the other orbit representative
merge 21 14 'fast.s4p*of2400' 2400 fast

# level 13: the two runs must give the same list of types
a=$R/n21_T13_lexmax_merged.out
b=$R/n21_T13_fast_merged.out
if [ -f "$a" ] && [ -f "$b" ]; then
    echo
    echo "== 21 lines, at most 13 simple points: second run (lexmax) against the first (fast)"
    python3 verify/iso_check.py "$a" "$b" > results/n21_T13_lexmax_iso.txt 2>&1
    echo "    types in the second run: $(grep -c '^A\[' results/n21_T13_lexmax_iso.txt), of them in the first run's list: $(grep -c '^   isomorphic to B' results/n21_T13_lexmax_iso.txt) (the first run has $(grep -c 'blocks:' "$b"))"
    if grep -q "^PARTIAL" "$a"; then
        echo "    the second run is not complete yet"
        # say so in the file too: its last line compares the lists as they are now
        echo "NOT FINAL: the second run was not complete when this comparison was made ($(grep "^PARTIAL" "$a" | cut -d'(' -f1 | sed 's/^PARTIAL: //; s/ *$//'))" >> results/n21_T13_lexmax_iso.txt
    else
        echo "    $(tail -1 results/n21_T13_lexmax_iso.txt)"
    fi
fi

# a finished job whose program did not end with exit status 0
for e in "$R"/*_vm[123].err; do
    [ -f "$e" ] || continue
    if grep -q "^exit [^0]" "$e"; then echo; echo "FAILED: $e: $(grep "^exit " "$e")"; fi
done
exit 0
