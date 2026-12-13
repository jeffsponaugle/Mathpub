#!/bin/bash
# Prints "<U lines> <sha256 of the U lines> <sha256 of the U lines cut down>" for a gilbreath log.
# Cut down means only lo, hi and the fields in which two computations of a unit must agree, in a
# fixed order (loginfo.py's SAME): lastbad_p, secs, t and via may differ between computations.
#
#   uhash.sh FILE                          on this machine
#   ssh HOST bash -s -- FILE < uhash.sh    on another (FILE relative to the home folder there)
#
# It only reads.
f=$1
[ -f "$f" ] || { echo "missing $f"; exit 1; }
n=$(grep -c '^U ' "$f")
a=$(grep '^U ' "$f" | shasum -a 256 | cut -c1-64)
b=$(awk 'BEGIN { nk = split("lo hi primes first last maxgap maxgap_p lastbad ok psum sumD badD exc1 excD D kmax", K, " ") }
    /^U / {
        split("", v)
        for (i = 2; i <= NF; i++) { j = index($i, "="); if (j) v[substr($i, 1, j - 1)] = substr($i, j + 1) }
        s = "U"
        for (i = 1; i <= nk; i++) s = s " " K[i] "=" v[K[i]]
        print s
    }' "$f" | shasum -a 256 | cut -c1-64)
echo "$n $a $b"
