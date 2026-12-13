#!/bin/bash
# Runs on the user's working Mac.  Tells the Sparks which Mac blocks are complete, so that they
# do not redo them (see chain.sh).  A block counts as complete when its log holds every unit.
cd "$(dirname "$0")"
SPARKS="jbs@10.1.30.36 jbs@10.1.30.37 jbs@10.1.30.38 jbs@10.1.30.39"
flag() { for t in $SPARKS; do ssh -o BatchMode=yes -o ConnectTimeout=8 "$t" "touch ~/gapgap/run/$1"; done; }
count() { awk -v lo="$2" -v hi="$3" '/^U /{for(i=1;i<=NF;i++) if($i ~ /^lo=/){v=substr($i,4)+0; if(v>=lo && v<hi) n++}} END{print n+0}' "$1" 2>/dev/null || echo 0; }
A=0; B=0; C=0
while [ $A -eq 0 ] || [ $B -eq 0 ] || [ $C -eq 0 ]; do
    if [ $A -eq 0 ] && [ "$(count mac.log 1e16 1.089e16)" -ge 8900 ]; then flag skip_macblock; A=1; fi
    if [ $B -eq 0 ]; then
        n=$(ssh -o BatchMode=yes -o ConnectTimeout=8 jbs@10.1.1.212 "cat ~/gapgap/run/m5.log" 2>/dev/null | count /dev/stdin 1.15e16 1.261e16)
        [ "${n:-0}" -ge 11100 ] && { flag skip_m5block; B=1; }
    fi
    if [ $C -eq 0 ]; then
        n=$(ssh -o BatchMode=yes -o ConnectTimeout=8 jeffsponauglejbs@10.1.10.6 "cat ~/gapgap/run/studio.log" 2>/dev/null | count /dev/stdin 1.32e16 1.433e16)
        [ "${n:-0}" -ge 11300 ] && { flag skip_studioblock; C=1; }
    fi
    sleep 240
done
