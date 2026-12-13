#!/bin/bash
# Stages of an OEIS refresh for a bound TO (default 1e18).  Everything is staged under work/ first;
# only `final` writes ../oeis_out/ and ../submissions.md.  Before the first stage: read the entries
# at https://oeis.org/A<number> and their pending edits at https://oeis.org/draft/A<number>, and bring
# AT_OEIS, OEIS_A393110_DATA and CLAIMED_A393110 in ../make_submissions.py up to date.
#
#   ./refresh.sh fetch         copy the worker logs to work/logs (read-only on the workers), then sources
#   ./refresh.sh sources       does the run collect a log that WORKERS here lacks?  (asks CANON)
#   ./refresh.sh info          merge + check all logs, write work/<RUN>/below.log and sample.txt
#   ./refresh.sh canon         below.log against the run's frozen logs/verified-<TO>.log on CANON, and the
#                              run's report and audit of that file: when they agree, `report` is not needed
#   ./refresh.sh report        the verifier's own report, pi(x) by primecount every PIEVERY (default 1e14)
#   ./refresh.sh tables        ../oeis into work/<RUN>/out (rescans the new record units, THREADS=4)
#   ./refresh.sh md            make_submissions + check_submissions on work/<RUN>/out
#   ./refresh.sh recheck [N]   recompute the sample of GPU units with the CPU path, N at a time (default 3)
#   ./refresh.sh local [K]     PARI: the rows from K on (default: those ../oeis_out lacks), recomputed around their gaps
#   ./refresh.sh backup        copy ../oeis_out, ../submissions.md and the generator to work/backup_<time>
#   ./refresh.sh final         backup, then the same tables and md for real, then the check
#
#   TO=1.5e16 RUN=dry ./refresh.sh info       a dry run on a shorter prefix
#   SAMPLE_FROM=1e17                          GPU units below this are not sampled again (default 1e17)
#
# Since 2026-12-11 the run is coordinated on the Mac Studio (CANON, its repo CDIR there): that repo's
# logs/ gets the frozen verified-<bound>.log (every 5e16, with .report.txt and .audit.txt) and
# step-<bound>.log; the copy of the repo in .. stopped at 2.4e17.  This script only reads there.
# watch.sh (beside this file) is what waits for the run to reach the bound.
S=$(cd "$(dirname "$0")" && pwd)
R=$(dirname "$S")
TO=${TO:-1e18}
W=$S/work/${RUN:-run_$TO}
L=$S/work/logs
CANON=${CANON:-jeffsponauglejbs@10.1.10.6}
CDIR=${CDIR:-gapgap/coord}
SSH=(ssh -o BatchMode=yes -o ConnectTimeout=15)
WORKERS=("atom1 jbs@10.1.30.36" "atom2 jbs@10.1.30.37" "atom3 jbs@10.1.30.38" "atom4 jbs@10.1.30.39" "mathx-a jbs@10.1.30.41" "mathx-b jbs@10.1.30.41" "m5 jbs@10.1.1.212" "studio jeffsponauglejbs@10.1.10.6")
mkdir -p "$W" "$L"
cd "$R" || exit 1
stage=$1
case "$stage" in
fetch)
    rc=0
    for e in "${WORKERS[@]}"; do
        read -r name host <<< "$e"
        scp -q -C -o BatchMode=yes -o ConnectTimeout=15 "$host:gapgap/run/$name.log" "$L/$name.log.tmp" && mv "$L/$name.log.tmp" "$L/$name.log" || { echo "FAILED to copy $name.log from $host"; rc=1; }
    done
    ls -la "$L"
    bash "$S/refresh.sh" sources || rc=1
    exit $rc ;;
sources)
    # anything the run collects that this script does not know?  (the run's collect.sh and logs/ on CANON)
    got=$("${SSH[@]}" "$CANON" "grep -m1 '^HOSTS=' $CDIR/collect.sh && cd $CDIR/logs && ls -1 | grep '[.]log\$'")
    echo "$got" | grep -q '^HOSTS=' || { echo "NOTE: cannot read $CDIR/collect.sh and $CDIR/logs on $CANON"; exit 1; }
    rc=0
    for n in $(echo "$got" | grep -m1 '^HOSTS=' | grep -oE '"[A-Za-z0-9_-]+ ' | tr -d '" '); do
        case " ${WORKERS[*]} " in *" $n "*) ;; *) echo "NOTE: the run's collect.sh also fetches $n.log; it is not in WORKERS here"; rc=1 ;; esac
    done
    for f in $(echo "$got" | grep '[.]log$'); do
        b=$(basename "$f" .log)
        case "$b" in all|verified-*|step-*) continue ;; esac     # the run's merged copies
        case " ${WORKERS[*]} " in *" $b "*) ;; *) echo "NOTE: $CANON:$CDIR/logs/$f is not a copy of a known worker log"; rc=1 ;; esac
    done
    [ $rc = 0 ] && echo "sources: the run collects the logs of WORKERS and no others ($CANON:$CDIR)"
    exit $rc ;;
canon)
    # The run's verified-<TO>.log holds the U lines of [0, TO), and its report and audit are about them.  Where a
    # unit was computed twice, the run keeps the line that comes first in its logs/all.log and loginfo.py the CPU
    # line, so the files may hold different computations of a unit: uhash.sh also compares them without the
    # fields in which two computations may differ (lastbad_p, secs, t, via).
    f=$CDIR/logs/verified-$TO
    "${SSH[@]}" "$CANON" bash -s -- "$f.log" < "$S/uhash.sh" > "$W/canon_run.txt" 2>&1 &
    bash "$S/uhash.sh" "$W/below.log" > "$W/canon_mine.txt" 2>&1
    wait
    read -r n1 a1 b1 < "$W/canon_mine.txt"; read -r n2 a2 b2 < "$W/canon_run.txt"
    echo "below.log:                $(cat "$W/canon_mine.txt")"
    echo "the run's verified-$TO.log: $(cat "$W/canon_run.txt")"
    case "$n1$n2" in *[!0-9]*|"") echo "=> cannot compare (has the run frozen verified-$TO.log yet?)"; exit 1 ;; esac
    rc=0
    if [ "$n1 $a1" = "$n2 $a2" ]; then
        echo "=> the same $n1 U lines: the run's report and audit below are about below.log; the stage report is not needed"
    elif [ "$n1 $b1" = "$n2 $b2" ]; then
        echo "=> the same $n1 units with the same results; some are other computations of the unit (lastbad_p, time or path differ),"
        echo "   so the run's report and audit below hold for below.log (only a 'near' place of a record may differ)"
    else
        echo "=> DIFFERENT: run the stage report, or copy $CANON:$f.log here and compare it unit by unit"; rc=1
    fi
    echo "--- the run's report, $f.report.txt:"
    "${SSH[@]}" "$CANON" "sed -n '/^Summary/,\$p' $f.report.txt; echo '--- the audit of the GPU units, $f.audit.txt:'; tail -n 1 $f.audit.txt; test -s $f.audit.txt || echo '(the audit file is empty)'" || rc=1
    exit $rc ;;
info)
    files=(gilbreath.log)
    for f in mac*.log; do [ -f "$f" ] && files+=("$f"); done
    python3 "$S/loginfo.py" "$W" --to "$TO" --sample-from "${SAMPLE_FROM:-1e17}" "${files[@]}" "$L"/*.log ;;
report)
    ./gilbreath report --log "$W/below.log" --pi-every "${PIEVERY:-1e14}" > "$W/report.txt" 2>&1; echo "exit=$?"
    grep -E 'new max|Summary' -A 12 "$W/report.txt" | tail -40 ;;
tables)
    mkdir -p "$W/out"
    ./oeis --log "$W/below.log" --to "$TO" --out "$W/out" --cache oeis_out/rescan_cache.txt --threads "${THREADS:-4}" 2>&1 | tee "$W/oeis.txt"
    echo "exit=${PIPESTATUS[0]}"; cat "$W/out/summary.txt" ;;
md)
    ./make_submissions.py --recompute --out "$W/out" --md "$W/sub.md" && ./check_submissions.py --md "$W/sub.md" --out "$W/out" | grep -v '^ok' ;;
recheck)
    P=${2:-3}
    mkdir -p "$W/recheck"
    awk '{print $1, $2}' "$W/sample.txt" | while read -r lo hi; do [ -s "$W/recheck/unit_$lo.txt" ] && grep -q 'integers/s' "$W/recheck/unit_$lo.txt" || echo "$lo $hi"; done > "$W/recheck/todo.txt"
    echo "$(grep -c . "$W/recheck/todo.txt") units to recompute, $P at a time"
    xargs -P "$P" -L 1 sh -c './gilbreath unit "$0" "$1" > '"$W"'/recheck/unit_"$0".txt 2>&1' < "$W/recheck/todo.txt"
    python3 "$S/compare_units.py" "$W/recheck" "$W/below.log" ;;
local)
    # rows.txt: k  A000232(k)  m  g  p  i  (for row k: the largest gap g behind its first term > 2, the prime p
    # before that gap, the index i of p).  Rows from FIRST on are recomputed in a window of primes around p.
    LAST=$(tail -1 "$W/out/rows.txt" | awk '{print $1}')
    FIRST=${2:-$(( $(grep -c . oeis_out/b000232.txt) + 1 ))}
    [ "$FIRST" -le "$LAST" ] || FIRST=$(awk -v p="$(tail -1 "$W/out/rows.txt" | awk '{print $5}')" '$5==p{print $1; exit}' "$W/out/rows.txt")
    awk -v f="$FIRST" '$1>=f { if ($5!=p) { if (p!="") print k0, k1, g, p, i; k0=$1; p=$5; g=$4; i=$6 } k1=$1 } END { if (p!="") print k0, k1, g, p, i }' "$W/out/rows.txt" > "$W/local_groups.txt"
    bad=0
    while read -r K0 K1 G P I; do
        EXTRA=0; [ "$K1" = "$LAST" ] && EXTRA=14      # beyond the last row there must be no term > 2
        cat > "$W/local_$K0.gp" <<GP
p0 = $P; i0 = $I; L = 3500; R = $K1 + 400;
v = vector(L+R+1); v[L+1] = p0;
q = p0; forstep(j = L, 1, -1, q = precprime(q-1); v[j] = q);
q = p0; for(j = L+2, L+R+1, q = nextprime(q+1); v[j] = q);
print("gap ", v[L+2]-v[L+1]);
d = v;
for(k = 1, $K1 + $EXTRA, d = abs(d[2..#d] - d[1..#d-1]); if(k >= $K0, f = 0; for(c = 1, #d, if(d[c] > 2, f = c; break)); print(k, " ", if(f, i0 - L - 1 + f, 0))));
quit
GP
        gp -q -f -s 512000000 "$W/local_$K0.gp" > "$W/local_$K0.out" 2>&1
        [ "$(head -1 "$W/local_$K0.out")" = "gap $G" ] || { echo "rows $K0..$K1: PARI says '$(head -1 "$W/local_$K0.out")', rows.txt says gap $G after $P  DIFFERENT"; bad=1; }
        res=$(awk 'NR>1' "$W/local_$K0.out" | while read -r k c; do
            b=$(awk -v k="$k" '$1==k{print $2}' "$W/out/b036277.txt")
            if [ -n "$b" ]; then [ "$b" = "$c" ] && echo "equal to the b-file" || echo "DIFFERENT in row $k (PARI $c, b-file $b)"
            else [ "$c" = "0" ] && echo "beyond the last row without a term > 2" || echo "DIFFERENT: a term > 2 at $c in row $k, beyond the last row"; fi
        done | sort | uniq -c | sed 's/^ *//' | paste -sd ';' - | sed 's/;/; /g')
        echo "rows $K0..$K1 (gap $G after $P = prime($I)): $res"
        case "$res" in *DIFFERENT*) bad=1 ;; esac
    done < "$W/local_groups.txt"
    [ -s "$W/local_groups.txt" ] && [ $bad = 0 ] && echo "$(grep -c . "$W/local_groups.txt") gaps: all rows from $FIRST to $LAST agree with b036277" || { echo "PROBLEMS in the local recomputation"; exit 1; } ;;
backup|final)
    d=$S/work/backup_$(date +%Y%m%d_%H%M%S)
    mkdir -p "$d" && cp -R oeis_out "$d/" && cp submissions.md make_submissions.py check_submissions.py oeis.cpp "$d/" || { echo "backup FAILED"; exit 1; }
    echo "backup in $d"
    [ "$stage" = backup ] && exit 0
    ./oeis --log "$W/below.log" --to "$TO" --out oeis_out --threads "${THREADS:-4}" | grep -v '^  unit' && ./make_submissions.py --recompute && ./check_submissions.py | tail -3 ;;
*)
    awk 'NR > 1 && /^#/ { print; next } NR > 1 { exit }' "$S/refresh.sh" ;;
esac
