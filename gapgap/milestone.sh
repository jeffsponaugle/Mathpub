#!/bin/bash
# Freeze and check the record below a bound that the fleet has completed.
#
#   ./milestone.sh 4e16            (also 1e17: the tag of the files is the bound as typed)
#   OUT=dir ./milestone.sh 1e14 --no-collect      a trial that writes to dir and fetches nothing
#                                  (PI_EVERY=1e16 and PI_CACHE=file shorten or redirect a trial, and
#                                  STEP_FROM=8e16 makes it a step from that full milestone)
#
# Two kinds, the same checks.  A full milestone, at every multiple of 1e16 up to 1e17 and at every
# multiple of 5e16 above, freezes all unit lines below the bound in logs/verified-BOUND.log.  A step,
# at the other multiples of 1e16 above 1e17, keeps only the lines from the last full milestone F
# up to the bound, in logs/step-BOUND.log: the record below the bound is logs/verified-F.log
# followed by that file.  A full copy holds every line below its bound (3 GB at 1e18) and the disk
# has room for one every 5e16, not every 1e16; the steps keep the web pages within 1e16 of the
# front all the same (the user asked for that on 7 Dec 2026).  KIND below is verified or step.
#
# 1. collect.sh fetches the workers' logs and merges them into logs/all.log;
# 2. the unit lines below the bound (for a step: from F) go to logs/KIND-BOUND.log, one per unit,
#    in order (nothing is written if a unit is missing or a line says ok=0).  They stay verbatim
#    copies of the workers' lines: the OEIS refresh (oeis_refresh/) reads these files as well, and
#    would need them if the workers' own logs were ever trimmed;
# 3. `gilbreath report` on exactly the record below the bound -> logs/KIND-BOUND.report.txt,
#    with pi(x) against primecount at every multiple of 1e14 up to the bound 1e17 (about two
#    minutes of all cores at 3e16, 15 at 1e17) and at every multiple of 1e15 above;
# 4. audit_counts.py over everything in logs/all.log, the running blocks above the bound too
#    -> logs/KIND-BOUND.audit.txt, in pieces of 1e13 up to 1e17 and of 1e14 above.
#    primecount's values are kept in logs/pi_cache.txt, so only the points since the last audit
#    are computed (12 threads; 1,000 points per 1e16 took about ten minutes near 3e16, and the
#    100 points per 1e16 above 1e17 take longer the higher they are);
# 5. make_site.py builds the web pages in site/ again from the new record -> logs/site-BOUND.txt
#    (not in a trial with OUT=dir; a failure there is reported and does not undo the milestone;
#    NO_SITE=1 leaves this step out, for autopilot.sh, which builds the pages itself afterwards).
# Afterwards: ./plan_queues.py --deploy, start ./watch_frontier.py for the next bound, and add
# the milestone to README.md (the table at the top; a "Continued to" entry for a full milestone).
# While the audit runs: recompute the deepest GPU unit of the last 1e16 on the CPU path (step 2
# prints it: the deepest unit, and if that one came from a CPU path, the deepest GPU unit as well)
# and keep both lines as logs/gpu-validation/buckets/records-BOUND.gpu.log / .cpu.log (compare
# with gpu/compare_logs.py).  The Verification page says up to which bound that has been done,
# by looking for these files at every multiple of 1e16.
set -e
set -o pipefail
cd "$(dirname "$0")"
[ -e MOVED_TO_STUDIO.txt ] && { cat MOVED_TO_STUDIO.txt; exit 1; }
# primecount (the report and the audit call it) and brew (the source check of make_site.py runs make)
# are Homebrew's, and not on the PATH of a non-interactive ssh shell on the Studio, which runs this since 11 Dec 2026
[ -d /opt/homebrew/bin ] && PATH="/opt/homebrew/bin:$PATH"
TAG=${1:?usage: ./milestone.sh BOUND [--no-collect]}
OUT=${OUT:-logs}
mkdir -p "$OUT"
KB=$(python3 - "$TAG" <<'EOF'
import glob, os, sys
b = int(float(sys.argv[1]))
base = os.environ.get("STEP_FROM")
if base:
    if not (int(float(base)) < b and os.path.exists(f"logs/verified-{base}.audit.txt")):
        sys.exit(f"STEP_FROM={base}: no full milestone of that name below {sys.argv[1]}")
    print("step", base)
    sys.exit()
if b <= 10**17 or b % (5 * 10**16) == 0 or b % 10**16:
    print("verified -")
    sys.exit()
fulls = []
for p in glob.glob("logs/verified-*.log"):
    t = os.path.basename(p)[len("verified-"):-len(".log")]
    try:
        f = int(float(t))
    except ValueError:
        continue
    if f < b and os.path.exists(f"logs/verified-{t}.audit.txt"):
        fulls.append((f, t))
if not fulls:
    sys.exit(f"a step needs a full milestone below {sys.argv[1]} (logs/verified-F.log with its audit)")
print("step", max(fulls)[1])
EOF
)
KIND=${KB% *}; BASE=${KB#* }
REC="$OUT/$KIND-$TAG"
[ "$2" = "--no-collect" ] || ./collect.sh > "$OUT/collect-$TAG.txt" 2>&1 || { tail -n 5 "$OUT/collect-$TAG.txt"; exit 1; }
[ -f "$OUT/collect-$TAG.txt" ] && grep -m1 'unit records' "$OUT/collect-$TAG.txt"

python3 - "$TAG" "$OUT" "$KIND" "$BASE" <<'EOF'
import sys, time
tag, out, kind, base = sys.argv[1:5]
UNIT = 10**11
bound = int(float(tag))
assert bound % UNIT == 0
start = 0 if kind == 'verified' else int(float(base))
n0, n = start // UNIT, bound // UNIT
recs = {}
for line in open('logs/all.log'):
    if not line.startswith('U '):
        continue
    lo = int(line.split()[1].split('=')[1])
    if start <= lo < bound:
        recs.setdefault(lo, line)
missing = [i * UNIT for i in range(n0, n) if i * UNIT not in recs]
if missing:
    sys.exit(f"not complete below {tag}: {len(missing)} units missing, the first at {missing[0]}")
kv = {lo: dict(t.split('=', 1) for t in recs[lo].split()[1:] if '=' in t) for lo in recs}
bad = [lo for lo in recs if kv[lo].get('ok') != '1' or int(kv[lo]['hi']) != lo + UNIT]
if bad:
    sys.exit(f"{len(bad)} units below {tag} are not certified or not of the usual size, the first at {min(bad)}")
with open(f'{out}/{kind}-{tag}.log', 'w') as f:
    if kind == 'verified':
        f.write(f"# Gilbreath verification, all primes below {tag}: {n} units of 1e11, merged from the workers' logs on {time.strftime('%F')}\n")
    else:
        f.write(f"# Gilbreath verification, the units from {base} to {tag}: {n - n0} units of 1e11, merged from the workers' logs on {time.strftime('%F')}\n")
        f.write(f"# the record of all primes below {tag} is logs/verified-{base}.log followed by this file\n")
    f.write("# (where a unit was computed twice, the line that comes first in logs/all.log is kept)\n")
    for i in range(n0, n):
        f.write(recs[i * UNIT])
what = f"below {tag}" if kind == 'verified' else f"from {base} to {tag} (with logs/verified-{base}.log all {n} below {tag})"
print(f"frozen: {n - n0} units {what}, {sum(1 for lo in recs if kv[lo].get('via') == 'gpu')} via a GPU; "
      f"last one logged {time.strftime('%F %T', time.localtime(max(float(kv[lo]['t']) for lo in recs)))}")
def show(lo):
    d = kv[lo]
    return (f"G={int(d['lastbad']) + 1} near {d['lastbad_p']} (unit's largest gap {d['maxgap']} after {d['maxgap_p']}) "
            f"{d.get('via', 'cpu')}, unit {lo}")
for lo in sorted(recs, key=lambda lo: -int(kv[lo]['lastbad']))[:5]:
    print("  " + show(lo))
last = [lo for lo in recs if lo >= bound - 10**16]
deep = max(last, key=lambda lo: (int(kv[lo]['lastbad']), -lo))
print(f"deepest of the last 1e16: {show(deep)}")
if kv[deep].get('via') != 'gpu':        # then the CPU path checks the deepest GPU unit of that stretch instead
    gpu = [lo for lo in last if kv[lo].get('via') == 'gpu']
    if gpu:
        print(f"deepest GPU unit of the last 1e16: {show(max(gpu, key=lambda lo: (int(kv[lo]['lastbad']), -lo)))}")
EOF

BIN=./gilbreath-live; [ -x $BIN ] || BIN=./gilbreath
# The report asks primecount for pi(x) at every multiple of PI_EVERY from 0 (no cache): 1e14 up to the
# bound 1e17 (1,007 calls, 15 minutes), 1e15 beyond (1,000 calls at 1e18, roughly an hour).  The audit
# below compares every piece anyway.
[ -n "$PI_EVERY" ] || { PI_EVERY=1e14; python3 -c "import sys; sys.exit(float(sys.argv[1]) <= 1e17)" "$TAG" && PI_EVERY=1e15; }
if [ "$KIND" = verified ]; then
    $BIN report --log "$REC.log" --pi-every $PI_EVERY > "$REC.report.txt" 2>&1 || { echo "REPORT FAILED"; tail -n 5 "$REC.report.txt"; exit 1; }
else
    # the report reads one file in one pass: give it the full copy and the step one after the other
    cat "logs/verified-$BASE.log" "$REC.log" | $BIN report --log /dev/stdin --pi-every $PI_EVERY > "$REC.report.txt" 2>&1 \
        || { echo "REPORT FAILED"; tail -n 5 "$REC.report.txt"; exit 1; }
    sed -i '' "1s|^log /dev/stdin:|log logs/verified-$BASE.log + $REC.log:|" "$REC.report.txt"
fi
if grep -q -E 'MISMATCH|CONFLICT|WARNING' "$REC.report.txt"; then echo "REPORT HAS COMPLAINTS:"; grep -E 'MISMATCH|CONFLICT|WARNING' "$REC.report.txt" | head; exit 1; fi
sed -n '/^Summary/,$p' "$REC.report.txt"

if ./audit_counts.py logs/all.log --step 1e13 --coarse 1e17:1e14 --min-units 50 --jobs 3 --threads 4 --cache "${PI_CACHE:-logs/pi_cache.txt}" > "$REC.audit.txt" 2>&1; then
    tail -n 1 "$REC.audit.txt"
else
    echo "AUDIT FAILED:"; grep -v '^confirmed' "$REC.audit.txt" | head -n 20; exit 1
fi
head -n 1 "$REC.audit.txt"
if [ "$OUT" = logs ] && [ -x ./make_site.py ] && [ -z "$NO_SITE" ]; then
    if ./make_site.py > "$OUT/site-$TAG.txt" 2>&1; then tail -n 1 "$OUT/site-$TAG.txt"; else echo "SITE NOT BUILT:"; tail -n 3 "$OUT/site-$TAG.txt"; fi
fi
echo "next: records-$TAG.{gpu,cpu}.log (the deepest GPU unit of the last 1e16 against the CPU path); ./plan_queues.py --deploy; ./watch_frontier.py NEXT \"YYYY-MM-DD HH:MM\"; README.md"
