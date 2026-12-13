#!/usr/bin/env python3
"""newterms.py -- list the new terms found by the current searches (everything above 10^11).

    ./newterms.py                 all sequences
    ./newterms.py A029520 ...     only these sequences
    ./newterms.py --since DATE    only terms first seen on/after DATE (YYYY-MM-DD)

Pulls the hit lists from the machines doing the runs above 10^11 (math1, mathi, math2, math3), records
each new term once in results/new_terms.tsv (sequence, value, machine, first seen), and
prints them with:
  index     a(k) when every n below the term has been searched (from bfiles/), else
            "pending" (the range below is still being searched)
  verified  "yes" once brute2 -v (direct evaluation from the definition) gave residue 0
            (results/verified.json, filled in by ./collect.py --verify), else "not yet"
"""
import datetime, json, os, re, subprocess, sys

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCES = [("math1", "jbs@10.1.30.2"), ("mathi", "jbs@10.1.30.28"), ("math2", "jbs@math2.local"),
           ("math3", "jbs@math3.local")]
LOCAL = {"jbs@math2.local", "jbs@math3.local"}   # .local names: resolved by watch/resolve.sh (mDNS, or the
                                                  # last address seen), connected by IP with the name's host key


def dest(target):
    """ssh arguments for target; for the .local machines, their current IP plus the name's host key."""
    if target in LOCAL:
        alias = target.split("@", 1)[1]
        ip = subprocess.run(["sh", os.path.join(HERE, "watch", "resolve.sh"), alias],
                            capture_output=True, text=True).stdout.strip()
        if ip: return ["-o", f"HostKeyAlias={alias}", f"jbs@{ip}"]
    return [target]
FLOOR = 10 ** 11                      # everything below was searched completely by Oct 4
LEDGER = os.path.join(HERE, "results", "new_terms.tsv")
FAMS = [(29495, "Rk"), (29519, "Ld"), (61931, "Rd"), (61955, "Lk")]
REMOTE = r'''cd ~/src/math/A061955 2>/dev/null || exit 0
for f in runs/A[0-9]*/hits_A*.txt; do
  [ -f "$f" ] || continue
  a=$(basename "$f" .txt); a=${a#hits_}
  grep -v '^#' "$f" | sed "s/^/$a /"
done
exit 0
'''


def family(a):
    for first, tag in FAMS:
        if first <= a < first + 24: return f"{tag}:{a - first + 2}"
    return "?"


def bfile(key):
    """(terms, bound) from our b-file: every term below bound, in order."""
    path = os.path.join(HERE, "bfiles", f"b{key[1:]}.txt")
    if not os.path.exists(path): return [], 0
    text = open(path).read()
    m = re.search(r"all terms below (\S+?)\.", text)
    bound = 0
    if m:
        x = m.group(1)
        mm = re.fullmatch(r"(?:(\d+)\*)?(10|2)\^(\d+)", x)       # 2*10^11, 10^12, 2^37, ...
        bound = int(mm.group(1) or 1) * int(mm.group(2)) ** int(mm.group(3)) if mm else int(x)
    return [int(l.split()[1]) for l in text.splitlines() if l.strip() and not l.startswith("#")], bound


def main():
    args = sys.argv[1:]
    since = None
    if "--since" in args:
        i = args.index("--since"); since = args[i + 1]; del args[i:i + 2]
    only = {a.upper() for a in args}
    os.makedirs(os.path.dirname(LEDGER), exist_ok=True)
    ledger = {}
    if os.path.exists(LEDGER):
        for line in open(LEDGER):
            if line.startswith("#") or not line.strip(): continue
            a, n, machine, seen = line.rstrip("\n").split("\t")
            ledger[(a, int(n))] = (machine, seen)
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    reached = []
    for machine, host in SOURCES:
        r = subprocess.run(["ssh", "-o", "BatchMode=yes", "-o", "ConnectTimeout=10", *dest(host), "sh", "-s"],
                           input=REMOTE, capture_output=True, text=True)
        if r.returncode != 0:
            print(f"(warning: {machine} unreachable; showing what was recorded before)", file=sys.stderr)
            continue
        reached.append(machine)
        for line in r.stdout.split("\n"):
            parts = line.split()
            if len(parts) != 2 or not parts[1].isdigit(): continue
            a, n = parts[0], int(parts[1])
            if n >= FLOOR and (a, n) not in ledger:
                ledger[(a, n)] = (machine, now)
    with open(LEDGER, "w") as fh:
        fh.write("# sequence\tterm\tmachine\tfirst seen (local time); written by newterms.py\n")
        for (a, n), (machine, seen) in sorted(ledger.items()):
            fh.write(f"{a}\t{n}\t{machine}\t{seen}\n")
    vpath = os.path.join(HERE, "results", "verified.json")
    verified = json.load(open(vpath)) if os.path.exists(vpath) else {}
    rows = [(a, n, m, s) for (a, n), (m, s) in sorted(ledger.items())
            if (not only or a in only) and (not since or s >= since)]
    if not rows:
        print("No new terms above 10^11" + (" for " + ", ".join(sorted(only)) if only else "") + " yet.")
        return
    print(f"New terms above 10^11 ({len(rows)}; machines checked now: {', '.join(reached) or 'none'})\n")
    print(f"{'sequence':9} {'base':6} {'index':8} {'term':>15}  {'verified':9} {'found by':8} first seen")
    for a, n, m, s in rows:
        terms, bound = bfile(a)
        idx = f"a({terms.index(n) + 1})" if n < bound and n in terms else "pending"
        ok = verified.get(a, {}).get(str(n))
        ver = "yes" if ok == 0 else "FAILED" if ok is not None else "not yet"
        print(f"{a:9} {family(int(a[1:])):6} {idx:8} {n:>15}  {ver:9} {m:8} {s}")
    seqs = sorted({a for a, *_ in rows})
    print(f"\n{len(rows)} terms in {len(seqs)} sequences; "
          f"{sum(1 for a, n, *_ in rows if verified.get(a, {}).get(str(n)) == 0)} verified by brute force.")


if __name__ == "__main__":
    main()
