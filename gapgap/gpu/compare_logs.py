#!/usr/bin/env python3
"""Compare the unit lines of two or more gilbreath logs, unit by unit.

    gpu/compare_logs.py TEST.log REFERENCE.log [MORE_REFERENCE.log ...]

Every unit of the first log must also be in one of the others (several reference logs are
simply merged).  Compared are all results of a unit: primes, first, last, maxgap, maxgap_p,
lastbad, ok, psum, sumD, badD, exc1, excD, D and kmax.  lastbad_p is the one field that may differ:
the CPU path reports a prime at the start of a batch shortly before the column in question, the
GPU path the column's own prime.  Exit status 0 only if every unit of the first log was found
and identical.
"""
import sys

FIELDS = ["hi", "primes", "first", "last", "maxgap", "maxgap_p", "lastbad", "ok", "psum", "sumD", "badD",
          "exc1", "excD", "D", "kmax"]


def read(path):
    units = {}
    for line in open(path):
        if not line.startswith("U "):
            continue
        kv = dict(tok.split("=", 1) for tok in line.split()[1:] if "=" in tok)
        units.setdefault(int(kv["lo"]), []).append(kv)
    return units


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    test = read(sys.argv[1])
    ref = {}
    for p in sys.argv[2:]:
        for lo, lines in read(p).items():
            ref.setdefault(lo, []).extend(lines)
    same = missing = different = 0
    viagpu = sum(1 for lines in test.values() for kv in lines if kv.get("via") == "gpu")
    primes = 0
    dp = []
    for lo in sorted(test):
        for kv in test[lo]:
            if lo not in ref:
                missing += 1
                continue
            ok = False
            for r in ref[lo]:
                if all(kv.get(f) == r.get(f) for f in FIELDS):
                    ok = True
                    dp.append(int(kv["lastbad_p"]) - int(r["lastbad_p"]))
                    break
            if ok:
                same += 1
                primes += int(kv["primes"])
            else:
                different += 1
                r = ref[lo][0]
                bad = [f for f in FIELDS if kv.get(f) != r.get(f)]
                print(f"DIFFERENT unit lo={lo}: " + ", ".join(f"{f}: {kv.get(f)} vs {r.get(f)}" for f in bad))
    n = same + missing + different
    lo, hi = min(test), max(int(kv["hi"]) for lines in test.values() for kv in lines)
    print(f"{sys.argv[1]}: {n} unit{'s' if n != 1 else ''} in [{lo}, {hi}), {viagpu} of them via the GPU path")
    print(f"  identical in all of {', '.join(FIELDS[1:])}: {same}")
    print(f"  different: {different}   not in the reference logs: {missing}")
    if dp:
        print(f"  primes in the identical units: {primes}")
        print(f"  lastbad_p (GPU path: the column's prime, CPU path: a prime shortly before it): this log minus the "
              f"reference between {min(dp)} and {max(dp)}, equal in {sum(1 for d in dp if d == 0)}")
    sys.exit(0 if different == 0 and missing == 0 and same > 0 else 1)


if __name__ == "__main__":
    main()
