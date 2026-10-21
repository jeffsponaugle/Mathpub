#!/usr/bin/env python3
"""import_csums.py: recover P1 range sums from chunk-sum files and hand them to a running coordinator.

THEORY OF OPERATION
-------------------
A P1 job (range sum, record_min 0) writes every chunk's sum to cs_k.txt BEFORE it prints its result.
If the coordinator loses the connection to such a job (it was restarted, or the ssh client was
killed), the job still finishes and leaves a complete cs_k.txt behind. This script validates that file
(5000 contiguous chunks covering exactly range k), sums the chunks mod 10^18 into D_k, and merges
{k: {"D": D_k, "host": host}} into inject_d.json. The coordinator applies that file at its next
scheduling step: it takes D_k if the range has no sum yet, and cross-checks it if it does.
Run it on the coordinator host (the studio), in the coordinator's directory.

usage: import_csums.py <host> k [k ...]      host = a key of HOSTS (where the cs files are)
"""
import json, os, subprocess, sys

M18, BASE, U, CHUNK, STOP = 10**18, 10**13, 5 * 10**13, 10**10, 10**17    # must match coord.py
HERE = os.path.dirname(os.path.abspath(__file__))
INJECT = os.path.join(HERE, "inject_d.json")
# host name -> ssh target (None = this machine) and directory holding cs_k.txt
HOSTS = {"studio": (None, HERE), "m5pro": ("jbs@10.1.1.212", "A174862")}


def read_cs(host, k):
    """Contents of cs_k.txt on the given host."""
    target, d = HOSTS[host]
    if target is None:
        return open(os.path.join(d, f"cs_{k}.txt")).read()
    return subprocess.run(["ssh", target, f"cat {d}/cs_{k}.txt"], capture_output=True, text=True, check=True).stdout


def range_sum(txt, k):
    """D_k from a cs_k.txt text, or None unless the file is exactly range k's contiguous chunks,
    three fields per line, ending with a newline (a file cut off mid-write fails the last test)."""
    if not txt.endswith("\n"):
        return None
    try:
        rows = [tuple(map(int, l.split())) for l in txt.splitlines() if l.strip()]
    except ValueError:
        return None
    lo = BASE + k * U
    hi = min(lo + U, STOP)
    ok = (len(rows) == -(-(hi - lo) // CHUNK) and all(len(r) == 3 for r in rows) and rows[0][0] == lo
          and rows[-1][1] == hi and all(rows[i][1] == rows[i + 1][0] for i in range(len(rows) - 1)))
    return sum(r[2] for r in rows) % M18 if ok else None


def main():
    if len(sys.argv) < 3 or sys.argv[1] not in HOSTS:
        sys.exit(f"usage: import_csums.py <{'|'.join(HOSTS)}> k [k ...]")
    host = sys.argv[1]
    inj = json.load(open(INJECT)) if os.path.exists(INJECT) else {}
    for k in map(int, sys.argv[2:]):
        try:
            txt = read_cs(host, k)
        except Exception as e:
            print(f"k={k}: cannot read cs file ({e})")
            continue
        D = range_sum(txt, k)
        if D is None:
            print(f"k={k}: incomplete or invalid cs file")
            continue
        inj[str(k)] = {"D": D, "host": host}
        print(f"k={k}: D={D}")
    tmp = INJECT + ".tmp"
    json.dump(inj, open(tmp, "w"))
    os.replace(tmp, INJECT)


if __name__ == "__main__":
    main()
