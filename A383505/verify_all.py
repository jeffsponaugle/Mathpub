#!/usr/bin/env python3
"""
verify_all.py -- independent verification of search results
============================================================

Takes the output of `a383505 search ...` and re-checks every value it found
with methods that share no code with the search:

  1. Minimality, bottom-up: bottomup.carry_free_below(n, j) lists every
     carry-free j' < j (a completely different enumeration).  Their number
     must equal the search's leaf count minus one (the search reaches exactly
     the carry-free j' <= j, the last one being the solution).
  2. Correctness, PARI/GP: verify.gp (Granville's theorem, an independent
     formula and implementation) must confirm that k is a solution and that
     none of the carry-free j' < j gives a solution.
  3. Small cases, PARI/GP brute force: for k <= max_k_for_brute, every k' < k
     is tested directly, without using the reduction k == -1 (mod n).

Usage
-----
    python3 verify_all.py search_output.txt [max_j_for_bottomup] [max_k_for_brute]

    max_j_for_bottomup  skip step 1 for values with j above this (default
                        2^40; accepts e.g. 1e12)
    max_k_for_brute     do step 3 only for k up to this (default 20000)

Input format (one line per n, as printed by the C search mode):
    "n k j=J nodes=X leaves=Y"     found value      (checked)
    "n ? ..."                      no value found   (ignored)
    "1 0 j=- nodes=0"              n = 1            (checked by GP only)

Output
------
GP's report ("GP failures: 0" when everything is confirmed), any count
mismatches, and a summary line listing the n skipped by step 1.

Failure modes
-------------
* Requires PARI/GP (`gp`) on the PATH; otherwise FileNotFoundError.
* Lines that do not follow the format above are skipped silently if their
  second field is '?', and raise ValueError otherwise.
* Step 1 for large j is slow (see bottomup.py), hence the threshold.
"""
import os
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from bottomup import carry_free_below  # noqa: E402


def parse(path):
    """
    Read a search output file.

    Input:   path of a file in the format described in the module docstring
    Returns: dict n -> (k, j, leaves) for every line with a found value
             (j is None for n = 1, where the file says "j=-").
    """
    found = {}
    for line in open(path):
        t = line.split()
        if len(t) < 2 or t[1] == '?':
            continue
        n, k = int(t[0]), int(t[1])
        kv = dict(x.split('=') for x in t[2:] if '=' in x)
        j = int(kv['j']) if kv.get('j', '-') != '-' else None
        found[n] = (k, j, int(kv.get('leaves', 0)))
    return found


def main(argv):
    """Run steps 1-3 for every found value; print the reports (exit status 0)."""
    if len(argv) < 2:
        print("usage: verify_all.py search_output.txt [max_j_for_bottomup] [max_k_for_brute]",
              file=sys.stderr)
        return 1
    path = argv[1]
    max_j = int(float(argv[2])) if len(argv) > 2 else 2 ** 40
    max_brute = int(float(argv[3])) if len(argv) > 3 else 20000
    found = parse(path)
    # Build one GP script with all checks; each failed check increments `bad`.
    gp_lines = ['read("%s/verify.gp");' % HERE, 'bad = 0;']
    skipped, count_bad = [], []
    t0 = time.time()
    for n in sorted(found):
        k, j, leaves = found[n]
        if n == 1:
            gp_lines.append('if (!isok(1, 0), bad++; print("FAIL isok n=1"));')
            continue
        if j * n - 1 != k:
            print("inconsistent j for n =", n)
            count_bad.append(n)
        gp_lines.append('if (!isok(%d, %d), bad++; print("FAIL isok n=%d"));' % (n, k, n))
        if j <= max_j:
            below = carry_free_below(n, j)                       # step 1
            if len(below) != leaves - 1:
                count_bad.append(n)
                print("COUNT MISMATCH n=%d: bottom-up %d vs top-down leaves-1 %d" % (n, len(below), leaves - 1))
            if below:                                            # step 2 for the smaller candidates
                gp_lines.append('foreach([%s], jj, if (isok(%d, jj * %d - 1), bad++; print("FAIL smaller n=%d j=", jj)));'
                                % (','.join(map(str, below)), n, n, n))
        else:
            skipped.append(n)
        if k <= max_brute:                                       # step 3
            gp_lines.append('if (brute(%d, %d) != %d, bad++; print("FAIL brute n=%d"));' % (n, k + 1, k, n))
    gp_lines.append('print("GP failures: ", bad);')
    with tempfile.NamedTemporaryFile('w', suffix='.gp', delete=False) as f:
        f.write('\n'.join(gp_lines) + '\n')
        gpfile = f.name
    t1 = time.time()
    out = subprocess.run(['gp', '-q', '-s', '1G', gpfile], stdin=subprocess.DEVNULL,
                         capture_output=True, text=True).stdout
    os.unlink(gpfile)
    print(out.strip())
    print("checked %d values (bottom-up %.0fs, gp %.0fs); bottom-up skipped (j > %d): %s; count mismatches: %s"
          % (len(found), t1 - t0, time.time() - t1, max_j, skipped, count_bad))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
