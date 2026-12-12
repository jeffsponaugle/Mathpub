#!/usr/bin/env python3
"""Random bottom rows for A401435: transfer matrix against brute force.

For a board too large for a full brute force, fix the bottom row (mostly tall
rectangles, so that few tilings remain) and count the tilings with that row
twice: with the transfer matrix (a401435 -B ROW n) and by brute force from the
definition (a401435 -b -B ROW n).  Rows whose count lies between LO and HI are
used.

usage: bottom_rows.py n [rows wanted] [threads] [seed]
"""
import random, subprocess, sys, os

EXE = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'a401435')
LO, HI = 10**5, 3 * 10**9

def count(args):
    out = subprocess.run(['nice', EXE] + args, capture_output=True, text=True, check=True).stdout
    return int(out.split('\n')[0].split('=')[1].split()[0])

def random_row(n, rng):
    """widths weakly decreasing; wide rectangles tall, bars of any height"""
    row, left, wmax = [], n, n
    while left:
        w = rng.randint(1, min(wmax, left, max(2, n // 2)))
        if w == 1:
            h = rng.randint(1, n)
        else:
            h = rng.randint(max(1, n - 5), n)
        row.append((w, h)); left -= w; wmax = w
    return ','.join('%dx%d' % wh for wh in row)

def main():
    n = int(sys.argv[1]); want = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    threads = sys.argv[3] if len(sys.argv) > 3 else '6'
    rng = random.Random(int(sys.argv[4]) if len(sys.argv) > 4 else 401435 + n)
    done, seen, bad, tries = 0, set(), 0, 0
    while done < want and tries < 2000:
        tries += 1
        row = random_row(n, rng)
        if row in seen: continue
        seen.add(row)
        tm = count(['-t', '1', '-B', row, str(n)])
        if not LO <= tm <= HI: continue
        bf = count(['-t', threads, '-b', '-B', row, str(n)])
        ok = 'ok' if tm == bf else 'MISMATCH'
        if tm != bf: bad += 1
        print('n=%d  %-40s transfer matrix %d  brute force %d  %s' % (n, row, tm, bf, ok), flush=True)
        done += 1
    print('n=%d: %d rows, %d mismatches' % (n, done, bad), flush=True)
    return 1 if bad else 0

if __name__ == '__main__':
    sys.exit(main())
