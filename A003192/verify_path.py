#!/usr/bin/env python3
"""Independent checker for uncrossed knight's paths / tours.

Reads lines of the form
    WITNESS <cols> <rows> <open|closed> <moves> : r,c r,c r,c ...
(as printed by the solver), and also listings like a003192_paths.txt and
a157416_tours.txt, in which a line "n = 14: a(n) = 135" is followed by a line
with the squares of the path; a listing is of closed tours if its first line
says "closed".  Input comes from the files given on the command line, or stdin.
Squares are row,column, counted from 0.  The program verifies, using nothing
but exact integer arithmetic, that
  * every square is on the board and no square is repeated,
  * consecutive squares are a knight's move apart (and last->first if closed),
  * the number of moves is as claimed,
  * no two of the straight segments joining consecutive square centres have a
    point in common, except for the shared endpoint of consecutive segments.
Exit status 0 iff every WITNESS line checks out (and there is at least one).
"""
import re
import sys


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def sgn(v):
    return (v > 0) - (v < 0)


def on_seg(a, b, c):
    """c lies on the closed segment ab (c assumed collinear with a, b)"""
    return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])


def segments_meet(a, b, c, d):
    """closed segments ab and cd have at least one common point"""
    d1, d2 = sgn(cross(a, b, c)), sgn(cross(a, b, d))
    d3, d4 = sgn(cross(c, d, a)), sgn(cross(c, d, b))
    if d1 * d2 < 0 and d3 * d4 < 0:
        return True
    return ((d1 == 0 and on_seg(a, b, c)) or (d2 == 0 and on_seg(a, b, d)) or
            (d3 == 0 and on_seg(c, d, a)) or (d4 == 0 and on_seg(c, d, b)))


def check(line):
    head, body = line.split(":")
    _, cols, rows, kind, moves = head.split()
    cols, rows, moves = int(cols), int(rows), int(moves)
    pts = [tuple(int(x) for x in tok.split(",")) for tok in body.split()]
    closed = kind == "closed"
    if any(not (0 <= r < rows and 0 <= c < cols) for r, c in pts):
        return "square off the board"
    if len(set(pts)) != len(pts):
        return "repeated square"
    segs = [(pts[i], pts[i + 1]) for i in range(len(pts) - 1)]
    if closed:
        segs.append((pts[-1], pts[0]))
    if len(segs) != moves:
        return "claimed %d moves but path has %d" % (moves, len(segs))
    for a, b in segs:
        if sorted((abs(a[0] - b[0]), abs(a[1] - b[1]))) != [1, 2]:
            return "not a knight move: %s -> %s" % (a, b)
    n = len(segs)
    for i in range(n):
        for j in range(i + 1, n):
            a, b = segs[i]
            c, d = segs[j]
            shared = {a, b} & {c, d}
            if shared:
                # consecutive segments: they may only share that one endpoint
                (s,) = shared
                o1 = b if a == s else a
                o2 = d if c == s else c
                if cross(s, o1, o2) == 0 and (o1[0] - s[0]) * (o2[0] - s[0]) + (o1[1] - s[1]) * (o2[1] - s[1]) > 0:
                    return "overlapping consecutive segments"
                continue
            if segments_meet(a, b, c, d):
                return "segments %s-%s and %s-%s intersect" % (a, b, c, d)
    return None


def witnesses(text):
    """the WITNESS lines of a text, plus one for each entry of a listing"""
    lines = text.splitlines()
    out = [line for line in lines if line.startswith("WITNESS")]
    kind = "closed" if lines and "closed" in lines[0] else "open"
    for i, line in enumerate(lines):
        m = re.match(r"n = (\d+): a\(n\) = (\d+)", line)
        if not m or int(m.group(2)) == 0:
            continue                      # not an entry, or nothing to check
        squares = lines[i + 1].split() if i + 1 < len(lines) else []
        out.append("WITNESS %s %s %s %s : %s" % (m.group(1), m.group(1), kind, m.group(2), " ".join(squares)))
    return out


def main():
    lines = []
    if len(sys.argv) > 1:
        for f in sys.argv[1:]:
            lines += witnesses(open(f).read())
    else:
        lines = witnesses(sys.stdin.read())
    n = bad = 0
    for line in lines:
        n += 1
        try:
            err = check(line)
        except ValueError:
            err = "cannot read the squares"
        head = line.split(":")[0].strip()
        if err:
            bad += 1
            print("FAIL  %s : %s" % (head, err))
        else:
            print("ok    %s" % head)
    if n == 0:
        print("no paths found")
        return 1
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
