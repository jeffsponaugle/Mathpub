#!/usr/bin/env python3
"""make_bfiles.py -- cross-check the result tables and write the b-files.

Reads (in results/):
    table_1_1000.txt      a355798:          "n regions vertices edges"
    a355801_rows.txt      a355801:          "n regions vertices edges T(n,3) ... T(n,kmax)"
    check_a355801_py.txt  check_a355801.py: same format as a355801 (small n)
Checks every row of each against the others and against the OEIS data
embedded in a355798.c and a355801.c, then writes
    b355798.txt, b355799.txt, b355800.txt   n = 1..1000
    b355801.txt                             A355801 read by rows, numbered from 1
"""
import re
import sys


def read(path):
    rows = {}
    for line in open(path):
        v = [int(x) for x in line.split()]
        assert v[0] not in rows, (path, v[0])
        rows[v[0]] = v[1:]
    assert sorted(rows) == list(range(1, len(rows) + 1)), path
    return rows


def c_array(src, name):
    body = re.search(r'%s\[\] = \{([^}]*)\}' % name, src).group(1)
    return [int(x) for x in body.replace('\n', ' ').split(',') if x.strip()]


def main():
    tab = read('results/table_1_1000.txt')
    assert len(tab) == 1000
    src = open('a355798.c').read()
    for col, name in enumerate(('oeis_R', 'oeis_V', 'oeis_E')):
        for n, x in enumerate(c_array(src, name), 1):
            assert tab[n][col] == x, (name, n)
    for n, (r, v, e) in tab.items():
        assert e == r + v - 1, n                   # Euler
    print("table_1_1000: 1000 rows, OEIS data and Euler's formula agree")

    rows = read('results/a355801_rows.txt')
    N = len(rows)
    for n, v in rows.items():
        r, ve, e, T = v[0], v[1], v[2], v[3:]
        assert [r, ve, e] == tab[n], n             # regions, vertices, edges by method B
        assert sum(T) == r, n
        assert sum(k * t for k, t in enumerate(T, 3)) == 2 * e - 4 * n, n
        assert T[-1] > 0, n
    src = open('a355801.c').read()
    flat, lens = c_array(src, 'oeis_T'), c_array(src, 'oeis_len')
    i = 0
    for n, ln in enumerate(lens, 1):
        assert rows[n][3:] == flat[i:i + ln], n
        i += ln
    print("a355801_rows: %d rows; regions, vertices, edges = table_1_1000; "
          "sum T = regions, sum k T = 2 edges - 4n; rows 1..%d = OEIS" % (N, len(lens)))
    try:
        py = read('results/check_a355801_py.txt')
        for n, v in py.items():
            assert v == rows[n], n
        print("check_a355801_py: rows 1..%d agree" % len(py))
    except FileNotFoundError:
        print("check_a355801_py: not there, skipped")

    for col, name in ((0, 'b355798.txt'), (1, 'b355799.txt'), (2, 'b355800.txt')):
        with open(name, 'w') as fp:
            for n in range(1, 1001):
                fp.write("%d %d\n" % (n, tab[n][col]))
    k = 0
    with open('b355801.txt', 'w') as fp:
        for n in range(1, N + 1):
            for t in rows[n][3:]:
                k += 1
                fp.write("%d %d\n" % (k, t))
    print("wrote b355798.txt, b355799.txt, b355800.txt (n = 1..1000) and "
          "b355801.txt (rows 1..%d, %d terms)" % (N, k))


if __name__ == "__main__":
    sys.exit(main())
