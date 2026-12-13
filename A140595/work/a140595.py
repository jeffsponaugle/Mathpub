#!/usr/bin/env python3
"""
A140595 made precise: the tree diagram of the trajectories of
    f(n) = n + A396771(n)   (n + second-smallest non-divisor of n),
as drawn in the Example of A140485, read by columns.

Layout rules (all of which reproduce the drawing in A140485, once its
error 28 -> 32 is corrected to 28 -> 33):

  Columns:  n is placed in column floor(n/4).  Every arrow n -> f(n)
            points strictly to the right, because f(n) - n >= 3, and >= 5
            when 4 | n.

  Rows:     the trajectory of 1 (A140485) is the top row.  Every other row
            starts at a number not of the form f(m) and follows its
            trajectory up to (not including) the first term that lies on
            the trajectory of a smaller number (the attachment point).
            Equivalently: n lies in the row of the smallest m whose
            trajectory contains n.

  Order:    depth-first.  Below a row R come the rows attached to R, from
            left to right by attachment point, each one immediately
            followed (recursively) by the rows attached to it.  Rows
            attached at the same point are ordered by
              tie='pred' : decreasing last term (shortest final step first)
              tie='leaf' : increasing first term

Every trajectory merges with the trajectory of 1 (see verify_merge.py), so
this is a single tree and the order is well defined.

usage:  a140595.py [N] [pred|leaf]      prints a(0..N-1)
"""
import sys


def second_nondivisor(n):
    c, k = 0, 2
    while True:
        if n % k:
            c += 1
            if c == 2:
                return k
        k += 1


class Tree:
    def __init__(self, nmax, tie='pred'):
        self.tie = tie
        X = nmax + 2000                       # trajectories merge within 17 steps
        f = [0] * (X + 1)
        for n in range(1, X + 1):
            f[n] = n + second_nondivisor(n)
        label = [0] * (X + 1)                 # label[n] = first term of n's row
        self.rows = {}                        # first term -> list of terms
        self.attach = {}                      # first term -> attachment point
        self.key = {1: ()}                    # depth-first sort key of each row
        for m in range(1, nmax + 1):
            if label[m]:
                continue
            x, row = m, []
            while x <= X and not label[x]:
                label[x] = m
                row.append(x)
                x = f[x]
            self.rows[m] = row
            if m == 1:
                continue
            assert x <= X, "increase slack"
            v = x                               # attachment point
            self.attach[m] = v
            tb = -row[-1] if tie == 'pred' else m
            self.key[m] = self.key[label[v]] + ((v, tb),)
        self.f, self.label, self.nmax = f, label, nmax

    def column(self, k):
        nums = [n for n in range(4 * k, 4 * k + 4) if n >= 1]
        return sorted(nums, key=lambda n: self.key[self.label[n]])

    def terms(self, count):
        out, k = [], 0
        while len(out) < count:
            out += self.column(k)
            k += 1
        return out[:count]

    def chart(self, ncols, width=4, dots=True):
        """ASCII drawing in the style of A140485 for columns 0..ncols-1."""
        lim = 4 * ncols
        col = lambda n: n // 4
        pos = lambda c: 1 + width * c
        rows = sorted((m for m in self.rows if m < lim),
                      key=lambda m: self.key[m])
        L = pos(ncols) + 2
        lines, rowline = [], {}
        for i, m in enumerate(rows):
            if i:
                lines.append([' '] * L)            # connector line
            line = [' '] * L
            terms = [t for t in self.rows[m] if t < lim]
            for j, t in enumerate(terms):
                p = pos(col(t))
                for q, ch in enumerate(str(t)):
                    line[p + q] = ch
                if j + 1 < len(terms):
                    for q in range(p + len(str(t)), pos(col(terms[j + 1]))):
                        line[q] = '-'
            last = terms[-1]
            p_end = pos(col(last)) + len(str(last))
            v = self.attach.get(m)
            if v is None or v >= lim or len(terms) < len(self.rows[m]):
                for q in range(p_end, min(L, p_end + 3)):
                    line[q] = '-'
            else:
                pv = pos(col(v))
                for q in range(p_end, pv):
                    line[q] = '-'
                line[pv] = '+'
            lines.append(line)
            rowline[m] = len(lines) - 1
        for m in rows:                              # vertical connectors
            v = self.attach.get(m)
            if v is None or v >= lim or self.rows[m][-1] >= lim:
                continue
            top, bot = rowline[self.label[v]], rowline[m]
            pv = pos(col(v))
            for r in range(top + 1, bot):
                if lines[r][pv] == ' ':
                    lines[r][pv] = '|'
        out = []
        for line in lines:
            s = ''.join(line).rstrip()
            if not s:
                s = ' ' * (L - 1)
            out.append(s.replace(' ', '.') if dots else s)
        return '\n'.join(out)


if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 100
    tie = sys.argv[2] if len(sys.argv) > 2 else 'pred'
    T = Tree(N + 8, tie)
    print(', '.join(map(str, T.terms(N))))
