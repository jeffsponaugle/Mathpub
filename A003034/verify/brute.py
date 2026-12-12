#!/usr/bin/env python3
"""
brute.py -- slow, independent enumeration of ALL arrangements of n pseudolines
for small n (n <= 8), used only to cross-check a003034_verify.c.

It shares nothing with the C program:
  * no line of the arrangement is put at infinity: all n pseudolines are wires of
    an ordinary wiring diagram (permutation 0..n-1 -> n-1..0, each move reverses a
    block of adjacent wires that are pairwise uncrossed = an increasing run);
  * no normal form for commuting moves, no budget, no Euler formula: a plain
    dynamic programme over permutations.  F(pi) = set of all possible sets of
    multiple points (blocks of size >= 3) of the part of the diagram to the
    right of the state pi;
  * isomorphism classes of incidence structures by an explicit backtracking
    canonical form written separately here.

Usage:  brute.py n                 print the number of classes for each t2
        brute.py n FILE            also compare with the classes listed in FILE
                                   (output of  a003034_verify n T  with T = n(n-1)/2)
"""
import sys
from itertools import permutations


def all_structures(n):
    """set of frozensets of blocks (each block a frozenset of >= 3 lines) over all wiring diagrams"""
    sys.setrecursionlimit(100000)
    memo = {}
    final = tuple(range(n - 1, -1, -1))

    def F(pi):
        if pi in memo:
            return memo[pi]
        if pi == final:
            res = frozenset([frozenset()])
        else:
            out = set()
            for i in range(n - 1):
                j = i
                while j + 1 < n and pi[j + 1] > pi[j]:
                    j += 1
                    # reverse block i..j
                    nxt = pi[:i] + pi[i:j + 1][::-1] + pi[j + 1:]
                    blk = frozenset(pi[i:j + 1]) if j - i >= 2 else None
                    for st in F(nxt):
                        out.add(st | {blk} if blk is not None else st)
            res = frozenset(out)
        memo[pi] = res
        return res

    return F(tuple(range(n)))


def canon(n, blocks):
    """canonical form of an incidence structure on the lines 0..n-1: the lexicographically
    smallest sorted block list over all relabellings that respect an isomorphism-invariant
    ordered colouring of the lines (plain backtracking inside the colour classes)"""
    blocks = [frozenset(b) for b in blocks]
    # colour refinement: colour of a line = (old colour, multiset over its blocks of the
    # multiset of colours of the other lines of the block), until nothing changes
    col = {v: 0 for v in range(n)}
    while True:
        sig = {}
        for v in range(n):
            sig[v] = (col[v], tuple(sorted(tuple(sorted(col[u] for u in b if u != v)) for b in blocks if v in b)))
        keys = sorted(set(sig.values()))
        new = {v: keys.index(sig[v]) for v in range(n)}
        if len(keys) == len(set(col.values())):
            col = new
            break
        col = new
    ncol = len(set(col.values()))
    cells = [[v for v in range(n) if col[v] == c] for c in range(ncol)]
    cell_of_label = []
    for ci, cell in enumerate(cells):
        cell_of_label += [ci] * len(cell)
    bset = set(blocks)

    def swap_is_automorphism(u, v):
        for blk in blocks:
            if (u in blk) != (v in blk):
                img = frozenset(v if x == u else u if x == v else x for x in blk)
                if img not in bset:
                    return False
        return True

    # lines whose transposition is an automorphism are interchangeable: try them in natural order only
    twin_prev = {}
    for cell in cells:
        groups = []
        for v in cell:
            for g in groups:
                if swap_is_automorphism(g[0], v):
                    twin_prev[v] = g[-1]
                    g.append(v)
                    break
            else:
                groups.append([v])

    best = [None]
    lab = {}
    used = set()

    def rec(i):
        if i == n:
            e = tuple(sorted(tuple(sorted(lab[v] for v in blk)) for blk in blocks))
            if best[0] is None or e < best[0]:
                best[0] = e
            return
        for v in cells[cell_of_label[i]]:
            if v in used:
                continue
            if v in twin_prev and twin_prev[v] not in used:
                continue
            used.add(v)
            lab[v] = i
            rec(i + 1)
            used.discard(v)
            del lab[v]

    rec(0)
    return best[0]


def t2_of(n, blocks):
    return n * (n - 1) // 2 - sum(len(b) * (len(b) - 1) // 2 for b in blocks)


def read_classes(fn):
    out = []
    for line in open(fn):
        if "blocks:" not in line:
            continue
        txt = line.split("blocks:")[1]
        blocks = []
        for part in txt.split("{")[1:]:
            blocks.append(frozenset(int(x) for x in part.split("}")[0].split(",")))
        out.append(blocks)
    return out


def main():
    n = int(sys.argv[1])
    structs = all_structures(n)
    # the definition excludes the pencil (all n pseudolines through one point)
    structs = [st for st in structs if not any(len(b) == n for b in st)]
    classes = {}
    for st in structs:
        c = canon(n, st)
        classes.setdefault(c, t2_of(n, st))
    by = {}
    for c, t in classes.items():
        by[t] = by.get(t, 0) + 1
    print("n=%d: %d labelled structures, %d classes; classes by t2: %s" % (
        n, len(structs), len(classes), " ".join("%d:%d" % (t, by[t]) for t in sorted(by))))
    if len(sys.argv) > 2:
        theirs = read_classes(sys.argv[2])
        tc = set()
        for blocks in theirs:
            tc.add(canon(n, blocks))
        if len(tc) != len(theirs):
            print("MISMATCH: the file lists two isomorphic classes")
        only_brute = set(classes) - tc
        only_file = tc - set(classes)
        if not only_brute and not only_file:
            print("same %d classes as %s: ok" % (len(tc), sys.argv[2]))
        else:
            print("MISMATCH: %d classes only in brute force, %d only in %s" % (len(only_brute), len(only_file), sys.argv[2]))
            for c in sorted(only_brute):
                print("  only brute:", c)
            for c in sorted(only_file):
                print("  only file: ", c)
            sys.exit(1)


if __name__ == "__main__":
    main()
