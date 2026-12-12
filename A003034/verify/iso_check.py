#!/usr/bin/env python3
"""
iso_check.py -- compare two lists of incidence structures up to isomorphism, with
explicit witnesses.

Each input file is scanned for lines containing "blocks:" followed by a block list
  {a,b,c} {d,e,f,g} ...
(the format printed by both a003034 and a003034_verify).  For every structure of
file A the script looks for a structure of file B and a bijection of the lines
that maps the block set of one onto the block set of the other.  The bijection is
found by backtracking (independent of the canonical form in the C program) and is
then verified from scratch and printed.

Usage:  iso_check.py A.out B.out [n]
Exit status 0 iff the two lists are the same up to isomorphism (a perfect matching).
"""
import sys


def read_structs(fn):
    out = []
    for line in open(fn):
        if "blocks:" not in line:
            continue
        head, txt = line.split("blocks:", 1)
        blocks = []
        for part in txt.split("{")[1:]:
            blocks.append(frozenset(int(x) for x in part.split("}")[0].split(",")))
        out.append((head.strip(), blocks))
    return out


def invariants(n, blocks):
    """per-line invariant (two rounds of refinement) and a global invariant"""
    col = {v: 0 for v in range(n)}
    for _ in range(4):
        sig = {v: (col[v], tuple(sorted(tuple(sorted(col[u] for u in b if u != v)) for b in blocks if v in b)))
               for v in range(n)}
        keys = sorted(set(sig.values()))
        col = {v: keys.index(sig[v]) for v in range(n)}
    # the colour numbers are ranks of invariant signatures, but ranks are only comparable between
    # two structures if the signature sets agree; so return the signatures themselves, hashed deeply
    return sig


def find_iso(n, A, B):
    """a bijection f of range(n) with {f(b) : b in A} == set(B), or None"""
    if len(A) != len(B) or sorted(map(len, A)) != sorted(map(len, B)):
        return None
    sa, sb = invariants(n, A), invariants(n, B)
    if sorted(sa.values()) != sorted(sb.values()):
        return None
    Bset = set(B)
    blocksA_of = {v: [b for b in A if v in b] for v in range(n)}
    # order the lines of A: most constrained first, then by connectivity
    order = sorted(range(n), key=lambda v: (-len(blocksA_of[v]), v))
    f = {}
    used = set()

    def consistent(v):
        # every block of A all of whose lines are mapped must map to a block of B
        for b in blocksA_of[v]:
            if all(u in f for u in b):
                if frozenset(f[u] for u in b) not in Bset:
                    return False
            else:
                # partial image must be contained in some block of B of the same size
                img = frozenset(f[u] for u in b if u in f)
                if len(img) >= 2 and not any(len(c) == len(b) and img <= c for c in B):
                    return False
        return True

    def rec(i):
        if i == n:
            return True
        v = order[i]
        for w in range(n):
            if w in used or sa[v] != sb[w]:
                continue
            f[v] = w
            used.add(w)
            if consistent(v) and rec(i + 1):
                return True
            used.discard(w)
            del f[v]
        return False

    if not rec(0):
        return None
    # verify from scratch
    assert sorted(f.values()) == list(range(n))
    assert {frozenset(f[u] for u in b) for b in A} == Bset and len(set(A)) == len(A) == len(Bset)
    return f


def profile(n, blocks):
    t = {}
    for b in blocks:
        t[len(b)] = t.get(len(b), 0) + 1
    t2 = n * (n - 1) // 2 - sum(len(b) * (len(b) - 1) // 2 for b in blocks)
    return "t2=%d " % t2 + " ".join("t%d=%d" % (k, t[k]) for k in sorted(t))


def main():
    fa, fb = sys.argv[1], sys.argv[2]
    A, B = read_structs(fa), read_structs(fb)
    n = int(sys.argv[3]) if len(sys.argv) > 3 else 1 + max(max(max(b) for b in blocks) for _, blocks in A + B)
    print("%s: %d structures;  %s: %d structures;  n = %d" % (fa, len(A), fb, len(B), n))
    ok = True
    matched_b = {}
    for i, (_, blocks) in enumerate(A):
        # each pair of lines lies in at most one block (two pseudolines meet once)
        for x in range(len(blocks)):
            for y in range(x + 1, len(blocks)):
                assert len(blocks[x] & blocks[y]) <= 1, "two blocks share two lines"
        hits = []
        for j, (_, bl) in enumerate(B):
            f = find_iso(n, blocks, bl)
            if f is not None:
                hits.append((j, f))
        print("A[%d] %s" % (i, profile(n, blocks)))
        if len(hits) != 1:
            print("   MISMATCH: isomorphic to %d structures of B" % len(hits))
            ok = False
            continue
        j, f = hits[0]
        if j in matched_b:
            print("   MISMATCH: B[%d] already matched to A[%d]" % (j, matched_b[j]))
            ok = False
        matched_b[j] = i
        print("   isomorphic to B[%d] %s" % (j, profile(n, B[j][1])))
        print("   line map A -> B: " + " ".join("%d>%d" % (v, f[v]) for v in range(n)))
    for j in range(len(B)):
        if j not in matched_b:
            print("MISMATCH: B[%d] %s has no partner in A" % (j, profile(n, B[j][1])))
            ok = False
    print("RESULT: " + ("the two lists are the same up to isomorphism" if ok else "MISMATCH"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
