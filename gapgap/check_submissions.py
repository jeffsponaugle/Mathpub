#!/usr/bin/env python3
"""Check submissions.md against the data: run every PROG box exactly as printed (PARI/GP and
Python) and compare its output with the b-files, compare every DATA box with the b-files, and
validate the b-files themselves, among them the b-file of the record depths (ANEW4) against
b000232, b001549, b402424 and the brute-force records.  It also recomputes where A402424(n)
exceeds the largest of the first n prime gaps (needs primecount; skipped with a note without it).

    ./check_submissions.py [--md submissions.md] [--out oeis_out]

Needs gp (PARI/GP) on the PATH.  Exit status 0 only if everything agrees.
"""
import re
import shutil
import subprocess
import sys
import tempfile


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


MD = arg("--md", "submissions.md")
OUT = arg("--out", "oeis_out")
PROG4_N = 10 ** 6    # as in make_submissions.py: the PARI program of ANEW4 is run on the first PROG4_N + 1 primes
problems = []


def check(ok, what):
    print(("ok    " if ok else "FAIL  ") + what)
    if not ok:
        problems.append(what)


def table(name):
    """A b-file as (indices, values) after checking its form."""
    idx, val = [], []
    raw = open(f"{OUT}/{name}").read()
    good = raw.endswith("\n") and "\r" not in raw and "\t" not in raw
    for line in raw.split("\n")[:-1]:
        m = re.fullmatch(r"(-?\d+) (-?\d+)", line)
        if not m:
            good = False
            continue
        idx.append(int(m.group(1)))
        val.append(int(m.group(2)))
    good = good and idx == list(range(idx[0], idx[0] + len(idx))) if idx else False
    check(good, f"{name}: {len(idx)} lines 'n a(n)', consecutive from n = {idx[0] if idx else '?'}")
    return idx, val


def boxes(path):
    """[(section number, label, text)] for every fenced box that follows a **label:** line."""
    out, sec, label, cur = [], 0, "", None
    for line in open(path).read().split("\n"):
        if cur is not None:
            if line == "```":
                out.append((sec, label, "\n".join(cur)))
                cur = None
            else:
                cur.append(line)
        elif line.startswith("```text"):
            cur = []
        elif re.match(r"## (\d+)\. ", line):
            sec = int(re.match(r"## (\d+)\. ", line).group(1))
        elif line.startswith("**") and ":**" in line:
            label = line
    return out


def gp(defs, calls):
    """Run PARI/GP definitions exactly as given, then the calls; returns the printed lines."""
    with tempfile.NamedTemporaryFile("w", suffix=".gp", delete=False) as f:
        f.write(defs + "\n" + "\n".join(calls) + "\nquit\n")
        name = f.name
    r = subprocess.run(["gp", "-q", "-f", "-s", "512000000", name], stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=3600)
    if r.returncode != 0 or r.stderr.strip():
        print(r.stderr[-2000:])
    return [ln for ln in r.stdout.split("\n") if ln.strip()]


def gp_vec(line):
    return [int(x) for x in re.findall(r"-?\d+", line)]


def pari_lines(text):
    """The PARI part of a PROG box: '(PARI) ' prefixes removed, anything from '(Python)' on dropped."""
    out = []
    for ln in text.split("\n"):
        if ln.startswith("(Python)"):
            break
        out.append(ln[7:] if ln.startswith("(PARI) ") else ln)
    return out


def main():
    B = boxes(MD)

    def find(sec, start):
        hits = [t for s, lab, t in B if s == sec and lab.startswith("**" + start)]
        return hits[0] if hits else None

    _, a232 = table("b000232.txt")
    i36277, a36277 = table("b036277.txt")
    _, a1549 = table("b001549.txt")
    _, a402424 = table("b402424.txt")
    _, anti = table("antidiagonal_depth.txt")
    _, new2 = table("bnew2_record_gap_depth.txt")
    _, new3 = table("bnew3_depth_at_powers_of_ten.txt")
    _, new4 = table("bnew4_record_depths.txt")
    mg = [[int(x) for x in ln.split()] for ln in open(f"{OUT}/maxgap_depth.txt") if ln.strip()]
    brute = [[int(x) for x in ln.split()] for ln in open(f"{OUT}/antidiagonal_records.txt") if ln.strip()]   # m, prime(m), depth
    check(i36277[0] == 0 and a36277 == [2] + [v + 1 for v in a232], "b036277 = b000232 + 1 with a(0) = 2")
    check(new2 == [r[3] for r in mg[:len(new2)]], "bnew2 = the certified part of maxgap_depth.txt")
    K = len(a232)                                            # a232[k - 1] = A000232(k); row K is the deepest with a term > 2
    check(new4 == [k for k in range(1, K) if a232[k] >= a232[k - 1]] + [K],
          f"bnew4 = the k with A000232(k+1) >= A000232(k), and the deepest row {K}")
    check(len(new4) == len(a1549) and all(a402424[m - 1] == v and (m == 1 or a402424[m - 2] < v) for m, v in zip(a1549, new4) if m <= len(a402424)),
          f"bnew4 has as many terms as b001549 ({len(a1549)}) and equals b402424 at the terms of b001549 up to {len(a402424)}")
    check(len(brute) >= 60 and [r[0] for r in brute] == a1549[:len(brute)] and [r[2] for r in brute] == new4[:len(brute)],
          f"the first {len(brute)} terms of b001549 and bnew4 are the records of the brute-force antidiagonal depths")
    top, rec = 0, []
    for i, v in enumerate(anti, 1):
        if v > top:
            top = v
            rec.append([i, v])
    check(rec == [[r[0], r[2]] for r in brute if r[0] <= len(anti)], "the records of antidiagonal_depth.txt are those of antidiagonal_records.txt")

    # Where does A402424(n) exceed the largest of the first n prime gaps?  Directly from the primes for n up
    # to the length of b402424; for the whole verified range from b001549, bnew4 and the record gaps of
    # maxgap_depth.txt (their indices from primecount), compared with what the comment box of section 5 says.
    lim = 20 * len(a402424)
    sv = bytearray([1]) * lim
    sv[0:2] = b"\0\0"
    for i in range(2, int(lim ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = bytearray(len(range(i * i, lim, i)))
    pr = [i for i in range(lim) if sv[i]]
    g, small = 0, []
    for n in range(1, len(a402424) + 1):
        g = max(g, pr[n] - pr[n - 1])
        if a402424[n - 1] > g:
            small.append(n)
    check(not small, f"b402424(n) <= largest of the first n prime gaps for n = 1..{len(a402424)}, directly from the primes")
    summ = dict(line.strip().split("=", 1) for line in open(f"{OUT}/summary.txt") if "=" in line)
    X, top_n = int(summ["X"]), int(summ["pi"]) - 1
    c5 = find(5, "COMMENTS, optional") or ""
    first = re.search(r"The first n for which a\(n\) exceeds the largest of the first n prime gaps is n = (?:A005669\((\d+)\) = )?(\d+)", c5)
    holds = re.search(r"a\(n\) is at most the largest of the first n prime gaps for 1000 <= n <= (\d+), but not in general", c5)
    if not c5:
        print("note  section 5 has no box with the optional comments (they are at OEIS)")
    elif not shutil.which("primecount"):
        print("note  primecount not found: the comment on the largest prime gap in section 5 was not re-checked")
    else:
        gaps = []                                            # (index of the prime, gap) for the record gaps in the range
        for n, p, gap, d in mg:
            if p < X:
                r = subprocess.run(["primecount", str(p), "-t", "4"], capture_output=True, text=True, check=True)
                if int(r.stdout) <= top_n:
                    gaps.append((int(r.stdout), gap))
        idx = [i for i, gap in gaps]
        ev = sorted(set([1] + a1549 + idx))
        over = []                                            # the maximal ranges [lo, hi] of n with depth > largest gap

        def dep(n):
            return max([v for m, v in zip(a1549, new4) if m <= n], default=0)

        for j, e in enumerate(ev):
            if dep(e) > max(gap for i, gap in gaps if i <= e):
                hi = ev[j + 1] - 1 if j + 1 < len(ev) else top_n
                if over and over[-1][1] == e - 1:
                    over[-1][1] = hi
                else:
                    over.append([e, hi])
        line = [ln for ln in c5.split("\n") if "largest of the first n prime gaps" in ln]
        line = line[0] if len(line) == 1 else ""
        named = [[int(a), int(b)] for a, b in re.findall(r"(\d+) <= n <= (\d+)", line)]
        refs = [(int(v), int(j)) for v, j in re.findall(r"(\d+) = A005669\((\d+)\) - 1", line)]
        if holds:
            check(not over and int(holds.group(1)) == top_n,
                  f"section 5 comment: A402424(n) <= largest of the first n prime gaps for all n <= {top_n}, recomputed ({len(gaps)} record gaps)")
        else:
            d1 = dep(over[0][0]) if over else 0              # depth and largest gap at the first such n
            g1 = max(gap for i, gap in gaps if i <= over[0][0]) if over else 0
            check(bool(first) and bool(over) and int(first.group(2)) == over[0][0]
                  and (first.group(1) is None or idx[int(first.group(1)) - 1] == over[0][0])
                  and (f": a(n) = {d1}. " in line if first.group(1) else f", where a(n) = {d1} and that gap is {g1}. " in line)
                  and f"Up to n = {top_n} " in line
                  and (named == over if "exactly for" in line else f"in {len(over)} ranges" in line and named == [over[0], over[-1]])
                  and all(j <= len(idx) and idx[j - 1] - 1 == v for v, j in refs),
                  f"section 5 comment: the {len(over)} range(s) of n <= {top_n} with A402424(n) > largest of the first n prime gaps, "
                  f"recomputed ({len(gaps)} record gaps): " + ", ".join(f"{lo}..{hi}" for lo, hi in over))

    md = open(MD).read()
    for name, n in (("b000232.txt", len(a232)), ("b036277.txt", len(a36277)), ("b001549.txt", len(a1549)), ("b402424.txt", len(a402424))):
        check(f"`{OUT}/{name}` ({n} lines)" in md, f"{MD} quotes {n} lines for {name}")

    # ---------------------------------------------------------------- DATA boxes
    for sec, terms, name in ((6, anti, "ANEW1"), (7, new2, "ANEW2"), (8, new3, "ANEW3"), (9, new4, "ANEW4")):
        d = find(sec, "DATA")
        got = [int(x) for x in d.split(", ")] if d else []
        check(bool(d) and len(d) <= 260 and got == terms[:len(got)] and
              (len(got) == len(terms) or len(d + ", " + str(terms[len(got)])) > 260),
              f"section {sec} DATA ({name}): {len(got)} terms, {len(d or '')} characters, equal to the b-file, as many as fit in 260")
    d4 = find(4, "DATA")
    if d4:  # new terms of A393110: recompute the whole box from b000232 and pi(10^n) = A006880(n)
        pi10 = [0, 4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534, 455052511, 4118054813, 37607912018,
                346065536839, 3204941750802, 29844570422669, 279238341033925, 2623557157654233,
                24739954287740860]
        got = [int(x) for x in d4.split(", ")]
        top = len(got) + 1                                   # the box holds a(2)..a(top)
        summ = dict(line.strip().split("=", 1) for line in open(f"{OUT}/summary.txt") if "=" in line)
        want = [1 + max((k for k, a in enumerate(a232, 1) if k + a + 1 <= pi10[n]), default=0) for n in range(2, top + 1)]
        check(top < len(pi10) and got == want and pi10[top] <= int(summ["pi"]),
              f"section 4 DATA (A393110): a(2)..a({top}) recomputed from b000232 and A006880, a({top}) = {got[-1]}; "
              f"the verified range covers pi(10^{top})")

    # ---------------------------------------------------------------- PROG boxes
    box5 = find(5, "PROG")
    if box5:                                                 # no box once the program is at OEIS
        p5 = pari_lines(box5)
        out = gp("\n".join(p5), ["print(vector(400, n, a(n)))"])
        check(len(p5) == 1 and gp_vec(out[0]) == a402424[:400], "section 5 PROG (PARI a(n)): 400 terms equal to b402424")
    else:
        print("note  section 5 has no PROG box (the program is at OEIS)")

    box6 = find(6, "PROG")
    p6 = pari_lines(box6)
    check(len(p6) == 2 and p6[0].startswith("a(n) = ") and p6[1].startswith("lista(N) = "), "section 6 PROG holds a(n) and lista(N)")
    out = gp(p6[0], ["print(vector(400, n, a(n)))"])
    check(gp_vec(out[0]) == anti[:400], "section 6 PROG (PARI a(n)): 400 terms equal to the b-file")
    out = gp(p6[1], ["print(lista(3000))"])
    check(gp_vec(out[0]) == anti[:3000], "section 6 PROG (PARI lista): 3000 terms equal to the b-file")
    py = box6.split("(Python)\n", 1)[1]
    ns = {}
    exec(py, ns)
    check(ns["ANEW1_list"](3000) == anti[:3000], "section 6 PROG (Python): 3000 terms equal to the b-file")

    p7 = pari_lines(find(7, "PROG"))
    primes = [r[1] for r in mg]
    out = gp("\n".join(p7), ["print(apply(depth, [" + ", ".join(str(p) for p in primes) + "]))"])
    got = gp_vec(out[0])
    check(got[:len(new2)] == new2, f"section 7 PROG (PARI depth): all {len(new2)} certified terms equal to the b-file")
    check(got == [r[3] for r in mg], f"section 7 PROG (PARI depth): all {len(mg)} record gaps below 2^64 equal to the C++ values")

    p8 = pari_lines(find(8, "PROG"))
    out = gp("\n".join(p8), ["print(vector(4, n, a(n)))"])
    check(gp_vec(out[0]) == new3[:4], "section 8 PROG (PARI a(n)): n = 1..4 equal to the listed terms")

    p9 = pari_lines(find(9, "PROG"))
    out = gp("\n".join(p9), ["print(lista(0))", "print(lista(30))", f"print(lista({PROG4_N}))"])
    want = [v for m, v in zip(a1549, new4) if m <= PROG4_N]
    check(len(p9) == 1 and len(out) == 3 and gp_vec(out[0]) == [] and gp_vec(out[1]) == [1, 2, 3, 4, 8] and gp_vec(out[2]) == want,
          f"section 9 PROG (PARI lista): N = 0, 30 and {PROG4_N}; the {len(want)} terms with A001549(n) <= {PROG4_N} equal to the b-file")

    # The comments say that the depth G(N) of A393110 is A402424(N-1) + 1 for N >= 5.  G as in the PARI
    # program of the entry A393110 (by its author), run for N = 5..1200.
    g393110 = ("G(n) = my(v=primes(n), nb=0); for (i=1, #v-1, v = vector(#v-1, k, abs(v[k+1]-v[k])); nb++; "
               "if (v[1] == 1, my(w=vector(#v-1, k, v[k+1])); if (Set(w) == Set([0,2]), return(nb)));); nb;")
    out = gp(g393110, ["print(vector(1196, n, G(n+4)))"])
    check(gp_vec(out[0]) == [a402424[N - 2] + 1 for N in range(5, 1201)], "G(N) of A393110 (its PARI program) = A402424(N-1) + 1 for N = 5..1200")

    # ---------------------------------------------------------------- the boxes as such
    # a leftover template field would look like {MAXROW} or {len(...)}; set braces such as max{k : ...} are fine
    leftover = re.compile(r"\{(?:[A-Z]{2,}|[a-z_0-9]+[(\[])")
    check(len(B) >= 44 and all(t.strip() and not leftover.search(t) for s, lab, t in B),
          f"{len(B)} boxes, none empty, no unfilled template fields")
    for sec in (6, 7, 8, 9):
        miss = [lab for lab in ("NAME", "DATA", "OFFSET", "COMMENTS", "EXAMPLE", "PROG", "CROSSREFS", "KEYWORD", "LINKS", "AUTHOR") if not find(sec, lab)]
        check(not miss, f"section {sec} has a box for every field of a new sequence" + (f" (missing: {', '.join(miss)})" if miss else ""))
    todo = len(re.findall(r"^- \[ \] ", md, flags=re.M))
    done = len(re.findall(r"^- \[x\] ", md, flags=re.M))
    check(todo > 0 and done > 0, f"{done} items marked as being at OEIS, {todo} left to do")
    print()
    if problems:
        print(f"{len(problems)} PROBLEM(S):")
        for p in problems:
            print("  " + p)
        sys.exit(1)
    print(f"all checks passed for {MD}")


if __name__ == "__main__":
    main()
