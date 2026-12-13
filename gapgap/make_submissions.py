#!/usr/bin/env python3
"""Write submissions.md (one section per OEIS entry, one box per field) from oeis_out/.

Inputs, all produced by this repository:
    oeis_out/summary.txt, b000232.txt, b036277.txt, b001549.txt, b402424.txt, rows.txt
                                             ./oeis --log logs/all.log --to 1e15 --out oeis_out
    oeis_out/antidiagonal_depth.txt, antidiagonal_records.txt
                                             ./gilbreath diag --n 10000000 --show 10000
    oeis_out/maxgap_depth.txt                ./gilbreath gapdepth <record-gap primes>
With --recompute the last three are regenerated first (./oeis is not: it takes several cores for minutes).
Options: --out DIR (the data directory, default oeis_out), --md FILE (default submissions.md).
It also writes the b-files of the new sequences into the data directory (bnew2_..., bnew3_..., bnew4_...).

Every number in submissions.md is taken from those files, and the script refuses to write the
file unless the data agree with the OEIS values recorded below.  Before a refresh, read the entries
at OEIS again and bring AT_OEIS (what OEIS already has of this file) up to date.
"""
import datetime
import hashlib
import shutil
import subprocess
import sys

SIG = "_Jeff Sponaugle_"
DATE = datetime.date.today().strftime("%b %d %Y")
OUT = "oeis_out"

# ------------------------------------------------------------------ reference values from OEIS
# The b-files of A000232 (274 rows) and A001549 (83 terms) by T. D. Noe, which OEIS had until
# 2026-12-06, the DATA of A402424, and the DATA of A393110 as read on 2026-12-06.  They do not
# come from this computation, and the script refuses to write unless it reproduces them.
OEIS_A000232_B = (
    "3 8 14 14 25 24 23 22 25 59 98 97 98 97 174 176 176 176 176 291 290 289 740 874 873 872 873 872 871 870 "
    "869 868 867 866 2180 2179 2178 2177 2771 2770 2769 2768 2767 2766 2765 2764 2763 2763 2763 2763 3366 4208 "
    "4207 4206 4205 4204 5943 5944 5943 5942 5941 5940 5940 5940 23266 23265 23264 23263 31500 31499 31498 "
    "31497 31528 31527 31526 31526 31528 31527 31526 31526 31536 31535 31534 31533 31532 31531 31538 31537 "
    "31536 31535 31534 31535 31534 31533 92621 92620 103974 103973 103972 103971 103970 103969 103968 103967 "
    "103966 103965 103964 103963 103962 103961 141707 141707 271630 271629 271628 271627 271626 271625 271624 "
    "271623 271622 271621 271620 271619 271618 271621 325091 325090 325097 325097 "
    "515907 515908 515909 515908 733565 733565 733569 733568 733577 733576 733575 733575 733575 733578 733577 "
    "733576 " + " ".join(str(1094274 - i) for i in range(13)) + " 1094264 1094264 "
    "5417976 5417977 5417976 5417981 5417980 5417979 5417979 5417981 5417980 5417979 5417978 5417977 5417977 "
    + " ".join(str(10655287 - i) for i in range(49)) + " 10655239 10655245 10655245 10655267 "
    "10655266 10655265 10655264 10655263 10655262 10655261 10655260 "
    "10655259 10655261 10655261 10655261 23163291 23163290 23163289 23163288 23163287 23163286 23163285 "
    "23163284 23163283 64955386 64955385 64955384 64955383 64955382 64955381 64955380 64955379 64955378 "
    "64955377 64955376 64955375 64955374 64955373 64955372 64955435 64955470 98091193 98091192 98091191 "
    "98091210 98091217 98091216 98091217 98091216 98091215 98091215"
)
OEIS_A001549_B = (
    "4 10 17 18 30 34 69 109 111 189 192 193 194 195 311 763 898 900 2215 2810 2811 2812 2813 3417 4260 6000 "
    "6002 6003 6004 23331 31569 31601 31602 31605 31606 31617 31625 31627 92716 104071 141818 141819 271743 "
    "271747 325218 325226 325227 516038 516040 516042 733700 733701 733706 733716 733717 733718 733722 1094421 "
    "1094424 1094425 5418138 5418140 5418146 5418147 5418150 5418151 10655462 10655463 10655470 10655471 "
    "10655494 10655497 10655498 10655499 23163530 64955634 64955698 64955734 98091458 98091478 98091486 "
    "98091488 98091489"
)
OEIS_A402424_DATA = (
    "0,0,0,1,1,1,1,1,1,2,2,2,2,2,2,2,3,4,4,4,4,4,4,4,4,4,4,4,4,8,8,8,8,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,"
    "9,9,9,9,9,9,9,9,9,9,9,9,9,9,9,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10,10"
)
OEIS_A393110_DATA = "5,15,35,65,95,135,175,248,329,417,481,635,693,800,969"  # n = 2..16
# Values of A393110 published elsewhere before they were in OEIS.  `witness` is the first prime of
# the column in which that source has its deepest term > 2 (in row value - 1); `link` is the LINKS line.
# An entry is used only while OEIS_A393110_DATA does not hold that term yet.  a(16) has been in OEIS
# since 2026-12-06, with the EXTENSIONS line "a(16) from Lilian Delaveau (see Links), confirmed by ...".
CLAIMED_A393110 = {
    16: dict(value=969, who="Lilian Delaveau", when="2026-12-05", where="https://github.com/lilian-miakito/gilbreath-cpu",
             witness=1693182318736717,
             link='Lilian Delaveau, <a href="https://github.com/lilian-miakito/gilbreath-cpu">Gilbreath verification to 10^16</a>, GitHub repository, 2026.'),
}
# ------------------------------------------------------------------ where OEIS stands
# Read on OEIS_READ from https://oeis.org/A...... (published) and https://oeis.org/draft/A......
# (pending edits).  For each entry: what of this file OEIS already has, in the published entry or
# in an edit that is still pending.  The sections mark those items [x] and print boxes only for
# what is left.  Bring this up to date before every refresh.
#   status, short   where the entry stands, as a sentence and in two words
#   has             the items that are there: odlyzko (link), c1 (the first comment line), c23 (the two
#                   optional comment lines), name, formulas, confirm (the confirmation comment of A393110),
#                   f13 (first and third formula of A402424), prog, xref (CROSSREFS without the new
#                   sequences), and c_new, f_new, xref_new (the lines that name ANEW1, ANEW3, ANEW4)
#   lines, sha256   the b-file there: its number of lines and the SHA-256 of them (stripped, joined by
#                   "\n", with a final "\n"); the script refuses to write unless the file here begins
#                   with exactly those lines.  `by`: whose file it is, if not yours
#   conf, bound, rows / top, increases, rows
#                   the numbers in the comment lines that depend on the run (A393110: "a(2)-a(conf) were
#                   confirmed ... below bound ... k <= rows"; A402424: "Up to n = top ... there are
#                   increases such n, and a(n) reaches rows")
OEIS_READ = "2026-12-07"
APPROVED = "published; your edits were approved on 2026-12-06"
AT_OEIS = {
    "A000232": dict(status=APPROVED, short="published", has={"odlyzko", "c1", "xref"}, lines=968,
                    sha256="c230568b2a49e8a7e52e1f839574004ae7fffa91e42df1ebfc15af6ffb7c6a63"),
    "A036277": dict(status=APPROVED, short="published", has={"xref"}, lines=969,
                    sha256="bd4e561426ff2300bd34279bf9975c46e64a760dddf8e0755f74b009bec99f00"),
    "A001549": dict(status=APPROVED, short="published", has={"name", "c1", "xref"}, lines=220,
                    sha256="009eb8f3fbd4abf53ae53ef5e46bca2ad137aa6a8fc69da4938509020cba4afe"),
    "A393110": dict(status=APPROVED, short="published", has={"formulas", "confirm", "xref"}, conf=16, bound=10 ** 16, rows=968),
    "A402424": dict(status='the published entry has 92 terms and no FORMULA, LINKS or PROG, and says that for n >= 1000 the value\n'
                           '"appears bounded by the largest of the first n prime gaps". Edits #17-#23 are pending (proposed): a b-file for\n'
                           'n = 1..1000 by Sebastian Welk (identical to the first 1000 lines here) and, in #20-#22, your formulas, comment,\n'
                           'program and cross-references',
                    short="pending (proposed)", has={"f13", "c1", "prog", "xref"}, lines=1000, by="Sebastian Welk",
                    sha256="d5e9444eab3281a2463eb12955838cd836e05d9330cd8446d88b0c187de3d416",
                    top=279238341033924, increases=220, rows=968),
}
OEIS_A006880 = [0, 4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534, 455052511, 4118054813, 37607912018,
                346065536839, 3204941750802, 29844570422669, 279238341033925, 2623557157654233,
                24739954287740860]  # pi(10^n), n = 0..18
# Record prime gaps below 2^64: A002386 (prime), A005250 (gap), A005669 (index of the prime)
OEIS_A002386 = (
    "2 3 7 23 89 113 523 887 1129 1327 9551 15683 19609 31397 155921 360653 370261 492113 1349533 1357201 "
    "2010733 4652353 17051707 20831323 47326693 122164747 189695659 191912783 387096133 436273009 1294268491 "
    "1453168141 2300942549 3842610773 4302407359 10726904659 20678048297 22367084959 25056082087 42652618343 "
    "127976334671 182226896239 241160624143 297501075799 303371455241 304599508537 416608695821 461690510011 "
    "614487453523 738832927927 1346294310749 1408695493609 1968188556461 2614941710599 7177162611713 "
    "13829048559701 19581334192423 42842283925351 90874329411493 171231342420521 218209405436543 "
    "1189459969825483 1686994940955803 1693182318746371 43841547845541059 55350776431903243 80873624627234849 "
    "203986478517455989 218034721194214273 305405826521087869 352521223451364323 401429925999153707 "
    "418032645936712127 804212830686677669 1425172824437699411 5733241593241196731 6787988999657777797 "
    "15570628755536096243 17678654157568189057 18361375334787046697"
)
OEIS_A005250 = (
    "1 2 4 6 8 14 18 20 22 34 36 44 52 72 86 96 112 114 118 132 148 154 180 210 220 222 234 248 250 282 288 "
    "292 320 336 354 382 384 394 456 464 468 474 486 490 500 514 516 532 534 540 582 588 602 652 674 716 766 "
    "778 804 806 906 916 924 1132 1184 1198 1220 1224 1248 1272 1328 1356 1370 1442 1476 1488 1510 1526 1530 1550"
)
OEIS_A005669 = (
    "1 2 4 9 24 30 99 154 189 217 1183 1831 2225 3385 14357 30802 31545 40933 103520 104071 149689 325852 "
    "1094421 1319945 2850174 6957876 10539432 10655462 20684332 23163298 64955634 72507380 112228683 182837804 "
    "203615628 486570087 910774004 981765347 1094330259 1820471368 5217031687 7322882472 9583057667 "
    "11723859927 11945986786 11992433550 16202238656 17883926781 23541455083 28106444830 50070452577 "
    "52302956123 72178455400 94906079600 251265078335 473258870471 662221289043 1411461642343 2921439731020 "
    "5394763455325 6822667965940 35315870460455 49573167413483 49749629143526 1175661926421598 "
    "1475067052906945 2133658100875638 5253374014230870 5605544222945291 7784313111002702 8952449214971382 "
    "10160960128667332 10570355884548334 20004097201301079 34952141021660495 135962332505694894 "
    "160332893561542066 360701908268316580 408333670434942092 423731791997205041"
)
ROWS_BEYOND = 6000  # ./gilbreath gapdepth looks at this many rows of each antidiagonal
DIAG_N = 10 ** 7    # ./gilbreath diag: brute force on the triangle of the first DIAG_N + 1 primes
PROG4_N = 10 ** 6   # check_submissions.py runs the PARI program of ANEW4 on the first PROG4_N + 1 primes


def ints(s, sep=None):
    return [int(x) for x in (s.split(sep) if sep else s.split())]


def bfile(name):
    return [int(line.split()[1]) for line in open(f"{OUT}/{name}") if line.strip()]


def head_sha256(name, n):
    """sha256 of the first n lines of a b-file, stripped and joined by newlines, with a final newline."""
    lines = [ln.strip() for ln in open(f"{OUT}/{name}") if ln.strip()][:n]
    return hashlib.sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def data_field(terms, limit=260):
    """The first terms that fit in `limit` characters the way OEIS shows them ("a, b, c")."""
    out = ""
    n = 0
    for t in terms:
        nxt = (out + ", " if out else "") + str(t)
        if len(nxt) > limit:
            break
        out, n = nxt, n + 1
    return out, n


def bound(x):
    """10^14, 2*10^15, 1.5*10^15, ... for the round bounds used here."""
    e = len(str(x)) - 1
    m = x / 10 ** e
    if m == 1:
        return f"10^{e}"
    return (f"{int(m)}" if m == int(m) else f"{m:g}") + f"*10^{e}"


def box(text):
    return "```text\n" + text.rstrip("\n") + "\n```\n"


def fail(msg):
    sys.exit("make_submissions.py: " + msg + " -- submissions.md NOT written")


def arg(name, default):
    return sys.argv[sys.argv.index(name) + 1] if name in sys.argv else default


def is_prime(n):
    """Deterministic Miller-Rabin; these twelve bases are enough below 3.3*10^24."""
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    if n < 2:
        return False
    for q in bases:
        if n % q == 0:
            return n == q
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def main():
    global OUT
    OUT = arg("--out", OUT)
    MD = arg("--md", "submissions.md")
    P = ints(OEIS_A002386)
    G = ints(OEIS_A005250)
    IDX = ints(OEIS_A005669)
    assert len(P) == len(G) == len(IDX) == 80

    if "--recompute" in sys.argv:
        r = subprocess.run(["./gilbreath", "diag", "--n", str(DIAG_N), "--show", "10000"], capture_output=True, text=True, check=True)
        lines = r.stdout.split("\n")
        vals = lines[0].split(":")[1].split()
        if not lines[0].startswith("b(1..10000):") or len(vals) != 10000:
            fail("unexpected first line from ./gilbreath diag")
        with open(f"{OUT}/antidiagonal_depth.txt", "w") as f:
            f.writelines(f"{i} {v}\n" for i, v in enumerate(vals, 1))
        # the records of the depth: "  m prime(m) depth" after the line "records of b (m, prime(m), b):"
        start = [i for i, ln in enumerate(lines) if ln.startswith("records of b")]
        recs = [ln.split() for ln in lines[start[0] + 1:] if len(ln.split()) == 3 and ln.split()[0].isdigit()] if start else []
        said = [ln.split()[0] for ln in lines if " records; " in ln]
        if not recs or said != [str(len(recs))]:
            fail("unexpected list of records from ./gilbreath diag")
        with open(f"{OUT}/antidiagonal_records.txt", "w") as f:
            f.writelines(" ".join(t) + "\n" for t in recs)
        r = subprocess.run(["./gilbreath", "gapdepth"] + [str(p) for p in P], capture_output=True, text=True, check=True)
        with open(f"{OUT}/maxgap_depth.txt", "w") as f:
            for n, line in enumerate(r.stdout.strip().split("\n"), 1):
                if "window too small" in line:
                    fail("gapdepth window too small: " + line)
                d = int(line.split("antidiagonal = ")[1].split()[0])
                f.write(f"{n} {P[n - 1]} {G[n - 1]} {d}\n")

    summ = dict(line.strip().split("=", 1) for line in open(f"{OUT}/summary.txt") if "=" in line)
    X, PI, MAXROW = int(summ["X"]), int(summ["pi"]), int(summ["maxlast"])
    a232 = [None] + bfile("b000232.txt")          # a232[k] = A000232(k)
    a36277 = bfile("b036277.txt")                 # index 0..MAXROW
    a1549 = bfile("b001549.txt")
    a402424 = bfile("b402424.txt")
    anti = bfile("antidiagonal_depth.txt")        # NEW1(1..10000)
    mg = [ints(line) for line in open(f"{OUT}/maxgap_depth.txt") if line.strip()]
    pow10 = ints(summ["depth_pow10"], ",")
    # rows.txt: k, A000232(k), m = k + A000232(k), then the largest gap g among the prime gaps
    # m-k+1..m (on which the first term > 2 of row k depends), the prime p before it, its index i
    rows_tab = [ints(line) for line in open(f"{OUT}/rows.txt") if line.strip() and not line.startswith("#")]
    for anum, name in (("A000232", "b000232.txt"), ("A036277", "b036277.txt"), ("A001549", "b001549.txt"), ("A402424", "b402424.txt")):
        st = AT_OEIS[anum]
        if head_sha256(name, st["lines"]) != st["sha256"]:
            fail(f"{name} does not begin with the {st['lines']} lines of the b-file that OEIS has for {anum}")

    # ------------------------------------------------------------ the verified range
    e10 = len(str(X)) - 1
    is_pow = X == 10 ** e10
    if is_pow and (e10 >= len(OEIS_A006880) or PI != OEIS_A006880[e10]):
        fail(f"the log's prime count below 10^{e10} differs from A006880({e10})")
    pi_expr = f"A006880({e10})" if is_pow else f"pi({bound(X)})"
    nxt = 10 ** len(str(X))                          # the next power of ten

    # ------------------------------------------------------------ consistency with OEIS and with itself
    if ([r[0] for r in rows_tab] != list(range(1, MAXROW + 1)) or [r[1] for r in rows_tab] != a232[1:]
            or any(r[2] != r[0] + r[1] or not (r[2] - r[0] + 1 <= r[5] <= r[2]) for r in rows_tab)):
        fail("rows.txt inconsistent with b000232")
    gaps_behind = sorted({(r[4], r[3], r[5]) for r in rows_tab})     # (p, g, i), distinct
    for p, g, i in gaps_behind:
        if not (is_prime(p) and is_prime(p + g)) or any(is_prime(q) for q in range(p + 2, p + g, 2)):
            fail(f"rows.txt: {p} is not followed by a prime gap of {g}")
        if p in P and (G[P.index(p)], IDX[P.index(p)]) != (g, i):
            fail(f"rows.txt: gap or index of the record-gap prime {p} differs from A005250/A005669")
    n_rec_behind = sum(1 for p, g, i in gaps_behind if p in P)
    primecount = shutil.which("primecount")
    if primecount:                                   # independent check of the prime indices
        for p, g, i in gaps_behind:
            r = subprocess.run([primecount, str(p)], capture_output=True, text=True, check=True)
            if int(r.stdout.split()[-1]) != i:
                fail(f"rows.txt: pi({p}) = {r.stdout.strip()} according to primecount, not {i}")
    else:
        print("note: primecount not found, the prime indices in rows.txt were not re-checked")
    ref232 = ints(OEIS_A000232_B)
    if len(ref232) != 274 or a232[1:275] != ref232:
        fail("A000232 rows 1..274 differ from the OEIS b-file")
    if len(a232) - 1 != MAXROW or a36277 != [2] + [v + 1 for v in a232[1:]]:
        fail("b000232/b036277 inconsistent")
    ref1549 = ints(OEIS_A001549_B)
    if a1549[:83] != ref1549:
        fail("A001549 terms 1..83 differ from the OEIS b-file")
    f = [None] + [k + a232[k] for k in range(1, MAXROW + 1)]   # f(k) = k + A000232(k)
    if any(f[k] > f[k + 1] for k in range(1, MAXROW)):
        fail("k + A000232(k) is not nondecreasing")
    if sorted(set(f[1:])) != a1549:
        fail("A001549 is not the set of distinct values of k + A000232(k)")
    if a402424[:92] != ints(OEIS_A402424_DATA, ","):
        fail("A402424 terms 1..92 differ from the OEIS data")

    def depth(n):  # A402424(n) from A000232
        d = 0
        for k in range(1, MAXROW + 1):
            if f[k] <= n:
                d = k
        return d

    if [depth(n) for n in range(1, 2001)] != a402424[:2000]:
        fail("b402424 does not follow from b000232")
    run = 0
    for i, v in enumerate(anti):
        run = max(run, v)
        if run != a402424[i]:
            fail("A402424 is not the running maximum of the antidiagonal depths at n = %d" % (i + 1))
    npow = 0
    while npow + 1 < len(OEIS_A006880) and OEIS_A006880[npow + 1] <= PI:
        npow += 1                                    # pi(10^npow) <= pi(X)
    g_pow10 = [1 + depth(OEIS_A006880[j] - 1) for j in range(2, npow + 1)]
    ref393110 = ints(OEIS_A393110_DATA, ",")
    known_n = len(ref393110) + 1                     # OEIS has a(2)..a(known_n)
    if g_pow10[:len(ref393110)] != ref393110[:len(g_pow10)]:
        fail("A393110 values recomputed from A000232 differ from OEIS")
    conf_n = min(npow, known_n)                      # a(2)..a(conf_n) are confirmed
    new393110 = g_pow10[known_n - 1:]                # a(known_n+1).., once the run has got that far
    if a1549[-1] > PI - 1:
        fail("the deepest row depends on primes beyond the verified bound; rerun ./oeis with a larger --to")
    if [depth(10 ** j) for j in range(1, len(pow10) + 1)] != pow10:
        fail("depth at powers of ten inconsistent")
    if [r[1] for r in mg] != P or [r[2] for r in mg] != G or [r[0] for r in mg] != list(range(1, 81)):
        fail("maxgap_depth.txt does not list the record gaps of A002386/A005250")
    rg = [r[3] for r in mg]                          # depth at the n-th record gap, n = 1..80
    for n in range(80):
        if IDX[n] <= len(anti) and anti[IDX[n] - 1] != rg[n]:
            fail("record-gap depth %d differs from the brute-force antidiagonal depth" % (n + 1))
    ncert = sum(1 for p in P if p < X)               # record gaps inside the verified range
    if max(rg[:ncert]) > MAXROW:
        fail("a certified record-gap depth exceeds the deepest row of the verified range")

    # the run of rows governed by the last record gap inside the range
    last_gap_n = max(n for n in range(80) if P[n] < X and IDX[n] in a1549) + 1
    m_last = IDX[last_gap_n - 1]
    rows = [k for k in range(1, MAXROW + 1) if f[k] == m_last]
    if rows != list(range(rows[0], rows[-1] + 1)):
        fail("rows governed by the last record gap are not consecutive")
    if rg[last_gap_n - 1] != rows[-1]:
        fail("left edge of the last record gap inconsistent with A000232")
    if any(rows_tab[k - 1][3:] != [G[last_gap_n - 1], P[last_gap_n - 1], m_last] for k in rows):
        fail("rows.txt does not name the last record gap for the rows on its antidiagonal")

    # the gap behind the deepest row, i.e. behind the last increase of A402424 in the range
    g_end, p_end, i_end = rows_tab[-1][3:]
    rows_end = [r[0] for r in rows_tab if r[4] == p_end]
    if rows_end != list(range(rows_end[0], MAXROW + 1)):
        fail("the rows behind the last gap are not the last rows")
    if p_end in P:
        end_gap = f"the record prime gap {g_end} after {p_end}"
    else:
        end_gap = f"the prime gap {g_end} after {p_end}, which is not a record gap"

    # Where is A402424(n) > largest of the first n prime gaps, for 1 <= n <= pi(X)-1 ?  Both sides are step
    # functions of n: the depth changes at the terms of A001549, the largest gap at the record gaps (A005669).
    def maxgap(n):
        return max(G[j] for j in range(80) if IDX[j] <= n)

    events = sorted(set([1] + a1549 + [i for i in IDX if i <= PI - 1]))
    over = []                                        # the maximal ranges [lo, hi] of such n
    for j, e in enumerate(events):
        if depth(e) > maxgap(e):
            hi = events[j + 1] - 1 if j + 1 < len(events) else PI - 1
            if over and over[-1][1] == e - 1:
                over[-1][1] = hi
            else:
                over.append([e, hi])
    bound_ok = not over
    if any(a402424[n - 1] > maxgap(n) for n in range(1, len(a402424) + 1)) != any(lo <= len(a402424) for lo, hi in over):
        fail("b402424 and the ranges in which the depth exceeds the largest gap disagree")
    for i in sorted(set(i for lo, hi in over for i in (lo, hi + 1) if i in IDX)):   # record-gap indices the comment names
        if primecount:
            p = P[IDX.index(i)]
            r = subprocess.run([primecount, str(p)], capture_output=True, text=True, check=True)
            if int(r.stdout) != i:
                fail(f"pi({p}) = {r.stdout.strip()} according to primecount, not {i} as in A005669")
    n65 = 65
    if not (rg[n65 - 1] > G[n65 - 1]):
        fail("expected the 65th record gap to have depth > gap")

    # ------------------------------------------------------------ b-files of the new sequences
    with open(f"{OUT}/bnew2_record_gap_depth.txt", "w") as fo:
        fo.writelines(f"{n} {rg[n - 1]}\n" for n in range(1, ncert + 1))
    with open(f"{OUT}/bnew3_depth_at_powers_of_ten.txt", "w") as fo:
        fo.writelines(f"{j} {v}\n" for j, v in enumerate(pow10, 1))

    d1, n1 = data_field(anti)
    d2, n2 = data_field(rg[:ncert])
    d3, n3 = data_field(pow10)
    later = ", ".join(str(v) for v in rg[ncert:])
    pending_gaps = [n for n in range(ncert, 80) if P[n] < nxt]
    if pending_gaps:
        pending_text = f"A run to {bound(nxt)} adds n = {', '.join(str(n + 1) for n in pending_gaps)}."
    elif ncert < 80:
        pending_text = f"The next one, n = {ncert + 1}, is the gap {G[ncert]} after {P[ncert]}, beyond {bound(nxt)}."
    else:
        pending_text = "That is every record gap below 2^64."

    # section 4 depends on how far the run has got relative to the terms OEIS already has
    new_names = ", ".join(f"a({known_n + 1 + j})" for j in range(len(new393110)))

    # Units that came through the verifier's GPU path (summary.txt of older runs has no such lines).
    gpu_units = int(summ.get("gpu_units", 0))
    gpu_rec = int(summ.get("gpu_record_units", 0))
    gpu_note = ""
    if gpu_units:
        gpu_note = (f"- Units: {gpu_units} of the {summ['units']} units, the first at {bound(int(summ['gpu_from']))}, were computed through the verifier's\n"
                    f"  GPU path. Such a unit contributes its prime count and the statement that it has no term > 2 beyond\n"
                    f"  the row its log line names. "
                    + (f"None of them is among the {summ['record_units']} units in which the depth record rises.\n" if gpu_rec == 0 else
                       f"{gpu_rec} of the {summ['record_units']} units in which the depth record rises {'is' if gpu_rec == 1 else 'are'} among them;\n"
                       f"  the rescans, on the CPU, agree with {'it' if gpu_rec == 1 else 'them'}.\n"))

    # New terms of A393110 against values published elsewhere: who is named in EXTENSIONS and LINKS,
    # and how far our confirmation reaches (conf_top).
    claim_note = s4_prior = ""
    ext_lines, link_lines, conf_top = [], [], conf_n
    for j, v in enumerate(new393110):
        n = known_n + 1 + j
        c = CLAIMED_A393110.get(n)
        if c and c["value"] == v:
            same_place = ""
            if primecount and v - 1 <= MAXROW:       # their deepest term against our first term > 2 in row v - 1
                r = subprocess.run([primecount, str(c["witness"])], capture_output=True, text=True, check=True)
                if int(r.stdout.split()[-1]) != a36277[v - 1]:
                    fail(f"A036277({v - 1}) = {a36277[v - 1]} is not the index of the prime {c['witness']} named by {c['who']}")
                same_place = f", with the term > 2 in row {v - 1} in the same place, the column of the prime {c['witness']}"
            claim_note += (f"  a({n}) = {v} is new to OEIS but not new: {c['who']} published it on {c['when']} ({c['where']}).\n"
                           f"  This run finds the same value{same_place}.\n")
            s4_prior += (f"a({n}) = {v} was published first by {c['who']} ({c['where']}, {c['when']}), from a run on CPUs with\n"
                         f"other code. This run finds the same value{same_place}.\n"
                         f"The EXTENSIONS and LINKS boxes below credit that source.\n")
            ext_lines.append(f"a({n}) from {c['who']} (see Links), confirmed by {SIG}, {DATE}")
            link_lines.append(c["link"])
            if conf_top == n - 1:
                conf_top = n
        else:
            ext_lines.append(f"a({n}) from {SIG}, {DATE}")
            if c:
                claim_note += f"  THE NEW a({n}) = {v} DIFFERS FROM THE VALUE {c['value']} published by {c['who']} ({c['where']}).\n"
                s4_prior += f"THE NEW a({n}) = {v} DIFFERS FROM THE VALUE {c['value']} published by {c['who']} ({c['where']}).\n"
                print(f"WARNING: a({n}) = {v} differs from the value {c['value']} published by {c['who']}")


    # ------------------------------------------------------------ the record depths (ANEW4)
    new4 = [k for k in range(1, MAXROW) if f[k + 1] > f[k]] + [MAXROW]   # row MAXROW + 1 has no term > 2 in the range
    if new4 != [depth(m) for m in a1549]:
        fail("the record depths are not the values of A402424 at the terms of A001549")
    if new4 != [k for k in range(1, MAXROW) if a232[k + 1] >= a232[k]] + [MAXROW]:
        fail("the record depths are not the k with A000232(k+1) >= A000232(k)")
    # antidiagonal_records.txt: m, prime(m), depth for every record of the brute-force depths up to m = DIAG_N
    brute = [ints(line) for line in open(f"{OUT}/antidiagonal_records.txt") if line.strip()]
    if [r[0] for r in brute] != [m for m in a1549 if m <= DIAG_N] or [r[2] for r in brute] != new4[:len(brute)]:
        fail("the brute-force records of the antidiagonal depths differ from A001549 and the record depths")
    top, anti_rec = 0, []
    for i, v in enumerate(anti, 1):
        if v > top:
            top = v
            anti_rec.append([i, v])
    if anti_rec != [[r[0], r[2]] for r in brute if r[0] <= len(anti)]:
        fail("antidiagonal_depth.txt and antidiagonal_records.txt are not from the same computation")
    if any(not is_prime(r[1]) for r in brute):
        fail("antidiagonal_records.txt: a number in the second column is not prime")
    if primecount:
        for m, p, _ in brute:
            r = subprocess.run([primecount, str(p)], capture_output=True, text=True, check=True)
            if int(r.stdout.split()[-1]) != m:
                fail(f"antidiagonal_records.txt: pi({p}) = {r.stdout.strip()} according to primecount, not {m}")

    def next_prime(p):
        q = p + 1
        while not is_prime(q):
            q += 1
        return q

    rec_primes = ", ".join(str(next_prime(r[1])) for r in brute[:8])   # prime(A001549(n) + 1), n = 1..8
    with open(f"{OUT}/bnew4_record_depths.txt", "w") as fo:
        fo.writelines(f"{n} {v}\n" for n, v in enumerate(new4, 1))
    dn4, nn4 = data_field(new4)
    steps = [b - a for a, b in zip([0] + new4, new4)]           # a(n) - a(n-1) with a(0) = 0
    n_big = steps.index(max(steps)) + 1
    big_lo, big_hi = new4[n_big - 1] - steps[n_big - 1] + 1, new4[n_big - 1]
    g_big, p_big, i_big = rows_tab[big_hi - 1][3:]
    if n_big < 2 or any(rows_tab[k - 1][3:] != [g_big, p_big, i_big] for k in range(big_lo, big_hi + 1)):
        fail("the rows of the largest step of the record depths do not share their largest gap")
    big_gap = ("the record prime gap" if p_big in P else "the prime gap") + f" {g_big} after the prime {p_big}"
    n_prog4 = sum(1 for m in a1549 if m <= PROG4_N)             # terms that check_submissions.py asks of the PARI program

    # ------------------------------------------------------------ what OEIS has, and what is left to do
    # AT_OEIS says what of this file OEIS already has, in the published entry or in a pending edit.
    # An item that is there and up to date gets [x] and no box; what is left gets [ ] and its box.
    def has(anum, key):
        return key in AT_OEIS[anum]["has"]

    def items(*its):
        """(checklist, boxes, what is left in a few words) from tuples
        (done, text when done, text when left, heading of the box, text of the box, a few words)."""
        todo, boxes_, left = "", "", []
        for done, t_done, t_left, heading, body, short in its:
            todo += f"- [x] {t_done}\n" if done else f"- [ ] {t_left}\n"
            if not done:
                if body:
                    boxes_ += f"\n**{heading}:**\n" + box(body)
                if short:
                    left.append(short)
        return todo, boxes_, "; ".join(left) or "nothing"

    def at_oeis(anum):
        return f"**At OEIS** (read {OEIS_READ}): {AT_OEIS[anum]['status']}."

    wait = "once they have their A-numbers"
    link_hint = "(if OEIS gives the upload another file name, use that name)"
    odlyzko = ('A. M. Odlyzko, <a href="https://doi.org/10.1090/S0025-5718-1993-1182247-7">Iterated absolute values of differences of '
               'consecutive primes</a>, Math. Comp. 61 (1993), 373-380.')

    # ---- 1. A000232
    L1 = AT_OEIS["A000232"]["lines"]
    up1 = L1 == MAXROW
    s1_title = f"A000232: the b-file with {MAXROW} rows is at OEIS" if up1 else f"A000232: b-file from {L1} to {MAXROW} rows"
    s1_todo, s1_boxes, s1_left = items(
        (up1, f"b-file: `{OUT}/b000232.txt` ({MAXROW} lines) is the file at OEIS",
         f"upload `{OUT}/b000232.txt` ({MAXROW} lines) in place of the {L1}-line file, and replace the b-file line in LINKS",
         f"LINKS: replace the b-file line (\"... n = 1..{L1} ...\") with {link_hint}",
         f'{SIG}, <a href="/A000232/b000232.txt">Table of n, a(n) for n = 1..{MAXROW}</a> (first 274 terms from T. D. Noe)',
         f"b-file n = 1..{MAXROW}"),
        (has("A000232", "odlyzko"), "LINKS: the Odlyzko link", "LINKS: add the Odlyzko link", "LINKS: add", odlyzko, "link"),
        (has("A000232", "c1"), 'COMMENTS: "n + a(n) + 1 is the smallest N such that ..."', "COMMENTS: add one line", "COMMENTS: add as a new line",
         f"n + a(n) + 1 is the smallest N such that the triangle of absolute differences of the first N primes has a term > 2 in row n. Hence, for N >= 5, the first N primes need 1 + max{{n : n + a(n) + 1 <= N}} iterations to reach a row consisting of 1 followed by 0's and 2's (cf. A393110, A402424). - {SIG}, {DATE}",
         "comment"),
        (has("A000232", "c23"), "COMMENTS: the two further lines", "COMMENTS, optional: two more lines", "COMMENTS, optional: add as new lines",
         f"n + a(n) is nondecreasing, because a term > 2 in row n+1 has a term > 2 directly above it or above it to the right. Its distinct values form A001549. - {SIG}, {DATE}\n"
         f"As long as one large prime gap prime(m+1) - prime(m) is responsible for the first term > 2, a(n) = m - n. For example, a(n) = {m_last} - n for {rows[0]} <= n <= {rows[-1]}, where {m_last} = A005669({last_gap_n}) is the index of the prime {P[last_gap_n - 1]}, which is followed by the record gap {G[last_gap_n - 1]}. - {SIG}, {DATE}",
         "2 optional comments"),
        (has("A000232", "xref"), "CROSSREFS, without the new sequences",
         "CROSSREFS: replace the line (the box below; leave out the new sequences until they have A-numbers)", None, None, "crossrefs"),
        (has("A000232", "xref_new"), "CROSSREFS: `ANEW1` and `ANEW4`", f"CROSSREFS: add `ANEW1` and `ANEW4` {wait}",
         "CROSSREFS: once `ANEW1` and `ANEW4` have their A-numbers, replace the line with",
         "Cf. A001549 (distinct values of n + a(n)), A036261, A036262, A036277 (a(n) + 1), A393110, A402424, ANEW1, ANEW4 (n such that a(n+1) >= a(n)).",
         "crossrefs to `ANEW1`, `ANEW4`"),
    )

    # ---- 2. A036277
    L2 = AT_OEIS["A036277"]["lines"]
    up2 = L2 == MAXROW + 1
    s2_title = f"A036277: the b-file up to n = {MAXROW} is at OEIS" if up2 else f"A036277: b-file from n = {L2 - 1} to n = {MAXROW}"
    s2_todo, s2_boxes, s2_left = items(
        (up2, f"b-file: `{OUT}/b036277.txt` ({MAXROW + 1} lines) is the file at OEIS",
         f"upload `{OUT}/b036277.txt` ({MAXROW + 1} lines) in place of the {L2}-line file, and replace the b-file line in LINKS",
         f"LINKS: replace the b-file line (\"... n = 0..{L2 - 1} ...\") with {link_hint}",
         f'{SIG}, <a href="/A036277/b036277.txt">Table of n, a(n) for n = 0..{MAXROW}</a> (first 275 terms from T. D. Noe)',
         f"b-file n = 0..{MAXROW}"),
        (has("A036277", "xref"), "CROSSREFS", "CROSSREFS: add", "CROSSREFS: add",
         "Cf. A000232, A001549, A036261, A036262, A213014, A402424.", "crossrefs"),
    )
    s2_nothing = "\nNothing is left to do here until the run finds a deeper row.\n" if s2_left == "nothing" else ""

    # ---- 3. A001549
    L3 = AT_OEIS["A001549"]["lines"]
    up3 = L3 == len(a1549)
    s3_title = (f"A001549: the b-file with {len(a1549)} terms and the new name are at OEIS" if up3 and has("A001549", "name")
                else f"A001549: b-file from {L3} to {len(a1549)} terms")
    s3_todo, s3_boxes, s3_left = items(
        (up3, f"b-file: `{OUT}/b001549.txt` ({len(a1549)} lines) is the file at OEIS",
         f"upload `{OUT}/b001549.txt` ({len(a1549)} lines) in place of the {L3}-line file, and replace the b-file line in LINKS",
         f"LINKS: replace the b-file line (\"... n = 1..{L3} ...\") with {link_hint}",
         f'{SIG}, <a href="/A001549/b001549.txt">Table of n, a(n) for n = 1..{len(a1549)}</a> (first 83 terms from T. D. Noe)',
         f"b-file n = 1..{len(a1549)}"),
        (has("A001549", "name"), "NAME", "NAME: replace", "NAME",
         "Numbers m such that A402424(m) > A402424(m-1); equivalently, the distinct values of k + A000232(k).", "name"),
        (has("A001549", "c1"), 'COMMENTS: "Numbers m such that A402424(m) > A402424(m-1): ..."', "COMMENTS: add one line", "COMMENTS: add as a new line",
         f"Numbers m such that A402424(m) > A402424(m-1): appending prime(m+1) to the first m primes adds a row with a term > 2 to their triangle of absolute differences (A036261). - {SIG}, {DATE}",
         "comment"),
        (has("A001549", "c23"), "COMMENTS: the two further lines", "COMMENTS, optional: two more lines", "COMMENTS, optional: add as new lines",
         f"k + A000232(k) is nondecreasing, so this sequence lists its distinct values. - {SIG}, {DATE}\n"
         f"a({len(a1549)}) = {a1549[-1]} and a({len(a1549) + 1}) > {PI - 1} = {pi_expr} - 1. For the primes below {bound(X)} the last increase of A402424, to {MAXROW}, is due to {end_gap}. - {SIG}, {DATE}",
         "2 optional comments"),
        (has("A001549", "c_new"), "COMMENTS: the line on `ANEW1` and `ANEW4`", f"COMMENTS: one line that needs `ANEW1` and `ANEW4`, {wait}",
         "COMMENTS: once `ANEW1` and `ANEW4` have their A-numbers, add as a new line",
         f"Also the indices of the records of ANEW1. The records themselves are ANEW4(n) = A402424(a(n)). - {SIG}, {DATE}",
         "comment on `ANEW1`, `ANEW4`"),
        (has("A001549", "xref"), "CROSSREFS, without the new sequences",
         "CROSSREFS: replace the line (the box below; leave out the new sequences until they have A-numbers)", None, None, "crossrefs"),
        (has("A001549", "xref_new"), "CROSSREFS: `ANEW1` and `ANEW4`", f"CROSSREFS: add `ANEW1` and `ANEW4` {wait}",
         "CROSSREFS: once `ANEW1` and `ANEW4` have their A-numbers, replace the line with",
         "Cf. A000232, A036261, A036277, A402424, ANEW1, ANEW4.", "crossrefs to `ANEW1`, `ANEW4`"),
    )

    # ---- 4. A393110
    st4 = AT_OEIS["A393110"]
    nk = known_n + 1
    same4 = has("A393110", "confirm") and (st4["conf"], st4["rows"]) == (conf_top, MAXROW)
    old4 = f"a(2)-a({st4['conf']}) were confirmed ... below {bound(st4['bound'])} ... k <= {st4['rows']}"
    if new393110:
        s4_title = f"A393110: {new_names} for DATA, and the confirmation up to a({conf_top})"
        s4_new = [(False, "", f"DATA: append {new_names}", "DATA: replace with", ", ".join(str(v) for v in ref393110 + new393110), f"{new_names} (new to OEIS)"),
                  (False, "", f"EXTENSIONS: add {'one line' if len(ext_lines) == 1 else str(len(ext_lines)) + ' lines'}", "EXTENSIONS: add", "\n".join(ext_lines), None)]
        if link_lines:
            s4_new.append((False, "", f"LINKS: add {'one line' if len(link_lines) == 1 else str(len(link_lines)) + ' lines'}", "LINKS: add", "\n".join(link_lines), None))
        s4_new.append((False, "", f"KEYWORD: keep \"more\" (a({npow + 1}) is not known)", None, None, None))
    else:
        s4_title = f"A393110: confirmed up to a({conf_top}) at OEIS; a({nk}) needs the run to reach 10^{nk}"
        waiting = "".join(f"a({j}) = {ref393110[j - 2]} is confirmed once the run passes 10^{j}; " for j in range(npow + 1, nk))
        s4_new = [(False, "", f"later: {waiting}a({nk}) needs the run to reach 10^{nk}. Then add a({nk}) to DATA and the\n"
                              f"      EXTENSIONS line \"a({nk}) from {SIG}, <date>\"", None, None, f"a({nk}) once the run reaches 10^{nk}")]
    s4_todo, s4_boxes, s4_left = items(
        (has("A393110", "formulas"), "FORMULA: both lines", "FORMULA: add two lines", "FORMULA: add as new lines",
         f"a(n) = A402424(A006880(n) - 1) + 1. - {SIG}, {DATE}\n"
         f"a(n) = 1 + max{{k : k + A000232(k) + 1 <= A006880(n)}}. - {SIG}, {DATE}", "2 formulas"),
        *(s4_new if new393110 else []),
        (same4, f'COMMENTS: "{old4}"',
         f'COMMENTS: replace "{old4}" by the line below' if has("A393110", "confirm") else "COMMENTS: add one line",
         "COMMENTS: replace that line with" if has("A393110", "confirm") else "COMMENTS: add as a new line",
         f"a(2)-a({conf_top}) were confirmed by an independent computation over all primes below {bound(X)}, which also gives A000232(k) for k <= {MAXROW}. - {SIG}, {DATE}",
         "comment with the new numbers"),
        *([] if new393110 else s4_new),
        (has("A393110", "xref"), "CROSSREFS, without the new sequences",
         "CROSSREFS: replace the line (the box below; leave out the new sequences until they have A-numbers)", None, None, "crossrefs"),
        (has("A393110", "xref_new"), "CROSSREFS: `ANEW3` and `ANEW4`", f"CROSSREFS: add `ANEW3` and `ANEW4` {wait}",
         "CROSSREFS: once `ANEW3` and `ANEW4` have their A-numbers, replace the line with",
         "Cf. A000232, A000720, A001549, A006880, A036262, A402424, ANEW3, ANEW4.", "crossrefs to `ANEW3`, `ANEW4`"),
    )

    # ---- 5. A402424
    st5 = AT_OEIS["A402424"]
    L5 = st5["lines"]
    up5 = L5 == len(a402424)
    # up to date if it names the same increases and rows; a larger bound alone matters only at a power of ten
    same5 = has("A402424", "c1") and (st5["increases"], st5["rows"]) == (len(a1549), MAXROW) and (st5["top"] == PI - 1 or not is_pow)
    old5 = f"Up to n = {st5['top']} ... {st5['increases']} such n ... reaches {st5['rows']}"
    if bound_ok:                                     # the record gap n65 is beyond the verified range: a lower bound only
        bound_text = (f"a(n) is at most the largest of the first n prime gaps for 1000 <= n <= {PI - 1}, but not in general: "
                      f"for n = A005669({n65}) = {IDX[n65 - 1]}, the index of the prime {P[n65 - 1]} that is followed by the record gap {G[n65 - 1]}, "
                      f"the n-th antidiagonal of A036261 still has a term > 2 in row {rg[n65 - 1]}, so a(n) >= {rg[n65 - 1]} > {G[n65 - 1]}.")
    else:                                            # the places are known exactly
        lo1 = over[0][0]
        if lo1 in IDX:
            j1 = IDX.index(lo1)
            first_over = (f"n = A005669({j1 + 1}) = {lo1}, the index of the prime {P[j1]}, which is followed by the record gap {G[j1]}: "
                          f"a(n) = {depth(lo1)}")
        else:
            first_over = f"n = {lo1}, where a(n) = {depth(lo1)} and that gap is {maxgap(lo1)}"

        def n_range(lo, hi):
            return f"{lo} <= n <= {hi}" + (f" = A005669({IDX.index(hi + 1) + 1}) - 1" if hi + 1 in IDX else "")

        if len(over) <= 3:
            extent = "exactly for " + " and for ".join(n_range(*r) for r in over)
        else:
            extent = f"in {len(over)} ranges of n, the first being {n_range(*over[0])} and the last {n_range(*over[-1])}"
        bound_text = (f"The first n for which a(n) exceeds the largest of the first n prime gaps is {first_over}. "
                      f"Up to n = {PI - 1} (all primes below {bound(X)}) this happens {extent}.")
    s5_todo, s5_boxes, s5_left = items(
        (has("A402424", "f13"), 'FORMULA: "a(n) = max{k : k + A000232(k) <= n} for n >= 4" and "A393110(j) = a(A006880(j) - 1) + 1"',
         "FORMULA: add two lines", "FORMULA: add as new lines",
         f"a(n) = max{{k : k + A000232(k) <= n}} for n >= 4. - {SIG}, {DATE}\n"
         f"A393110(j) = a(A006880(j) - 1) + 1. - {SIG}, {DATE}", "2 formulas"),
        (same5, f'COMMENTS: "a(n) > a(n-1) exactly when n is a term of A001549. {old5}"',
         f'COMMENTS: replace your line ("{old5}") by the line below' if has("A402424", "c1") else "COMMENTS: add one line",
         "COMMENTS: replace your line with" if has("A402424", "c1") else "COMMENTS: add as a new line",
         f"a(n) > a(n-1) exactly when n is a term of A001549. Up to n = {PI - 1} (all primes below {bound(X)}) there are {len(a1549)} such n, and a(n) reaches {MAXROW}. - {SIG}, {DATE}",
         "comment with the new numbers"),
        (has("A402424", "prog"), "PROG: the PARI program", "PROG: add the PARI program", "PROG: add",
         f"(PARI) a(n) = my(v=primes(n+1), k=0, r=0); while(#v>1, v=abs(v[2..#v]-v[1..#v-1]); k++; if(vecmax(v)>2, r=k)); r \\\\ {SIG}, {DATE}",
         "program"),
        (has("A402424", "xref"), "CROSSREFS, without the new sequences",
         "CROSSREFS: replace the line (the box below; leave out the new sequences until they have A-numbers)", None, None, "crossrefs"),
        (has("A402424", "c23"), "COMMENTS: the two further lines",
         "COMMENTS, optional: two more lines (drop the a(10^j) line if `ANEW3` is submitted)", "COMMENTS, optional: add as new lines",
         f"a(10^j) for j = 1..{len(pow10)}: {', '.join(str(v) for v in pow10)}. - {SIG}, {DATE}\n"
         f"{bound_text} - {SIG}, {DATE}",
         "2 optional comments"),
        (up5, f"b-file: `{OUT}/b402424.txt` ({len(a402424)} lines) is the file at OEIS",
         f"optional: upload `{OUT}/b402424.txt` ({len(a402424)} lines) in place of the {L5}-line file by {st5['by']}, and replace the b-file line in LINKS",
         f"LINKS, optional (with that upload): replace the b-file line (\"{st5['by']}, ... n = 1..{L5}\") with {link_hint}",
         f'{SIG}, <a href="/A402424/b402424.txt">Table of n, a(n) for n = 1..{len(a402424)}</a> (first {L5} terms from {st5["by"]})',
         f"optional b-file n = 1..{len(a402424)}"),
        (has("A402424", "f_new"), "FORMULA: the lines with `ANEW1` and `ANEW4`", f"FORMULA: two lines that need `ANEW1` and `ANEW4`, {wait}",
         "FORMULA: once `ANEW1` and `ANEW4` have their A-numbers, add as new lines",
         f"a(n) = max(ANEW1(1), ..., ANEW1(n)). - {SIG}, {DATE}\n"
         f"a(n) = ANEW4(i) for A001549(i) <= n < A001549(i+1). - {SIG}, {DATE}",
         "formulas with `ANEW1`, `ANEW4`"),
        (has("A402424", "xref_new"), "CROSSREFS: `ANEW1`, `ANEW3` and `ANEW4`", f"CROSSREFS: add `ANEW1`, `ANEW3` and `ANEW4` {wait}",
         "CROSSREFS: once the new sequences have their A-numbers, replace the line with",
         "Cf. A000040, A000232, A000959, A001223, A001549, A005669, A006880, A036261, A036262, A036277, A054978, A212990, A393110, ANEW1, ANEW3, ANEW4.",
         "crossrefs to the new sequences"),
    )

    S = []
    w = S.append
    w(f"""# OEIS submissions from the Gilbreath search

Generated by `make_submissions.py` on {datetime.date.today().isoformat()} from `{OUT}/`; do not edit by hand.
Basis: every prime below {bound(X)} ({PI} primes{f', equal to A006880({e10})' if is_pow else ''}, {summ['units']} verified units), in whose
triangle of absolute differences no term exceeds 2 beyond row {MAXROW}. OEIS as read on {OEIS_READ}.

After the run has advanced, read the entries at OEIS again, bring `AT_OEIS` in `make_submissions.py`
up to date, and refresh with `oeis_refresh/refresh.sh` (run it without arguments for its stages) or
directly with (`--to` is the bound up to which the merged log is complete from 0; without it
everything that is gap-free from 0 is used)

```bash
./collect.sh
./oeis --log logs/all.log --to 1e{len(str(X))} --out {OUT} && ./make_submissions.py --recompute && ./check_submissions.py
```

Notation: d_0(i) = prime(i), d_k(i) = |d_{{k-1}}(i) - d_{{k-1}}(i+1)|. "Row k" is d_k, k >= 1. The n-th
antidiagonal is d_1(n), d_2(n-1), ..., d_n(1): row n of the triangle A036261 read backwards, and
exactly what appending prime(n+1) adds.

Each box is exactly what goes into that field of the OEIS edit form. Comments, formulas, programs
and extensions are signed {SIG}; examples are not. DATA holds the first terms within 260
characters as OEIS shows them. `ANEW1`, `ANEW2`, `ANEW3`, `ANEW4` stand for the A-numbers of the four
new sequences: allocate those first, then replace the placeholders everywhere (they also occur in the
edits to existing entries), and `bNEW1`, `bNEW2`, `bNEW4` by the matching b-file names. If section 8
is not submitted, delete `ANEW3` from the two CROSSREFS boxes that mention it.

In sections 1-5, **At OEIS** says where the entry stands. `[x]` marks what OEIS already has, in the
published entry or in an edit that is still pending; such an item has no box. `[ ]` marks what is
left to do, and the boxes below each list are for those items only.

## Overview

| | entry | what it is | at OEIS | left to do |
|---|---|---|---|---|
| 1 | [A000232](https://oeis.org/A000232) | first term > 2 in row n, minus 1 | {AT_OEIS['A000232']['short']}: b-file n = 1..{L1} | {s1_left} |
| 2 | [A036277](https://oeis.org/A036277) | A000232 + 1 | {AT_OEIS['A036277']['short']}: b-file n = 0..{L2 - 1} | {s2_left} |
| 3 | [A001549](https://oeis.org/A001549) | where the depth increases | {AT_OEIS['A001549']['short']}: b-file n = 1..{L3} | {s3_left} |
| 4 | [A393110](https://oeis.org/A393110) | depth of the primes below 10^n | {st4['short']}: n = 2..{known_n} | {s4_left} |
| 5 | [A402424](https://oeis.org/A402424) | depth of the first n prime gaps | {st5['short']}: b-file n = 1..{L5} by {st5['by']}, your formulas, comment, program | {s5_left} |
| 6 | new `ANEW1` | depth of each antidiagonal | not in OEIS | new sequence, b-file n = 1..{len(anti)} |
| 7 | new `ANEW2` | depth at the record prime gaps | not in OEIS | new sequence, {ncert} certified terms |
| 8 | new `ANEW3` (optional) | depth of the first 10^n prime gaps | not in OEIS | new sequence, {len(pow10)} terms |
| 9 | new `ANEW4` | the depth after each increase | not in OEIS | new sequence, b-file n = 1..{len(new4)} |

How the numbers were checked:

- A000232: all 274 rows of the b-file by T. D. Noe, which OEIS had before, are reproduced. Rows 1..288
  were also computed by brute force on the full triangle. Rows up to {MAXROW} come from rescanning the {summ['record_units']} units in
  which the depth record rises, with code independent of the verifier; each rescan reproduces the
  verifier's deepest row and prime count.
{gpu_note}- Positions: `{OUT}/rows.txt` names, for every row, the largest prime gap behind its first term > 2
  ({len(gaps_behind)} different gaps). Each was re-checked with a primality test{', and the index of each prime with primecount' if primecount else ''};
  the {n_rec_behind} record gaps among them have the indices given in A005669.
- A001549: all 83 terms of the b-file by T. D. Noe are reproduced, and the sequence equals the set of
  distinct values of k + A000232(k).
- A402424: the 92 OEIS terms and the a(10^6) = 146 quoted in the entry are reproduced; brute force on
  the triangle of the first {bound(DIAG_N)} + 1 primes gives the same {len(brute)} increases up to n = {bound(DIAG_N)}.
  Its comparison with the largest of the first n prime gaps is made at every term of A001549 and at every
  record gap (between these neither side changes); `check_submissions.py` repeats it with the indices of the
  record gaps from primecount, and directly from the primes for n <= {len(a402424)}.
- A393110: a(2)..a({conf_n}) follow from our A000232 exactly as listed in OEIS{f', and the {PI} primes counted by the verifier are A006880({e10})' if is_pow else ''}.
{claim_note}- `ANEW1`: brute force on the triangle of the first {bound(DIAG_N)} + 1 primes; the PARI and Python programs below
  reproduce the first 3000 terms.
- `ANEW2`: the record gaps are those of A002386, A005250 and A005669; the C++ values for n = 1..{ncert} are
  reproduced by the PARI program below, and for n <= 22 by the brute-force `ANEW1`.
- `ANEW4`: derived from A000232 in two ways (the k with A000232(k+1) >= A000232(k), and the values of
  A402424 at the terms of A001549). The first {len(brute)} terms are also the records of the brute-force `ANEW1`,
  and the PARI program below reproduces the first {n_prog4}.
- The b-files at OEIS: on {OEIS_READ} those of A000232 ({L1} lines), A036277 ({L2} lines) and A001549 ({L3} lines)
  and the {L5}-line one of A402424 by {st5['by']} were, line for line, the beginning of the files here
  (compared by SHA-256).
""")
    w(f"""
---

## 1. {s1_title}

Construct a triangle as in A036262. Sequence is one less than the position of the first number larger than 2 in the n-th row (n-th difference).

{at_oeis("A000232")}
**Ours:** n = 1..{MAXROW}, a({MAXROW}) = {a232[MAXROW]}.

{s1_todo}
**DATA:** no change, so no EXTENSIONS line is needed.
""")
    w(s1_boxes)
    w(f"""
---

## 2. {s2_title}

Position of first term > 2 in n-th row of Gilbreath array shown in A036262.

{at_oeis("A036277")}
**Ours:** n = 0..{MAXROW} (a(n) = A000232(n) + 1, a(0) = 2).

{s2_todo}{s2_nothing}
**DATA:** no change, so no EXTENSIONS line is needed.
""")
    w(s2_boxes)
    w(f"""
---

## 3. {s3_title}

Numbers m such that A402424(m) > A402424(m-1); equivalently, the distinct values of k + A000232(k). (Related to Gilbreath conjecture).

{at_oeis("A001549")}
**Ours:** n = 1..{len(a1549)}, a({len(a1549)}) = {a1549[-1]}.

{s3_todo}
**DATA:** no change, so no EXTENSIONS line is needed.
""")
    w(s3_boxes)
    w(f"""
---

## 4. {s4_title}

a(n) = G(pi(10^n)) where pi is A000720 and G(n) is the "depth" of n in the sense of the Gilbreath-Proth conjecture.

{at_oeis("A393110")} It has n = 2..{known_n}: {OEIS_A393110_DATA.replace(',', ', ')}; keyword "more".
**Ours:** a(2)..a({npow}) recomputed from A000232: {', '.join(str(v) for v in g_pow10)}.
{chr(10) + s4_prior if s4_prior else ''}
{s4_todo}{'' if new393110 else chr(10) + '**DATA:** no change for now.' + chr(10)}""")
    w(s4_boxes)
    w(f"""
---

## 5. A402424: formulas, program, b-file, and a limit to the "largest gap" bound

Smallest k such that the k-th and all later rows of the triangle of iterated absolute differences of the first n prime gaps contain no entries exceeding 2 (the row of the n gaps itself is row 0).

{at_oeis("A402424")}
**Ours:** n = 1..{len(a402424)} as a b-file (a({len(a402424)}) = {a402424[-1]}), and exact values up to n = {PI - 1}.

{s5_todo}
**DATA:** no change, so no EXTENSIONS line is needed.
""")
    w(s5_boxes)
    w(f"""
---

## 6. New sequence `ANEW1`: depth of the n-th antidiagonal

The per-prime version of the depth: A402424 is its running maximum, A001549 lists where its records
fall and `ANEW4` what they are, and Gilbreath's conjecture says a(n) < n. Not in OEIS (searched by
terms 2026-12-05).

- [ ] allocate an A-number and replace `ANEW1` everywhere in this file
- [ ] upload `{OUT}/antidiagonal_depth.txt` as the b-file (n = 1..{len(anti)}; rename to b<number>.txt)

**NAME:**
""")
    w(box("a(n) = max{k : d_k(n-k+1) > 2}, or 0 if there is no such k, where d_0(i) = prime(i) and d_k(i) = |d_{k-1}(i) - d_{k-1}(i+1)|: the last row of Gilbreath's triangle that has a term > 2 on the n-th antidiagonal."))
    w(f"\n**DATA ({n1} terms, {len(d1)} characters):**\n")
    w(box(d1))
    w("\n**OFFSET:**\n")
    w(box("1"))
    w("\n**COMMENTS:**\n")
    w(box(
        "The n-th antidiagonal d_1(n), d_2(n-1), ..., d_n(1) is row n of the triangle A036261 read backwards. It consists of the n terms that are added to the triangle of absolute differences when prime(n+1) is appended to the first n primes, starting with the gap d_1(n) = prime(n+1) - prime(n).\n"
        "Gilbreath's conjecture (d_n(1) = 1 for all n >= 1) is equivalent to a(n) < n for all n >= 1, because d_n(1) is odd.\n"
        "A402424(n) = max(a(1), ..., a(n)). The records of this sequence are listed in ANEW4 and their indices in A001549.\n"
        f"Large values arise at large prime gaps prime(n+1) - prime(n), e.g., a(30) = 8 for the gap 127 - 113 = 14, and a({m_last}) = {rg[last_gap_n - 1]} for the record gap {G[last_gap_n - 1]} after the prime {P[last_gap_n - 1]}. See ANEW2 for the record gaps."))
    w("\n**FORMULA:**\n")
    w(box(
        "a(n) = n + 1 - j, where j is the position of the first term > 2 in row n of A036261, and a(n) = 0 if that row has no term > 2.\n"
        "A402424(n) = max_{1<=i<=n} a(i)."))
    w("\n**EXAMPLE:**\n")
    w(box(
        "The triangle of absolute differences begins\n"
        "  k=1:  1, 2, 2, 4, 2, 4, 2, 4, 6, 2, ...\n"
        "  k=2:  1, 0, 2, 2, 2, 2, 2, 2, 4, 4, ...\n"
        "  k=3:  1, 2, 0, 0, 0, 0, 0, 2, 0, 2, ...\n"
        "  k=4:  1, 2, 0, 0, 0, 0, 2, 2, 2, 2, ...\n"
        "For n = 4 the antidiagonal is d_1(4), d_2(3), d_3(2), d_4(1) = 4, 2, 2, 1. Only the term in row 1 exceeds 2, so a(4) = 1.\n"
        "For n = 18 the antidiagonal is 6, 4, 0, 4, 2, 2, 0, 0, 0, 0, 2, 2, 0, 0, 2, 2, 0, 1. The last term > 2 is in row 4, so a(18) = 4.\n"
        "For n = 30 the antidiagonal starts with the gap 127 - 113 = 14 and is 14, 10, 8, 8, 8, 8, 6, 4, 2, 0, 2, 0, ..., 1. The last term > 2 is in row 8, so a(30) = 8."))
    w("\n**PROG:**\n")
    w(box(
        f"(PARI) a(n) = my(v=primes(n+1), r=0); for(k=1, n, v=abs(v[2..#v]-v[1..#v-1]); if(v[#v]>2, r=k)); r \\\\ {SIG}, {DATE}\n"
        f"(PARI) lista(N) = my(v=primes(N+1), a=vector(N)); for(k=1, N, v=abs(v[2..#v]-v[1..#v-1]); if(vecmax(v)<=2, break); for(i=1, #v, if(v[i]>2, a[i+k-1]=k))); a \\\\ first N terms; {SIG}, {DATE}\n"
        "(Python)\n"
        "from itertools import count\n"
        "def ANEW1_list(N): # first N terms\n"
        "    P, q = [], 2\n"
        "    while len(P) <= N:\n"
        "        if all(q % p for p in P if p*p <= q): P.append(q)\n"
        "        q += 1\n"
        "    a, v = [0]*(N+1), P\n"
        "    for k in count(1):\n"
        "        v = [abs(x-y) for x, y in zip(v, v[1:])]\n"
        "        if max(v, default=0) <= 2: break\n"
        "        for i, t in enumerate(v):\n"
        "            if t > 2: a[i+k] = k\n"
        f"    return a[1:] # {SIG}, {DATE}"))
    w("\n**CROSSREFS:**\n")
    w(box("Cf. A000040, A000232, A001223, A001549 (indices of records), A036261, A036262, A036277, A089582, A213014, A393110, A402424 (running maximum), ANEW2, ANEW4 (records)."))
    w("\n**KEYWORD:**\n")
    w(box("nonn,easy"))
    w("\n**REFERENCES:**\n")
    w(box("R. K. Guy, Unsolved Problems in Number Theory, 3rd ed., Springer, 2004, Section A10."))
    w("\n**LINKS:**\n")
    w(box(
        f'{SIG}, <a href="/ANEW1/bNEW1.txt">Table of n, a(n) for n = 1..{len(anti)}</a>\n'
        'A. M. Odlyzko, <a href="https://doi.org/10.1090/S0025-5718-1993-1182247-7">Iterated absolute values of differences of consecutive primes</a>, Math. Comp. 61 (1993), 373-380.\n'
        'Eric Weisstein\'s World of Mathematics, <a href="https://mathworld.wolfram.com/GilbreathsConjecture.html">Gilbreath\'s Conjecture</a>.\n'
        '<a href="/index/Pri#gaps">Index entries for primes, gaps between</a>'))
    w("\n**AUTHOR:**\n")
    w(box(f"{SIG}, {DATE}"))
    cert_note = (f"a(1)-a({ncert}) are certain: they belong to primes below {bound(X)}, where no row beyond row {MAXROW} has a term > 2 (see A000232), so only rows up to {MAXROW} had to be examined. ")
    w(f"""
---

## 7. New sequence `ANEW2`: depth at the record prime gaps

`ANEW1` evaluated at the record prime gaps (A005669). It needs only the primes just before each gap,
but a term is certain only where Gilbreath's conjecture has been verified, because a term > 2 far
down the antidiagonal cannot be excluded locally. Not in OEIS (searched by terms 2026-12-05).

Certified now: n = 1..{ncert} (record gaps below {bound(X)}). {pending_text}
All 80 record gaps below 2^64 with their status are in `{OUT}/maxgap_depth.txt` (columns: n, prime, gap, depth).

- [ ] allocate an A-number and replace `ANEW2` everywhere in this file
- [ ] upload `{OUT}/bnew2_record_gap_depth.txt` as the b-file (n = 1..{ncert}; rename to b<number>.txt)

**NAME:**
""")
    w(box("a(n) = ANEW1(A005669(n)): the last row of Gilbreath's triangle that has a term > 2 on the antidiagonal ending at the n-th record prime gap, or 0 if there is no such row."))
    w(f"\n**DATA ({n2} terms, {len(d2)} characters):**\n")
    w(box(d2))
    w("\n**OFFSET:**\n")
    w(box("1"))
    w("\n**COMMENTS:**\n")
    w(box(
        "Let m = A005669(n), so that prime(m+1) - prime(m) = A005250(n) is the n-th record prime gap, and let d_0(i) = prime(i), d_k(i) = |d_{k-1}(i) - d_{k-1}(i+1)|. Then a(n) is the largest k with d_k(m-k+1) > 2. The term d_k(m-k+1) depends only on prime(m-k+1), ..., prime(m+1).\n"
        f"A record gap g starts a wedge of large terms in the triangle A036261 whose left edge is this antidiagonal; a(n) is the row in which a term > 2 occurs on that edge for the last time. Often a(n) is a large fraction of g, e.g., a(55) = {rg[54]} for g = 674 and a(57) = {rg[56]} for g = 766 (the gaps behind A393110(13) = 635 and A393110(14) = 693), but it can be much smaller, e.g., a(53) = {rg[52]} for g = 602.\n"
        + cert_note +
        f"For n = {ncert + 1}..80 the last row up to row {ROWS_BEYOND} with a term > 2 on the antidiagonal is {later}; these are a({ncert + 1})-a(80) unless one of those antidiagonals has a term > 2 beyond row {ROWS_BEYOND}.\n"
        f"For n = {n65} (the gap {G[n65 - 1]} after the prime {P[n65 - 1]}) the antidiagonal still has a term > 2 in row {rg[n65 - 1]}: the edge outlives the size of the gap, and A402424 is not bounded by the largest prime gap."))
    w("\n**EXAMPLE:**\n")
    w(box(
        "The 6th record gap is 14 = 127 - 113 = prime(31) - prime(30), so m = A005669(6) = 30. The antidiagonal d_1(30), d_2(29), ..., d_30(1) is 14, 10, 8, 8, 8, 8, 6, 4, 2, 0, 2, 0, 2, 2, 0, 0, 2, 0, 0, 0, 2, 2, 0, 2, 2, 0, 2, 0, 2, 1. Its last term > 2 is in row 8, so a(6) = 8."))
    w("\n**PROG:**\n")
    w(box(
        "(PARI) \\\\ depth(p) for p = A002386(n); looks at the antidiagonal down to row L+1, so L must exceed the result\n"
        f"depth(p, L=4000) = {{ my(q=List([nextprime(p+1), p]), g, r=0); while(#q<=L+1 && q[#q]>2, listput(q, precprime(q[#q]-1))); q=Vecrev(Vec(q)); g=q[2..#q]-q[1..#q-1]; for(k=1, #g, if(g[#g]>2, r=k); if(#g==1, break); g=abs(g[2..#g]-g[1..#g-1])); r }} \\\\ {SIG}, {DATE}"))
    w("\n**CROSSREFS:**\n")
    w(box("Cf. A000232, A001549, A002386, A005250, A005669, A036261, A393110, A402424, ANEW1."))
    w("\n**KEYWORD:**\n")
    w(box("nonn,hard,more"))
    w("\n**REFERENCES:**\n")
    w(box("R. K. Guy, Unsolved Problems in Number Theory, 3rd ed., Springer, 2004, Section A10."))
    w("\n**LINKS:**\n")
    w(box(
        f'{SIG}, <a href="/ANEW2/bNEW2.txt">Table of n, a(n) for n = 1..{ncert}</a>\n'
        'A. M. Odlyzko, <a href="https://doi.org/10.1090/S0025-5718-1993-1182247-7">Iterated absolute values of differences of consecutive primes</a>, Math. Comp. 61 (1993), 373-380.\n'
        '<a href="/index/Pri#gaps">Index entries for primes, gaps between</a>'))
    w("\n**AUTHOR:**\n")
    w(box(f"{SIG}, {DATE}"))
    w(f"""
---

## 8. New sequence `ANEW3` (optional): depth of the first 10^n prime gaps

The companion of A393110, which takes the primes below 10^n; this one takes the first 10^n gaps.
If you would rather not add a sequence for it, the a(10^j) comment in section 5 carries the same data.
Not in OEIS (searched by terms 2026-12-05).

- [ ] allocate an A-number and replace `ANEW3` everywhere in this file
- [ ] no b-file needed ({len(pow10)} terms; they are also in `{OUT}/bnew3_depth_at_powers_of_ten.txt`)

**NAME:**
""")
    w(box("a(n) = A402424(10^n): the last row of the triangle of absolute differences of the first 10^n + 1 primes that contains a term > 2."))
    w(f"\n**DATA ({n3} terms):**\n")
    w(box(d3))
    w("\n**OFFSET:**\n")
    w(box("1"))
    w("\n**COMMENTS:**\n")
    w(box(
        "a(n) + 1 is the number of iterations of absolute differences that take the first 10^n + 1 primes to a row consisting of 1 followed by 0's and 2's (the depth G(10^n + 1) in the sense of A393110).\n"
        f"a(n) = max{{k : k + A000232(k) <= 10^n}}. The terms were obtained from A000232(k) for k <= {MAXROW}, which is known from all primes below {bound(X)}."))
    w("\n**EXAMPLE:**\n")
    w(box("For n = 1, the first 11 primes 2, 3, ..., 31 have the differences 1, 2, 2, 4, 2, 4, 2, 4, 6, 2, then 1, 0, 2, 2, 2, 2, 2, 2, 4, then 1, 2, 0, 0, 0, 0, 0, 2. The second row is the last one with a term > 2, so a(1) = 2."))
    w("\n**PROG:**\n")
    w(box(f"(PARI) a(n) = my(v=primes(10^n+1), k=0, r=0); while(#v>1, v=abs(v[2..#v]-v[1..#v-1]); k++; if(vecmax(v)>2, r=k)); r \\\\ practical for n <= 4; {SIG}, {DATE}"))
    w("\n**CROSSREFS:**\n")
    w(box("Cf. A000232, A001549, A393110, A402424."))
    w("\n**KEYWORD:**\n")
    w(box("nonn,hard,more"))
    w("\n**LINKS:**\n")
    w(box('A. M. Odlyzko, <a href="https://doi.org/10.1090/S0025-5718-1993-1182247-7">Iterated absolute values of differences of consecutive primes</a>, Math. Comp. 61 (1993), 373-380.'))
    w("\n**AUTHOR:**\n")
    w(box(f"{SIG}, {DATE}"))

    # the example of section 9 quotes rows 1..9
    if [f[k] for k in range(1, 10)] != [4, 10, 17, 18, 30, 30, 30, 30, 34] or new4[:5] != [1, 2, 3, 4, 8] or anti[29] != 8:
        fail("the example of the record depths does not fit the data")
    ex_cols = ", ".join(str(a36277[k]) for k in range(1, 10))
    ex_anti = ", ".join(str(f[k]) for k in range(1, 10))
    w(f"""
---

## 9. New sequence `ANEW4`: the depth after each increase

The values that go with A001549: A001549 says where the depth of the triangle increases, this
sequence says to what. They are also the records of `ANEW1`, and the k with A000232(k+1) >= A000232(k).
Not in OEIS (searched 2026-12-06 by terms, also as a(n) + 1, and by the primes at which the increases happen).

- [ ] allocate an A-number and replace `ANEW4` everywhere in this file
- [ ] upload `{OUT}/bnew4_record_depths.txt` as the b-file (n = 1..{len(new4)}; rename to b<number>.txt)

**NAME:**
""")
    w(box("Distinct positive values of A402424; equivalently, numbers k such that A000232(k+1) >= A000232(k)."))
    w(f"\n**DATA ({nn4} terms, {len(dn4)} characters):**\n")
    w(box(dn4))
    w("\n**OFFSET:**\n")
    w(box("1"))
    w("\n**COMMENTS:**\n")
    w(box(
        f"Append the primes one at a time and form their triangle of absolute differences (A036261). The last row that contains a term > 2 moves down for the n-th time when prime(A001549(n) + 1) is appended, and a(n) is the row it reaches then: A402424(m) = a(n) for A001549(n) <= m < A001549(n+1). The first of these primes are {rec_primes}.\n"
        "Equivalently, the records of ANEW1, whose indices are A001549.\n"
        "k is a term if and only if the first term > 2 of row k+1 lies on a later antidiagonal than the first term > 2 of row k, that is, if and only if A000232(k+1) >= A000232(k). (The number of that antidiagonal, k + A000232(k), is nondecreasing in k.)\n"
        f"a(n) - a(n-1) is the number of rows whose first term > 2 lies on antidiagonal A001549(n). With a(0) = 0, it is 1 for {steps.count(1)} of the first {len(new4)} terms. The largest step among them is a({n_big}) - a({n_big - 1}) = {max(steps)}: rows {big_lo} to {big_hi} have their first term > 2 on the same antidiagonal, and the largest of the prime gaps on which these {max(steps)} terms depend is {big_gap}.\n"
        "For N >= 5, the depth G(N) of the first N primes in the sense of A393110 is A402424(N-1) + 1, so it takes exactly the values a(n) + 1; in particular, A393110(j) - 1 is a term for j >= 2.\n"
        f"a({len(new4)}) = {MAXROW} is the last term that the primes below {bound(X)} determine: A001549({len(new4) + 1}) > {PI - 1} = {pi_expr} - 1."))
    w("\n**FORMULA:**\n")
    w(box(
        "a(n) = A402424(A001549(n)).\n"
        "a(n) = max{k : k + A000232(k) = A001549(n)}.\n"
        "a(n) = ANEW1(A001549(n))."))
    w("\n**EXAMPLE:**\n")
    w(box(
        "The triangle of absolute differences of the primes begins\n"
        "  k=1:  1, 2, 2, 4, 2, 4, 2, 4, 6, 2, ...\n"
        "  k=2:  1, 0, 2, 2, 2, 2, 2, 2, 4, 4, ...\n"
        "  k=3:  1, 2, 0, 0, 0, 0, 0, 2, 0, 2, ...\n"
        "  k=4:  1, 2, 0, 0, 0, 0, 2, 2, 2, 2, ...\n"
        f"The first term > 2 of rows 1, 2, ..., 9 is in column {ex_cols} (A036277), hence on antidiagonal {ex_anti}. Rows 5, 6 and 7 are not terms, because the next row has its first term > 2 on the same antidiagonal, so the sequence begins {', '.join(str(v) for v in new4[:5])}.\n"
        "In terms of the primes: when 127 = prime(31) is appended to the first 30 primes, the gap 127 - 113 = 14 puts a term > 2 into each of the rows 1 to 8, and the rows 5 to 8 had none before. So the depth goes from a(4) = 4 to a(5) = 8."))
    w("\n**PROG:**\n")
    w(box(f"(PARI) lista(N) = my(v=primes(N+1), f=List(), j); while(#v>1, v=abs(v[2..#v]-v[1..#v-1]); j=0; for(i=1, #v, if(v[i]>2, j=i; break)); if(!j, break); listput(f, #f+j)); select(k->k==#f || f[k+1]>f[k], [1..#f]) \\\\ the terms a(n) with A001549(n) <= N; {SIG}, {DATE}"))
    w("\n**CROSSREFS:**\n")
    w(box("Cf. A000232, A001549 (where each value is first taken), A036261, A036262, A036277, A393110, A402424, ANEW1 (this sequence lists its records)."))
    w("\n**KEYWORD:**\n")
    w(box("nonn"))
    w("\n**LINKS:**\n")
    w(box(
        f'{SIG}, <a href="/ANEW4/bNEW4.txt">Table of n, a(n) for n = 1..{len(new4)}</a>\n'
        'A. M. Odlyzko, <a href="https://doi.org/10.1090/S0025-5718-1993-1182247-7">Iterated absolute values of differences of consecutive primes</a>, Math. Comp. 61 (1993), 373-380.\n'
        '<a href="/index/Ge#Gilbreath">Index entries for sequences related to Gilbreath conjecture and transform</a>\n'
        '<a href="/index/Pri#gaps">Index entries for primes, gaps between</a>'))
    w("\n**AUTHOR:**\n")
    w(box(f"{SIG}, {DATE}"))

    text = "".join(S)
    with open(MD, "w") as fo:
        fo.write(text)
    print(f"{MD} written: primes below {bound(X)}, rows 1..{MAXROW}, {len(a1549)} depth increases (record depths up to {new4[-1]}), {ncert} certified record gaps, "
          f"A393110 confirmed to a({conf_n}){' plus ' + new_names + ' (new to OEIS)' if new393110 else ''}; "
          f"depth <= largest gap for all n <= pi-1: {bound_ok}{'' if bound_ok else f' (exceeded in {len(over)} range(s), first at n = {over[0][0]})'}; last record gap on its own antidiagonal: n = {last_gap_n}, rows {rows[0]}..{rows[-1]}; "
          f"deepest rows {rows_end[0]}..{MAXROW} are due to {end_gap}")


if __name__ == "__main__":
    main()
