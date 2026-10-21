# OEIS A174862 — submission status

**Sequence:** [A174862](https://oeis.org/A174862): Smallest prime p such that the sum of the squares of primes up to p is a multiple of 10^n.

**Status (checked 2026-10-19):** the main edit is **live**. Revision #19 was approved on Oct 14 2026, 21:48 EDT, and includes a(13)–a(15). Nothing is pending (the [draft page](https://oeis.org/draft/A174862) shows no pending changes). A few optional items from the original draft were never submitted; they are marked 🔴 below, with ready-to-paste text.

| Mark | Meaning |
|---|---|
| 🟢 | Live in OEIS. Nothing to do. |
| 🟡 | Live, but different from the original draft. FYI or optional tweak. |
| 🔴 | Not in OEIS yet. Optional follow-up edit. |
| ⚪ | Field unchanged. Nothing to do. |

**New terms (all live 🟢):**

| n | a(n) | Σ_{prime q ≤ a(n)} q² mod 10^18 |
|---|---|---|
| 13 | 372023681252023 | 476700000000000000 (= 4767·10^14) |
| 14 | 372023681252023 | (same prime: its sum is divisible by 10^14) |
| 15 | 31808252495639657 | 597000000000000000 (= 597·10^15) |

---

## What happened on OEIS

| Rev | By | When (EDT, Oct 14 2026) | Change |
|---|---|---|---|
| #14 | Jeff Sponaugle | 11:44 | DATA (+3 terms), COMMENTS (search, verification, a(16) bound), PROG (PARI), EXTENSIONS |
| #15 | Jeff Sponaugle | 11:45 | Submitted for review, with the discussion note "Three new terms, a lower bound for a(16), and a PROG entry." |
| #16 | Michel Marcus | 11:49 | LINKS: both URLs changed from http to https |
| #17 | Michel Marcus | 11:49 | COMMENTS: "Lucy_Hedgehog" became "Lucy Hedgehog" (in OEIS text `_..._` marks an author name, so stray underscores get removed) |
| #18 | Michel Marcus | 11:50 | Back to "proposed" |
| #19 | Michael De Vlieger | 21:48 | **Approved** |

---

## Field-by-field status (live revision #19 vs. the original draft)

| | Field | Live in OEIS now | Still to do |
|---|---|---|---|
| 🟢 | **Data** | Ends with 372023681252023, 372023681252023, 31808252495639657 | — |
| 🟢 | **Comments** | Your comment is live, including `a(16) > 3.3*10^16`. It is shorter than the original draft, which also mentioned CPU and GPU segmented sieving and that the Lucy method does not enumerate primes. | — (fine as is) |
| 🟢 | **Programs: PARI** | Live, signed by you, Oct 14 2026 | — |
| 🟢 | **Extensions** | `a(13)-a(15) from _Jeff Sponaugle_, Oct 14 2026` | — |
| 🟢 | **Links** | Both links switched to https by the editor; both work | — |
| 🟡 | Links: forum URL/title | Still the old `showthread.php?t=13181` URL, which redirects, with the title "Sums of Squares". The thread is now `node/9585`, titled "Sums of all Squares". | Optional, low value. Only change it if you edit anyway. |
| 🔴 | **Example** | Only the original a(1) and a(2) examples | Add the two lines for a(13)=a(14) and a(15) (below) |
| 🔴 | **Programs: Python** | Not present | Add the tested sympy program (below) |
| 🔴 | **Crossrefs** | `Cf. A330308, A330309.` | Add A024450, the sum of squares of the first n primes (below) |
| 🔴 | Formula *(optional)* | None | Optional one-liner relating to A000040 and A024450 (below) |
| ⚪ | Keywords | `nonn,more,hard,changed` | Nothing. OEIS adds `changed` automatically after an edit and drops it later. Keep `more`, since a(16) is unknown. |
| ⚪ | Name, Offset, Author, References | Unchanged | — |

---

## 🔴 Optional follow-up edit (ready to paste)

**How:**
1. Log in at <https://oeis.org> and open [A174862](https://oeis.org/A174862).
2. Click **edit**.
3. Add the items below; leave every other field alone.
4. Paste the discussion note into the edit's discussion box.
5. Submit for review.

**Notes:**
- **Dates:** the new lines are dated Oct 19 2026. Change them to the day you actually submit.
- **Underscores:** use them only around your name (`_Jeff Sponaugle_`); they mark author links in OEIS.

### 🔴 EXAMPLE: append after the two existing lines

```
For a(13) = a(14) = 372023681252023, the sum of the squares of the primes up to 372023681252023 is congruent to 4767*10^14 (mod 10^18), so it is a multiple of 10^13 and 10^14 but not of 10^15.
For a(15) = 31808252495639657, the sum of the squares of the primes up to 31808252495639657 is congruent to 597*10^15 (mod 10^18).
```

### 🔴 PROG: append after the existing PARI line

This was tested as written: with sympy 1.14 it reproduces a(1)–a(6) in about 6 s.

```
(Python)
from sympy import nextprime
def A174862(n):
    p, s, m = 2, 4, 10**n
    while s % m:
        p = nextprime(p)
        s += p*p
    return p # _Jeff Sponaugle_, Oct 19 2026
```

### 🔴 CROSSREFS: replace the field

```
Cf. A024450, A330308, A330309.
```

If you also add the formula below, use `Cf. A000040, A024450, A330308, A330309.` instead.

### 🔴 FORMULA *(optional)*

```
a(n) = A000040(k) where k is the least index such that 10^n divides A024450(k).
```

### 🟡 LINKS *(optional; only if editing anyway)*

```
Mersenneforum, <a href="https://www.mersenneforum.org/node/9585">Sums of all Squares</a> puzzle, Mar 18 2010.
```

This replaces the first link; leave the Buhrow link as is.

### Discussion note for the follow-up

```
Adds examples for a(13)-a(15), a Python program, and a cross-reference to A024450 (sum of squares of the first n primes). Since the previous edit, the chained prefix sums of the search were also verified from scratch with a Lucy Hedgehog prime-sum computation at 3.326*10^16 (the end of the search), and a third independent implementation (CUDA, on different hardware) reproduced a(15).
```

---

## Verification record (for your files; not part of any submission)

These are the details behind the comment, in case an editor asks.

| Term / check | Result |
|---|---|
| a(13) = a(14) = 372023681252023 | Found by a GPU scan (M4 Max, Metal), range 7, 2026-10-12. CPU-only rescan of all of [2, p] (studio and M5 Pro) gave the same hits. Lucy from scratch: S(p) ≡ 476700000000000000 (mod 10^18). Miller-Rabin prime. |
| a(15) = 31808252495639657 | Found by a GPU scan (M5 Pro, Metal), range 635, 2026-10-14 06:59. The GPU range sum matched the studio CPU's separate range sum. CPU-only rescan of [3.176e16, p] on atom1: S(p) ≡ 597000000000000000, with all 22 hits matching. Parallel Lucy from scratch on atom2: S(p) ≡ 597000000000000000. Miller-Rabin prime. |
| Third implementation (after submission) | The tuned CUDA build on a DGX Spark rescanned all of range 635: same 22 hits, including a(15) with v = 15, and the exact chained range-end sum. |
| Whole chain (after submission) | Lucy from scratch at range boundaries 10^13, 3.176·10^16 and 3.326·10^16 (the end of the search) equals the chained sums exactly. That proves all 665 range sums, including ranges that were summed only once. |
| Range cross-checks | 539 ranges were summed twice (stand-alone sum vs. full scan, usually on different machines), with 0 disagreements. |
| Equidistribution | Below a(15), about 8.6·10^14 primes: 8620 prefix sums divisible by 10^11 (~8600 expected), 853 by 10^12 (~860), 102 by 10^13 (~86), 8 by 10^14 (~8.6), 1 by 10^15 (~0.86). |
| Search extent | Every prime below 3.326·10^16 was scanned, so a(16) > 3.3·10^16. |

Other primes in the scanned range whose prefix sum is divisible by 10^14:

```
1039870096090979, 1517615164972393, 10653303387112259, 13438253736228599, 14802050970966137, 24194334818387017
```

Code, logs and tools are in this folder ([README.md](README.md)). Hit lists and the coordinator log are on the studio in `~/A174862`.
