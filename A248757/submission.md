# A248757 / A105756: OEIS notes

Status as of 2026-11-09: nothing submitted. The a(19) search ran on
jeff-model1, jeff-model3 and jeff-model2 from Nov 3 to Nov 9 2026 and was
stopped (no hit) on Nov 9 at 21:46 UTC. Proven: **a(19) > 2139831**.
See README.md, "Search log", and results/ for the raw logs.

## 1. Editorial fixes (independent of the search)

Live entries checked 2026-11-09 (A248757 #23, approved Oct 31 2026;
A105756 #38, May 25 2026). Both are unchanged since 2026-11-03.

**A248757**

- `%E` reads "a(17) from _Shay Manor_, Oct 31 2026". The term added that
  day (revision #17) was a(18) = 642083. a(17) = 155957 was already in
  the entry (corrected by Falk Hüffner, May 25 2026). It should read:

      %E A248757 a(18) from _Shay Manor_, Oct 31 2026

- The comment "a(18) > 2*10^5." (Robert Price, 2014) is obsolete now that
  a(18) is known. Delete it; the new bound in section 2 supersedes it.

**A105756** (the same indices minus 3, Noe–Post indexing)

- DATA ends at a(17) = 155954. Add a(18) = 642083 − 3 = **642080**.
- Replace "a(18) > 2*10^5. - _Robert Price_, Oct 13 2014" with the new
  bound from section 2, or drop it.
- `%E` line: "a(18) from _Shay Manor_ (see A248757), Oct 31 2026".

Independent check (2026-11-03, gwprp/gwnum 30.19 on jeff-model1,
`runs/known_terms.log`): P(155957) is a base-3 PRP; P(642083)
(626,171 bits) is a base-3 PRP (FFT 2x32K, 606 s) and a base-5 PRP on
the next larger FFT (2x36K, 724 s).

## 2. New lower bound for a(19)

No new term. The search proves that P(n) is composite for every n in
[700000, 2139831], and Shay Manor's search covers n ≤ 7*10^5. Suggested
edits, one change set per entry. The new comment replaces Shay Manor's
"a(19) > 7*10^5" line; editors may prefer to keep both.

**A248757**

    %C A248757 a(19) > 2139831. - _Jeff Sponaugle_, Nov 09 2026

**A105756** (together with the section 1 fixes for this entry)

    %C A105756 a(19) > 2139828 (see A248757). - _Jeff Sponaugle_, Nov 09 2026

How it was checked (for the edit's notes field, if wanted):

- P(n) is odd only for n ≡ 4, 5 (mod 6). The other n were sieved with
  every prime q up to 10^10 for [7*10^5, 1.4*10^6), 5*10^10 for
  [1.4*10^6, 2*10^6), and 2*10^11 for [2*10^6, 3*10^6). The sieve is
  `a248757.c`, which runs the recurrence modulo q with SIMD and starts
  each window by Fiduccia's method; its selftest passes.
- That left 10,824 + 8,511 survivors below 2*10^6 and 1,870 in
  [2*10^6, 2139831]. Each got a base-3 Fermat test with gwnum 30.19
  (Prime95's FFT library, Montgomery reduction, roundoff checked on every
  squaring; the largest roundoff seen was 0.235). All were composite.
  The tester logs a 64-bit residue for each test. It was validated
  against GMP on 16 composites, and on P(12743), P(71807), P(155957)
  and P(642083) = a(18), which are PRPs.
- In all, 21,751 distinct n were tested (21,788 tests). This includes 546
  candidates above the bound, up to 2,224,054, all composite. Those do not
  cover a contiguous range.
