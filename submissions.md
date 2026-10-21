# OEIS submissions — status as of 2026-10-19

Cross-check of every sequence touched by the tools in `~/src/math/`
(`A057330/cchain`, `A119291/pdigits`) against the live OEIS entries,
re-verified 2026-10-19.

Legend: 🔴 **submit now** (value ready, missing from OEIS) · 🟡 **nearly
ready** (one check remains) · 🟢 **done** (published) · 🔵 **future**
(needs compute) · ⚪ **nothing to do**

## Summary

| | Sequence | Term | Value | OEIS now |
|---|----------|------|-------|----------|
| 🔴 | A057330 | a(17) | 8058978143544782179441 | 16 terms, untouched since Apr 2023 |
| 🔴 | A005603 | a(17) | 8058978143544782179441 | 16 terms |
| 🔴 | A057331 | a(16) | 2759832934171386593519 | 16 terms |
| 🟡 | A057331 | a(17) | 776208125345634679522109 | — (same entry) |
| 🟢 | A119291–A119300 | a(13)–a(15) | (30 terms) | all published, credited Jeff Sponaugle |
| 🟢 | A005602 | a(17)–a(18) | — | published Aug 2026 (Jonathan Pappas) |
| 🔵 | A119291–A119300 | a(16) | needs N=16 run | 15 terms each |
| ⚪ | A091634–43, A119290, A006988, A006880 | — | verification refs only | current |

---

## 🔴 Submit now — Cunningham chain family

All stem from Nenad Micic's March 2026 results on Dirk Augustin's records
page (http://primerecords.dk/Cunningham_Chain_records.htm), which OEIS has
not absorbed (re-checked 2026-10-19). Credit Micic as discoverer; our
`cchain` tool independently verified every chain (50-round BPSW per member).

### 🔴 A057330 a(17) = 8058978143544782179441
Smallest prime starting a 2nd-kind Cunningham chain of length >= 17.
- Found AND proven minimal by Nenad Micic, 2026-03-06 (records page,
  Part 2 + NEWSFLASH). 22 digits.
- Our check (`cd ~/src/math/A057330 && ./cchain --verify 8058978143544782179441`):
  m_0..m_16 all prime, m_17 composite — length exactly 17.
- Suggested %E: `a(17) found and proved minimal by Nenad Micic, Mar 06 2026.`

### 🔴 A005603 a(17) = 8058978143544782179441
Smallest prime starting a COMPLETE 2nd-kind chain of length n — same chain.
- Completeness verified by us: forward m_17 composite; backward
  (p+1)/2 = 4029489071772391089721 composite. Minimality: any complete
  length-17 chain is a length->=17 chain, and Micic proved this is the
  smallest of those.
- A 2018 editor note on the entry already invites terms from Augustin's
  page, so this should sail through review.

### 🔴 A057331 a(16) = 2759832934171386593519
Smallest p whose first 16 iterates of x->2x+1 are all prime
(= 1st-kind chain of length >= 17).
- = A005602(17), already in OEIS (Wroblewski's chain, proven minimal by
  Micic Mar 2026). We verified 2026-10-03: length exactly 17.
- OEIS precedent on this entry is literally "added from A005602" — use the
  same phrasing.

## 🟡 Nearly ready

### 🟡 A057331 a(17) = 776208125345634679522109
- = A005602(18) (added by Jonathan Pappas, Aug 2026). Chain verified by us
  2026-10-03: length exactly 18, so the first 17 iterates are prime.
- **Remaining check before submitting**: confirm A005602's a(18) rests on a
  proven-minimal complete CC18 of the 1st kind (inspect that entry's
  links/history or Augustin's page for the proof claim). If it does,
  submit together with a(16) above.

---

## 🟢 Done — published

### A119291–A119300 (digit d in first 10^n primes), a(13)–a(15)
All ten at 15 terms. a(13)–a(14) credited "_Jeff Sponaugle_, Aug 20 2026";
a(15) "_Jeff Sponaugle_, Sep 20 2026". Reports: `A119291/report13.txt`,
`report14.txt` (a(15) ran on the other machine).
Optional polish: upload explicit b-files (n = 1..15) where missing.

### A005602 (complete 1st-kind chains), a(17)–a(18)
Added by Jonathan Pappas, Aug 22 2026 — done by others. (Entry last
touched Oct 10 2026, editorial only.)

---

## 🔵 Future — needs compute

### A119291–A119300 a(16): the N=16 campaign
First 10^16 primes, sieve to ~3.95e17. Tooling ready: `pdigits -n 16 -s 12`,
multi-machine `--chunk-min/--chunk-max` split, `--benchmark` for planning.
~180 days solo on the M1 Max (0.656 Gprimes/s); laptop + other machine +
DGX Sparks (CPU) plausibly ~6 weeks. Last N with the independent A119290
digit-sum check.

### Out of reach (recorded so we don't re-derive this)
- A057330/A005603 a(18): needs smallest CC2nd >= 18 proven minimal; only
  unproven candidates (~1.17e26) exist.
- A091634–A091643 beyond n=19: needs prime enumeration to 10^20
  (~30 core-years of sieving).

---

## ⚪ Nothing to do — verification references

| Sequence | State | Our relationship |
|----------|-------|------------------|
| A091634..A091643 | 19 terms each | re-verified n=1..15 by our runs |
| A119290 | 22 terms (analytic) | independent check of our new terms |
| A006988 | known to n=18 | boundary check |
| A006880 | known far beyond 10^18 | sieve-integrity check |

---

## Submission mechanics

- Draft edits at https://oeis.org/ (login required), one sequence per edit.
- Cunningham terms: cite Augustin's records page as reference, credit Micic
  in %E, mention independent verification (BPSW, 50 rounds). For an
  announcement-grade check, certify members with PARI/GP `isprime`
  (an actual proof at 22–28 digit sizes).
- A057331 terms are derivations from A005602 — note exactly that, matching
  the entry's prior %E lines.
