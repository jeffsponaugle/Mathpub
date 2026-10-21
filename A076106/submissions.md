# OEIS submissions — Pi prime search family

Status as of the live OEIS check on **2026-10-19**. (Entries unchanged since
the previous check on 2026-10-03: A076106 rev 22 and A076130 rev 30, both
last edited 2026-08-29.)

Legend: ✅ done / in OEIS · 🔴 still to do · 🟡 blocked on other work ·
⚪ optional / speculative

## Dashboard

| # | Item | Target | Status |
|---|------|--------|--------|
| 1 | Terms a(8)–a(11) | A076106 + A076130 | ✅ approved Aug 29 2026 |
| 2 | Verification a-files | A076106 + A076130 | ✅ linked |
| 3 | a(12)-estimate comments | A076106 + A076130 | ✅ in both |
| 4 | b-files for the main pair | A076106 + A076130 | ✅ not needed (by design) |
| 5 | C program upload | A076106 (+ link from A076130) | 🔴 TODO |
| 6 | b076129.txt, n = 1..250 | A076129 | 🔴 TODO |
| 7 | Extend b-files past n=250 | A076094 + A076129 | ⚪ optional |
| 8 | a(12) term | A076106 + A076130 | 🟡 blocked: parallel scan, then ~26T-digit run |
| 9 | e / sqrt(2) analogs (new sequences) | new A-numbers | ⚪ speculative |

## ✅ Done — verified present in OEIS

**Terms.** Both entries carry all eleven terms, matching our computed values
exactly:
- A076106: `..., 43927427, 342263843, 7530425897, 70676925127`
- A076130: `..., 1541659153, 20252853413, 238602469714, 2192839682323`

**Credits and supporting material.** Both entries have the extension line
"a(8)-a(11) from _Jeff Sponaugle_, Aug 29 2026", the comment "a(12)
estimated to need ~26 trillion digits of Pi", and the link "Jeff Sponaugle,
Verification for a(8)-a(11)" (a076106.txt / a076130.txt).

**b-files for A076106/A076130: intentionally none.** At 11 terms the
OEIS-synthesized b-file suffices; explicit b-files duplicating the data
lines are discouraged. No action — listed here so it isn't mistaken for a
gap.

## 🔴 TODO #5 — C program upload (easy, minutes)

Still absent as of 2026-10-19: both entries' PROG sections carry only the
2021 Python program (in-memory `str.find` per prime — impractical beyond
about a(6)). Our `a076106.c` is what actually produced a(8)–a(11).

Action: on A076106's edit form, upload `a076106.c` as an a-file (it will
be served as e.g. `/A076106/a076106_1.c.txt`), add a LINKS line

    Jeff Sponaugle, <a href="/A076106/a076106_1.c.txt">C program</a>

and a PROG line `(C) See Links section.` Then add the same LINKS line to
A076130 (pointing at the A076106 copy — no second upload needed).
Attached a-files are preferred over external (GitHub) links, which rot.

## 🔴 TODO #6 — b076129.txt for n = 1..250 (an evening)

Still absent as of 2026-10-19 (A076129 untouched since 2019). The
asymmetry: A076094 (first n-digit prime in Pi) has Sean A. Irvine's b-file
to n=250, but its position pair A076129 has no b-file and only 64 terms.

Action: compute positions 1..250 matching Irvine's primes (scan the first
few thousand digits of Pi; use a *provable* primality test — Pari/GP
`isprime`, not a bare pseudoprime test, since candidates reach 250 digits).
Upload as `b076129.txt`, one `n a(n)` pair per line:

    1 4
    2 2
    3 7
    ...

Cross-check each position against Irvine's b076094.txt before submitting.

## ⚪ Optional #7 — extend A076094 + A076129 past n=250

Matching b-files to n=500 are routine (APR-CL/ECPP proofs of ~500-digit
numbers). Natural companion to #6 if the editors welcome it.

## 🟡 Blocked #8 — a(12): the flagship open item

Our estimate comment (~26T digits) is already in both entries; the term
itself needs the run:

1. **Prerequisite (not started):** parallel scan — worker blocks + ordered
   commit thread, est. 8–15× over the current single-threaded
   ~12M digits/s. Without it the run is ~25 days; with it, ~2–3 days.
2. **Run:** `-n 12` needs ~280 GB RAM (fits the >1TB servers) and an
   expected ~26T digits (the 100T file covers it; ~40T for 99% certainty).
3. **Submit:** a(12) + position to both entries; replace our estimate
   comments with the result; keep keyword `more` (a(13) would need
   ~3×10^14 digits — out of reach).

## ⚪ Speculative #9 — analogs for other constants

No OEIS sequence exists for "latest-appearing n-digit prime in the digits
of e" (or sqrt(2), phi) — re-confirmed by search on 2026-10-03. Our tool
runs on any digit stream, so each constant yields a value+position pair of
new sequences, computable through n≈9–10 in about a day per constant.
Caveat: editors can be lukewarm on same-idea-different-constant
submissions; propose with substantive terms, not just n≤5.

## Checked — nothing for us to add

- **A036903 / A080597** (scan until all n-digit *strings* seen): already
  extended through n=13 (~2.9×10^14 digits) by others.
- **A047658** (initial k digits of Pi form a prime): large-number
  primality proving, a different problem.
