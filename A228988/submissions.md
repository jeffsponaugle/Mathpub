# OEIS submissions — status & remaining actions

Cross-check of `pi_missing` scan results against the live OEIS entries, as of
**2026-10-19**. Scans completed: first 1.03×10^13 digits (Sep 2026) and first
10^14 digits (Oct 2026) of Pi.

**Legend:** 🟢 done, in OEIS · 🔴 update still needed · 🟡 optional / future
opportunity

## Status at a glance

| Sequence | Definition | OEIS now ends at | Status |
|---|---|---|---|
| [A228988](https://oeis.org/A228988) | smallest missing number in first 10^n digits of Pi | a(14) = 1000000002616 *(Oct 17)* | 🟢 terms current · 🔴 no b-file |
| [A260627](https://oeis.org/A260627) | largest n-digit number missing in first 10^n digits | a(14) = 99999999999998 *(Oct 18)*, a(11) typo fixed *(Oct 18)* | 🟢 terms current · 🔴 no b-file |
| [A153221](https://oeis.org/A153221) | k at position k−3 | a(13) = 11576487652765, bound a(14) > 9.9999·10^13 *(Oct 16)* | 🟢 terms + bound current · 🔴 no b-file |
| [A153223](https://oeis.org/A153223) | k at position k−4 | a(15) = 64235541373067, bound a(16) > 9.9999·10^13 *(Oct 16)* | 🟢 terms + bound current · 🔴 no b-file |
| [A153224](https://oeis.org/A153224) | k at position k−5 | a(10) = 5667529025936 *(Sep 19)* | 🔴 **missing the 10^14 search-bound comment** · 🔴 no b-file |
| [A057679](https://oeis.org/A057679) | k at position k ("3" = first digit) | a(9) = 96260601090786, bound a(10) *(Oct 16)* | 🟢 current |
| [A057680](https://oeis.org/A057680) | k at position k ("3" = position 0) | a(10) = 80621606055623, bound a(11) *(Oct 16)* | 🟢 current |
| [A064810](https://oeis.org/A064810) | k at position k (post-decimal, 0-based) | a(14) = 96496084321447, bound a(15) *(Oct 16)* | 🟢 current |
| [A228989](https://oeis.org/A228989) | A228988 analog for **e** | a(9) *(2023, not ours)* | 🟡 extendable with an e digit file |
| [A228990](https://oeis.org/A228990) | A228988 analog for **phi** | a(8) *(2020, not ours)* | 🟡 extendable with a phi digit file |

All Pi results from both scans are now in OEIS and credited to _Jeff
Sponaugle_ — including the A260627 a(8) = 99999991 correction (Aug 29) and
the a(11) = 99999999998 typo fix (Oct 18). The remaining work is below.

## 🔴 1. A153224: add the search-bound comment

A153224 is the **only one of the six self-locating entries without an
Oct 2026 search bound** — it got no new term from the 10^14 run (its a(11)
simply doesn't occur yet), but the negative result is itself submittable and
matches what its five siblings received on Oct 16:

```
%C A153224 a(11) > 9.9999*10^13. - Jeff Sponaugle, Oct 2026
```

Without it, the entry looks unsearched beyond 10^13.

## 🔴 2. b-files — still none on the five main entries

A b-file is `n a(n)` per line, uploaded as `b<Anumber>.txt` via an edit.
Current contents, reflecting all accepted terms:

**b228988.txt**
```
1 0
2 12
3 103
4 1001
5 10000
6 14523
7 106945
8 1001823
9 10007363
10 100023783
11 1000020346
12 10000031203
13 100000070502
14 1000000002616
```

**b260627.txt**
```
1 8
2 96
3 997
4 9997
5 99997
6 999997
7 9999997
8 99999991
9 999999998
10 9999999999
11 99999999998
12 999999999998
13 9999999999998
14 99999999999998
```

**b153221.txt** — 1–13: 51, 875, 62843, 242424, 4308765, 9710721, 24747689,
126987778, 44159961449, 73514522243, 249973441618, 4819181870297,
11576487652765.
**b153223.txt** — 1–15: 9, 233, 1614, 9218, 27755974, 81259258, 120526011,
238732548, 651265325, 783609697, 4927138295, 29478491757, 6885005566681,
9029718698652, 64235541373067.
**b153224.txt** — 1–10: 26, 32, 41, 86, 2799, 469113068, 2544423437,
7730967174, 870163762036, 5667529025936.

(A057679/A057680/A064810 also lack b-files; same trivial format if you want
to cover the whole family.)

## 🟡 3. Optional entry enrichments

- **Digit-source `%H` link** on A228988, A260627, and the three A15322x
  entries. The classic trio already links Google's 50-trillion-digit page;
  your entries cite nothing newer than Trüb's 22.4T (A228988) or nothing at
  all. A link to the digit source used for the 10^13/10^14 scans brings them
  to parity.
- **A260627 `%C` evidence comment** for the a(8) correction (99999992
  occurs at position 3389380; 99999991 first occurs at position 209136149),
  so nobody re-reports a discrepancy against pre-2026 literature.
- **Search-bound comments on A228988/A260627** (a(15) needs 10^15 digits) —
  less standard for these since the definition makes the bound obvious, so
  genuinely optional.

## 🟡 4. Future submission opportunities

- **"k at position k−2"** — the one missing offset between the classic trio
  (k, under three conventions) and your k−3/k−4/k−5 family has **no OEIS
  entry**; a new-sequence submission would complete the family. The scan
  data for it is one more `g_selfseq[]` entry (offset +2) in a future run.
- **A228989 (e)** — ends at a(9); a y-cruncher run of e to 10^12–10^13
  digits plus one `pi_missing` pass adds 3–4 terms. **A228990 (phi)** —
  ends at a(8), same story.
- **"Largest n-digit missing" analogs for e/phi** (A260627-style) do not
  exist — candidate new sequences from the same `-L` pass.
- **Pi at 10^15**: a(15) of A228988/A260627 needs 10^15 digits (~1 PB of
  file, ~2.5×10^12-wide bit array ≈ 310 GB with `-m 2.5e12`). Storage and
  wall time, not memory, are the blockers — one for the record books rather
  than the calendar.

## Evidence appendix (for referee questions)

- Tool: `pi_missing.c` (this repo) — single-pass bit-array scan; windows
  never cross the boundary they are counted for; refuses to answer rather
  than guess when a tracking limit saturates; checkpointed runs verified
  bit-identical to uninterrupted ones.
- Verification: reproduces every previously known term of all eight Pi
  sequences; digit data cross-checked byte-for-byte against an independent
  Chudnovsky binary-splitting computation (first 10^7 digits); key claims
  re-verified with independent substring search (`grep`, `pifind`).
- A260627(8) correction evidence: `99999992` at position 3389380;
  `99999991` absent before position 209136149; `99999993`–`99999999` all
  present within the first 10^8 digits (first occurrences at 1722776,
  14593770, 36356643, 20202676, 78088568, 15256174, 36356642).
- A260627(11) fix evidence: the run output reads `A260627(11) =
  99999999998` (11 digits, = 10^11 − 2), reproduced on two machines and two
  digit files; a(n) is by definition an n-digit number.
- Self-locating matches carry their positions in the run logs, each
  satisfying position = k − offset exactly.
