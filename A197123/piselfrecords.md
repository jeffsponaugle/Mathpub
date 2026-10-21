# piself records: what OEIS has, what we found, what it takes to extend

State as of 2026-10-14. OEIS data fetched 2026-10-13. Digit source: house1
`/scratch/ycd`, the Google 100T y-cruncher set. Blocks 0-835 are present now
(83.6T digits); the rest arrive about one block every 19 minutes, so all 100T
should be there around 2026-10-16.

`piself` 1.10.0 computes **58 OEIS sequences in one multithreaded pass**:

* 13 **hit** sequences: numbers that sit at the position they name.
* 45 **record** sequences: first occurrences of runs, prefixes and doubled
  blocks, digit counts, and the numbers missing from the first 10^n digits.

Two more, the dense pair A153225/6, are opt-in (`-m 100,1000`). The 10^14
results below come from 1.9.0, which had the first 53; the five added in
1.10.0 (A323036, A287994, A290977, A228988, A260627) have their own section and
have not yet been run past 1B digits. The order-dependent sequences that need a
table of everything seen are in the new tool `pitable`, at the end.

Everything below that says "verified" was checked twice: by `piself`, and by
reading the raw digits with `ycdtool` (the standalone ycd library, which shares
no code with piself's reader).

## Final result: the first 10^14 digits (2026-10-16)

The 1h55 top-up over positions 83600000000001..10^14 and the seam check
completed the search of every window inside the first 10^14 digits.

* **Top-up:** 2 new terms, about 1.9 expected. A057679 a(9) =
  96260601090786 is its first new term since 2013, and A064810 a(14) =
  96496084321447. It also reproduced the published A050287/A096762 a(14).
* **Seam:** no hits and no long runs across the 83.6T boundary.
* **Totals:** 22 new self-locating terms, 2 corrections, 10 derived terms,
  and a(13)-a(14) of A099291-A099300.
* **Bounds:** every other entry's bound rises to about 10^14 (stated as
  9.9999*10^13).

[submission.md](submission.md) is final.

## Result of the 83.6T run (2026-10-14)

The full scan of blocks 0-835 finished in 9:47:40. Every OEIS term below
8.36*10^13 was reproduced, except two OEIS errors: A049523 a(15) and A084144
a(15). [submission.md](submission.md) has every edit, with verified digits.

* **Hit sequences.** 12 new terms beyond the frontiers used below, against
  15.7 expected, which is well within chance:
  - A057680 a(10) and A064810 a(13), both past the 2020 5x10^13 bounds.
  - A153220 a(13), A153221 a(13), A153223 a(15).
  - A153227 a(13)-a(14), A153228 a(9).
  - A366830 a(8), A366831 a(10)-a(11).
  - A109514 a(8), its first 13-digit term.

  None for A057679, A109513 or A153224. With the 1T-test and 2025 terms, that
  makes 20 new terms in all.
* **Runs.** No runs of fourteen 2's, 3's or 4's below 8.36*10^13, and nothing
  else new. That fits a 2022 100T search having covered them.
* **Certain extensions:** A065593 a(10)-a(14), A084073 a(9)-a(13), and
  A099291-A099300 a(13).

The odds below are the pre-run estimates, kept for reference.

## Summary

* **New terms already in hand** (not on OEIS, verified):
  - A153220: 119539196694, 624015451225, 944411555024.
  - A153227: 781117981, 3798368934, 8629489856.
  - A153228: 998701890, 8692973146.
* **Certain extensions from the 83.6T run.** These need no luck: the values
  follow from other sequences, or are counts.
  - A065593 gets 5 terms (a(10)-a(14)). The 1T test already confirmed a(10)
    and a(11).
  - A084073 gets 5 terms (a(9)-a(13)). The 1T test already confirmed a(9) and
    a(10).
  - A099291-A099300 each get a(13). Each gets a(14) once the full 100T is
    present.
* **Expected further new terms** in the hit sequences: about 16 by 83.6T and
  18 by 100T, using the model at the end. The per-digit run sequences add a
  little: roughly a 40-50% chance each for runs of fourteen 2's or 4's, and
  about 25-35% for 3's. That is an upper bound, because Petukhov may already
  have searched 100T for these in 2022 (see the run section).
* **Corrections to send to OEIS:**
  - The A049523 comment "a(17) = 28642224609576" uses after-decimal indexing.
    In A049523's own convention (3 = index 1) it is **28642224609577**.
    A049522 was corrected for exactly this in Feb 2025; A049523's comment was
    missed. The full run will confirm the value.
  - A065593 and A084073 lag their companions (A081876 and A049522) by 5 terms
    each.

## Hit sequences (k found at the position k names)

"Searched to" is the depth below which no unlisted term exists. For our
sequences that depth comes from the 2026-10-14 house1 test over the first 1T
digits; otherwise it comes from a stated OEIS bound or the last published
term.

| Sequence | Rule | Published terms (last) | Searched to | Our new terms (position) |
|---|---|---|---|---|
| A064810 | 0-based, k at k | 12 (8773143366618) | 5x10^13 (Kang Seonghoon, 2020) | - |
| A057680 | 1-based, k at k | 9 (656430109694) | 5x10^13 (Kang Seonghoon, 2020) | - |
| A057679 | 3 is digit 1 | 8 (649661007154) | 5x10^13 (Kang Seonghoon, 2020) | - |
| A153220 | k at k-2 | 9 (6106488294) | **1T (ours)** | 119539196694 (119539196692), 624015451225 (624015451223), 944411555024 (944411555022) |
| A153221 | k at k-3 | 12 (4819181870297, Jeff 2026-09) | depth of the Sep 2026 run | - |
| A153223 | k at k-4 | 14 (9029718698652, Jeff 2026-09) | depth of the Sep 2026 run | - |
| A153224 | k at k-5 | 10 (5667529025936, Jeff 2026-09) | depth of the Sep 2026 run | - |
| A366831 | reversed, after the point | 9 (48438192357) | **1T (ours)**, none new | - |
| A366830 | reversed, 3 is digit 1 | 7 (78246420246) | **1T (ours)**, none new | - |
| A153227 | k at 2k | 9 (9552919) | **1T (ours)** | 781117981 (1562235962), 3798368934 (7596737868), 8629489856 (17258979712) |
| A153228 | k at 3k | 6 (447263) | **1T (ours)** | 998701890 (2996105670), 8692973146 (26078919438) |
| A109513 | pithy, after the point | 12 (89594051933) | **1T (ours)**, none new | - |
| A109514 | pithy, 3 first | 7 (7526556436) | **1T (ours)**, none new | - |

Chance of at least one new term, how many to expect, and the digits that would
give a 50% / 90% chance:

| Sequence | P by 83.6T | P by 100T | Expected new by 83.6T / 100T | Digits for 50% | Digits for 90% |
|---|---|---|---|---|---|
| A064810, A057680, A057679 (each) | 29% | 39% | 0.34 / 0.50 | 293T | 10.3 quadrillion |
| A153220 | 81% | 83% | 1.64 / 1.80 | 7.9T | 603T |
| A153221 * | 71% | 76% | 1.25 / 1.42 | 28T | 984T |
| A153223 * | 57% | 63% | 0.83 / 1.00 | 70T | 5.1 quadrillion |
| A153224 * | 69% | 74% | 1.17 / 1.33 | 36T | 1.7 quadrillion |
| A366831, A366830 (each) | 81% | 83% | 1.64 / 1.80 | 7.9T | 603T |
| A153227 | 82% | 83% | 1.72 / 1.80 | 5.9T | 205T |
| A153228 | 83% | 83% | 1.75 / 1.80 | 3.8T | 251T |
| A109513, A109514 (each) | 78% | 81% | 1.53 / 1.66 | 8.4T | 716T |

\* Computed as if the September 2026 run stopped at its last term. A deeper run
lowers these numbers: if it reached 21.1T or 31.2T, A153221 drops to about
55% / 50% by 100T. **Record that run's depth here.**

The three classic sequences (A064810, A057680, A057679) were searched to 50T in
2020. Together they have a **78% chance** of at least one new term in the full
100T.

A153225 and A153226 (only k mod 100 or k mod 1000 has to match) are dense.
About 1.9% and 0.28% of all positions are terms, OEIS keeps 10,000-term
b-files of them, and they have no "records" to break. piself computes them
with `-m 100,1000` when asked.

## Record sequences: runs of equal digits

The any-digit sequences (A049522/3, A084073/4/5) count the 3 before the point
as index 1. The per-digit sequences use after-decimal positions. The density
of a run of at least n equal digits starting at a given position is about
0.9 x 10^-n for one particular digit, and 0.9 x 10^-(n-1) for any digit. For
exactly n, replace 0.9 with 0.81.

| Sequence | Published | Next term and its bound | P by 83.6T / 100T | Digits for 50% / 90% |
|---|---|---|---|---|
| A049523 any digit, exactly n | 15 (a(15)=46970519777308) | a(16) > 5x10^13; a(17) known | 3% / 4% | 906T / 2.9 quadrillion |
| A049522 any digit, at least n | 17 (a(17)=28642224609577) | a(18) > 5x10^13 | 0% / 0% | 77 quadrillion |
| A084144 / A084145 | digits of the two above | follow A049523 / A049522 | | |
| A084073 record-breaking runs | 8 (386980413) | **a(9)-a(13) certain**: 15647738229, 368299898267, 2164164669333, 5758910552710, 28642224609577 | 100% | (in hand) |
| A050279 at least n 0's | 14 (6381820482331) | a(15) > 2.2x10^13 | 5% / 7% | 792T / 2.6 quadrillion |
| A035117 at least n 1's | 14 (68635742334547) | a(15) (a(14) found 2022) | 1% / 3% | 839T / 2.6 quadrillion |
| A050281 at least n 2's | 13 (5547233660249) | a(14) > 2.2x10^13 | **43% / 50%** | 99T / 278T |
| A050282 at least n 3's | 13 (26258139334603) | a(14) > 5x10^13 | **26% / 36%** | 127T / 306T |
| A050283 at least n 4's | 13 (15170474235886) | a(14) > 2.2x10^13 | **43% / 50%** | 99T / 278T |
| A050284 at least n 5's | 14 (7604259624808) | a(15) > 2.2x10^13 | 5% / 7% | 792T / 2.6 quadrillion |
| A050285 at least n 6's | 17 (28642224609576) | a(18) > 5x10^13 | 0% / 0% | far beyond |
| A050286 at least n 7's | 15 (46970519777308) | a(16) > 5x10^13 | 0% / 0% | 7.8 quadrillion |
| A050287 at least n 8's | 14 (91250566353705) | a(15) (a(14) found 2022) | 0% / 1% | 861T / 2.6 quadrillion |
| A048940 at least n 9's | 14 (5758910552709) | a(15) > 2.2x10^13 | 5% / 7% | 792T / 2.6 quadrillion |
| A096764 exactly n 0's | 14 (6381820482331) | a(15) > 2.2x10^13 | 5% / 6% | 878T / 2.9 quadrillion |
| A096755 exactly n 1's | 14 (68635742334547) | a(15) (a(14) found 2022) | 1% / 3% | 924T / 2.9 quadrillion |
| A096756 exactly n 2's | 13 (5547233660249) | a(14) > 2.2x10^13 | **39% / 47%** | 108T / 306T |
| A096757 exactly n 3's | 13 (26258139334603) | a(14) > 5x10^13 | **24% / 33%** | 136T / 334T |
| A096758 exactly n 4's | 13 (15170474235886) | a(14) > 2.2x10^13 | **39% / 47%** | 108T / 306T |
| A096759 exactly n 5's | 14 (7604259624808) | a(15) > 2.2x10^13 | 5% / 6% | 878T / 2.9 quadrillion |
| A096760 exactly n 6's | 13 (81111117323616) | a(14)-a(16) > 10^14 (2022); a(17) known | 0% / 0% | beyond 100T |
| A096761 exactly n 7's | 15 (46970519777308) | a(16) > 5x10^13 | 0% / 0% | 8.6 quadrillion |
| A096762 exactly n 8's | 14 (91250566353705) | a(15) (a(14) found 2022) | 0% / 1% | 947T / 2.9 quadrillion |
| A096763 exactly n 9's | 14 (5758910552709) | a(15) | 5% / 6% | 878T / 2.9 quadrillion |

**About the bolded chances.** Dmitry Petukhov added terms to A035117, A096755,
A050287 and A096762 on 2022-09-19/20. He also bounded A096760 at "a(14)-a(16)
> 10^14", which means he scanned the full Google 100T set for runs that month.
If that scan covered every digit, he would have found any run of fourteen 2's,
3's or 4's in the first 100T, so the bolded chances are upper bounds. The
house1 run settles it either way. If it finds nothing, the bounds can be raised
to "> 10^14" in all of these sequences.

## Record sequences: prefixes and counts

| Sequence | Published | Next term and its bound | P by 83.6T / 100T | Digits for 50% / 90% |
|---|---|---|---|---|
| A081876 second occurrence of pi's first n digits (3 = index 0) | 14 (43420162171515) | a(15) > 5x10^13 | 3% / 5% | 743T / 2.4 quadrillion |
| A065593 same, 3 = index 1 | 9 (1660042752) | **a(10)-a(14) certain**: 7902183160, 260816757310, 1142905318635, 17475119650044, 43420162171516 | 100% | (in hand) |
| A090898 first occurrence of e's first n digits | 15 (56004963308118 twice) | a(16) (a(14)-a(15) found 2022, likely a 100T search) | 0% / 0% | 7 quadrillion |
| A121280 1,2,...,n concatenated (3 = index 0) | 11 (4368196101671) | a(12) > 2.2x10^13 (15 digits) | 6% / 8% | 715T / 2.3 quadrillion |
| A068987 same, 3 = index 1 | 11 (4368196101672) | as A121280 | 6% / 8% | as A121280 |
| A099291-A099300 count of digit 0..9 in the first 10^n digits | 12 each (10^12) | **a(13) certain** (83.6T run); **a(14) certain** once 100T is present | 100% | 10^13 / 10^14 digits |

## Record sequences added in 1.10.0

**Result of the 100T run (2026-10-17).** `piself --doubles --missing
--prefix` covered positions 1..10^14 in 11:53:39 at 2.34G digits/s. Six new
terms, edits 52 and 60-63 of submission.md:

* A323036 a(13) = 18487852988933 and a(14) = 25043877525070. a(14) was a 63%
  chance.
* A287994 a(13) = 20023129049131 and A290977 a(13) = 6717465457217. No a(14).
* A228988 a(14) = 1000000002616 and A260627 a(14) = 99999999999998.
* One more OEIS error: A260627 a(11) is printed as 9999999998, which has 10
  digits. The term is 99999999998, confirmed with pifind over the first
  10^11 digits.

Every other published term was reproduced. Before that run, the terms were
checked against OEIS on the first 1B digits: A228988 and A260627 (9 terms
each), A287994 and A290977 (8 each), and A323036 (8, then a(9) differs). A
prefix-only run over the first 1T digits on house1 (5:40, 2.9G digits/s) gave
A323036 a(9)-a(12), all different from OEIS.

The table below has the odds as they stood before the run.

| Sequence | Published | Next term and its bound | P by 100T | Digits for 50% / 90% |
|---|---|---|---|---|
| A323036 second occurrence of 1415926535... (pi's first n digits after the point) | 12 (329466468458) | **a(9)-a(12) are wrong.** a(9) = 427238911 (570434346 is the third occurrence); a(10)-a(12) = 10585448370, 166617504076, 329366468458 (OEIS's are each 10^8 too large). Checked with piself over 1T, ycdtool and pifind. a(13) > 10^12. | a(13) >99.99%, a(14) 63%, a(15) 9% | a(14): 70T / 231T |
| A287994 / A290977 first n-digit block followed at once by itself (position / block) | 12 (1701747216801 / 405287536357) | a(13) > 10^13 (Jeff, 2026-09) | a(13) 99.97%, a(14) 59%, a(15) 9% | a(14): 79T / 258T |
| A228988 smallest number missing from the first 10^n digits | 13 (100000070502) | a(14) needs exactly the first 10^14 digits, scanned from position 1 | 100% | 10^14 |
| A260627 largest n-digit number missing from the first 10^n digits | 13 (9999999999998) | as A228988 | 100% | 10^14 |

The densities: a block of n digits repeats at once with probability 10^-n
per position, 0.9 x 10^-n without a leading zero; a prefix of n digits has
density 10^-n.

## Sequences for pitable

These depend on the order of the digits (which string is last to appear, or
first to reach n appearances), so they need a table of everything seen so far.
`pitable` does them; see the README.

* **A076106 / A076130**, the last n-digit prime to appear, and where. Jeff's
  `A076106/a076106` found a(8)-a(11) (2026-08) at about 12M digits/s. a(12) is
  the last of the 3.35 x 10^10 twelve-digit primes to appear; the
  coupon-collector estimate is 10^12 x (ln 3.35x10^10 + 0.58) = 24.8T digits,
  and the chance that it lies beyond 100T is negligible. `pitable --last-prime
  12` marks phase 1 to 12.0T in a 30 GB bitmap, then follows the ~2 x 10^5
  primes still unseen until the last appears. **Found 2026-10-17:** a(12) =
  654557626441, first appearing at A076130(12) = 23156623403172 (1.6T before
  the 24.8T estimate, about 1.3 standard deviations), in 4:25 on house1.
  submission.md edits 64-65.
* **A032510, A036903, A080597**, the last n-digit string to appear: a(12)
  (27.3T) and a(13) (294T, Kleber 2026-04) are published, and a(14) would need
  about 3 x 10^15. pitable could re-check a(12) (a 125 GB bitmap, 27.3T
  digits), but nothing can be extended.
* **The n-th appearance family**, the first K-digit string to appear n times
  (the 3 counts):

| Sequence | K | OEIS has | pitable on the 1B digits | Digits for 10,000 terms |
|---|---|---|---|---|
| A096567 | 1 | b-file, 32,373 terms | equal on all 32,373 | (in hand) |
| A276992 | 2 | b-file, 10,000 | equal on all 10,000 | (in hand) |
| A276993 | 3 | b-file, 1,000 | equal on the 1,000; **10,000 terms** | 9.7M |
| A276686 | 4 | 45 terms | equal on the 45; **10,000 terms** | 96M |
| A277171 | 5 | 37 terms | equal on the 37; **10,000 terms** | 959M |
| A291599 | 6 | b-file, 1,171 (the 1B limit) | equal on all 1,171; **10,000 terms** from 9.6G digits on house1 | 9.6 x 10^9 |
| A291600 | 10 | 6 terms | equal on the 6; **10,000 terms** from 9.39 x 10^13 digits on house1 (2026-10-19) | 9.39 x 10^13 |

  The four 10,000-term b-files are in `bfiles/`, and the edits are in the
  submission.md addendum.

  With N digits each K-digit string is expected about N/10^K times, and the
  leader is ahead by about sqrt(2 (N/10^K) ln 10^K). So 100T gives A291600
  about 10,700 terms, and its 10,000th near 93T.
* **A064810, A109513, A109514** were already in piself.

## Model behind the percentages

* **Self-locating sequences:** an L-digit k matches with probability 10^-L, so
  every decade of k contributes 0.9 expected terms. Within a decade the
  expectation is linear: k from 10^12 to 2 x 10^12 contributes 0.1. For the
  offset family, k is about the position. For multiplier M, k is about the
  position divided by M. For pithy numbers, an m-digit k sits near position
  m*k.
* **Runs and prefixes:** the densities quoted in the run section; a prefix of
  length L has density 10^-L.
* **The two formulas:** the expected count is lambda = density x (N - frontier)
  for runs and prefixes, summed over decades for the k sequences, and
  P(at least one) = 1 - e^-lambda.
* **The frontier** is the stated OEIS bound, our 1T test, or the last term
  where nothing better is known. A frontier that is too low makes a percentage
  too high.

## Running it on house1

**1.10.0, prepared, not started.** `~/piutils-1.10.0/piself` is built and
tested there. The 1.9.0 families are done to 10^14, so the next pass needs
only the new ones. It runs at 2.2G digits/s, about 12.7 h for 100T, and must
start at position 1 (no `-s`) for `--missing`:

```bash
cd ~/piself_run && nohup ~/piutils-1.10.0/piself -p /scratch/ycd --doubles --missing --prefix -t 16 -c 256M -R records_new3.txt > piself_new3.log 2> piself_new3.status < /dev/null &
```

The 1.9.0 runs, for reference: `~/piutils-1.9.0/piself` is built and tested there. On the first 1T digits it
reproduced every OEIS term of all 53 default sequences.
`~/piself_run/ycd836` holds symlinks to the 836 complete blocks, so a block
still downloading is never read. Throughput is about 2.4G digits/s with
`-t 16 -c 256M`, so the 83.6T run takes about 10 hours.

```bash
cd ~/piself_run && nohup ~/piutils-1.9.0/piself -p ycd836 -t 16 -c 256M -o selfhits_836.o -R records_836.txt > piself_836.log 2> piself_836.status < /dev/null &
```

Once blocks 836-999 are complete, run two short top-ups. The first covers
everything after 83.6T, starting exactly at 83600000000001 so its digit counts
add straight onto the first run's totals:

```bash
cd ~/piself_run && nohup ~/piutils-1.9.0/piself -p /scratch/ycd -s 83600000000001 -t 16 -c 256M -o selfhits_top.o -R records_top.txt > piself_top.log 2> piself_top.status < /dev/null &
```

The second takes under a second. It re-tests the few windows that start
before the seam but run past it, which the first run could not finish:

```bash
~/piutils-1.9.0/piself -p /scratch/ycd -s 83599999999982 -n 83600000000040 -t 1
```

How to combine the runs:

* **Hits:** take the union.
* **Run and prefix records:** a term missing from the first run takes its
  value from the top-up's summary (first occurrences within its range).
* **Digit counts:** a(14) of A099291-A099300 is the first run's
  "positions 1..83600000000000" totals, listed in submission.md, plus the
  top-up's "positions 83600000000001..10^14" line.
