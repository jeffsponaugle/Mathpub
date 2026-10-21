# OEIS submissions from the piself scans of the first 10^14 digits of pi

**Final, 2026-10-16.** `piself` 1.9.0 on house1 searched every digit window
that fits inside the **first 10^14 decimal digits** of pi: the Google 100T
y-cruncher set, all 1000 blocks in `/scratch/ycd`. Three runs, all with
`-t 16 -c 256M` except the seam check:

| Run | Positions | Time | Outputs (house1 `~/piself_run`) |
|---|---|---|---|
| main | 1 .. 83,600,000,000,000 | 9:47:40 (2.37G digits/s) | `piself_836.log`, `selfhits_836.o`, `records_836.txt` |
| top-up | 83,600,000,000,001 .. 10^14 | 1:55:21 (2.37G digits/s) | `piself_top.log`, `selfhits_top.o`, `records_top.txt` |
| seam | 83,599,999,999,982 .. 83,600,000,000,040 | < 1 s | `piself_seam.log`: no hits; longest run 2 digits, so nothing spans the boundary |

**How the results were checked.**

1. Every term already on OEIS below 10^14 was reproduced, in all 53
   sequences, except for two OEIS errors (see the corrections section). That
   includes A050287 and A096762 a(14) = 91250566353705, which the top-up
   found.
2. Every new term was read back from the raw digits with `ycdtool`, the
   standalone ycd library, which shares no code with piself's reader. The
   digits are in the appendix.
3. The digit counts sum to exactly 10^13 and exactly 10^14.

**Bounds.** Every window that fits inside the first 10^14 digits was tested.
The last few positions can't hold a full window, so bounds are stated as
"> 9.9999*10^13", or the k-equivalent for the 2k, 3k and pithy sequences,
rather than "> 10^14".

Positions are after the decimal point, with the first digit at position 1,
unless a sequence says otherwise. All proposed DATA lines are built on the
entries as of 2026-10-14; none has changed since. All stay under 140
characters, so no b-files are needed.

**Credit lines.** They follow the format already in these entries:
`a(n) from _Jeff Sponaugle_, Oct 16 2026`.

## Summary of edits

The last two columns of every summary table come from the live OEIS entries
and their draft pages, checked 2026-10-20 at about 16:05 UTC:

* 🟢 **Approved:** the edit is in the published entry.
* 🟡 **Submitted:** an open draft of yours holds it, proposed and waiting for an
  editor.
* 🟠 **Partly done:** the main edit is published; an optional part is not.
* 🔴 **To post:** not on OEIS and not in a draft.

**At a glance (Oct 20).**

* 🔴 **To post (31):**
  - 13: A084144, the a(15) correction.
  - 26-51: the 26 bound comments.
  - 53-56: the four b-files (A276993, A276686, A277171, A291599).
* 🟡 **Submitted (1):** 52, A323036 (proposed Oct 19).
* 🟠 **Partly done (1):** 12, A049523: only the optional a(16) bound.
* 🟢 **Approved (32):** 1-11, 14-25 and 57-65.

Optional extras, not counted above:
* A291600's leading-zero comment.
* A159345's a(28) in DATA.
* A290977's Python fix `s[0] != '0'`.
* A065593's "a(n) = A081876(n) + 1" sentence.

| # | Sequence | Edit | Detail | OEIS now (Oct 20) | Status |
|---|---|---|---|---|---|
| 1 | A057679 | new term | a(9) = 96260601090786 (old bound a(9) > 5x10^13, 2020) | to a(9), ours, approved Oct 16 | **🟢 Approved** |
| 2 | A057680 | new term | a(10) = 80621606055623 (old bound a(10) > 5x10^13, 2020) | to a(10), ours, approved Oct 16 | **🟢 Approved** |
| 3 | A064810 | 2 new terms | a(13) = 70531809378758, a(14) = 96496084321447 (old bound a(13) > 5x10^13, 2020) | to a(14), ours, approved Oct 16 | **🟢 Approved** |
| 4 | A153220 | 4 new terms | a(10)-a(13) | to a(13), ours, approved Oct 16 | **🟢 Approved** |
| 5 | A153227 | 5 new terms | a(10)-a(14) | to a(14), ours, approved Oct 16 | **🟢 Approved** |
| 6 | A153228 | 3 new terms | a(7)-a(9) | to a(9), ours, approved Oct 16 | **🟢 Approved** |
| 7 | A366831 | 2 new terms | a(10), a(11) | to a(11), ours, approved Oct 16 | **🟢 Approved** |
| 8 | A366830 | new term | a(8) | to a(8), ours, approved Oct 16 | **🟢 Approved** |
| 9 | A109514 | new term | a(8) = 2662672915168 (first 13-digit term) | to a(8), ours, approved Oct 16 | **🟢 Approved** |
| 10 | A153221 | new term | a(13) | to a(13), ours, approved Oct 18 | **🟢 Approved** |
| 11 | A153223 | new term | a(15) | to a(15), ours, approved Oct 17 | **🟢 Approved** |
| 12 | A049523 | **correction** | a(15) is 46970519777309, not ...308; comment's a(17) is ...577, not ...576 | a(15) corrected, approved Oct 16; the a(17) fix was added as its own comment; the a(16) > 50*10^12 bound is unchanged | **🟠 Partly done**: only the optional a(16) bound is left |
| 13 | A084144 | **correction** | a(15) is 7, not 6 | to a(15), still 6; no draft | **🔴 To post** |
| 14 | A065593 | 5 new terms | a(10)-a(14); = A081876(n) + 1, verified | to a(14), ours, approved Oct 17, with the a(15) bound (without the optional "= A081876(n) + 1" sentence) | **🟢 Approved** |
| 15 | A084073 | 5 new terms | a(9)-a(13); the record values in A049522, verified | to a(13), ours, approved Oct 17 | **🟢 Approved** |
| 16-25 | A099291-A099300 | 2 new terms each | a(13) and a(14), the counts in the first 10^13 and 10^14 digits | all ten to a(14), ours, approved Oct 17-18 | **🟢 Approved** |
| 26-51 | 26 run, prefix and self-locating entries | bound comments only | listed in the bound comments section | the old bounds (2019-2022), or none; no drafts | **🔴 To post, all 26** |

In edits 1-4 the editors kept the old bound comments we proposed removing
(such as "a(9) is greater than 5 * 10^13", 2020) beside the new ones. That is
harmless and needs no further edit.

**Totals.** 22 new terms in self-locating sequences:

* 2 found by the top-up: A057679 a(9) and A064810 a(14).
* 12 by the main run.
* 5 by the 1T test.
* 3 by the 2025 10B scan.

All were re-verified on house1. There are also 2 corrections, 10 derived
terms and 20 counts.

## New terms in self-locating sequences

### 1. A057679 (n at position n, where 3 is the first digit) 🟢

```
DATA:  5, 242424, 271070, 9292071, 29133316, 70421305, 215817165252, 649661007154, 96260601090786
%C     remove: a(9) is greater than 5 * 10^13. - _Kang Seonghoon_, Nov 02 2020
%C     add:    a(10) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(9) from _Jeff Sponaugle_, Oct 16 2026
```

96260601090786 starts at digit 96260601090786, counting the 3 as digit 1.
That is after-decimal position 96260601090785. It is the first new term since
a(8) in 2013.

### 2. A057680 (n at position n, 3 at position 0) 🟢

```
DATA:  1, 16470, 44899, 79873884, 711939213, 36541622473, 45677255610, 62644957128, 656430109694, 80621606055623
%C     remove: a(10) > 5 * 10^13. - _Kang Seonghoon_, Nov 02 2020
%C     add:    a(11) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(10) from _Jeff Sponaugle_, Oct 16 2026
```

80621606055623 starts at after-decimal position 80621606055623.

### 3. A064810 (n at position n, 1 is the 0th digit) 🟢

```
DATA:  6, 27, 13598, 43611, 24643510, 71683711, 78714901, 268561754, 4261759184, 82638677082, 548535559133, 8773143366618, 70531809378758, 96496084321447
%C     remove: a(13) > 5 * 10^13. - _Kang Seonghoon_, Nov 02 2020
%C     add:    a(15) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(13)-a(14) from _Jeff Sponaugle_, Oct 16 2026
```

Each term sits at the 0-based index it names. In after-decimal terms that is
position 70531809378759 for the first and 96496084321448 for the second.

### 4. A153220 (n at position n, counting the 3 and the decimal point) 🟢

```
DATA:  4, 315, 360, 384, 47696, 496498, 1577526, 5607861220, 6106488294, 119539196694, 624015451225, 944411555024, 3694208886241
%C     remove (obsolete since a(8)-a(9) were added in 2025): a(8) > 10^9. - _Vaclav Kotesovec_, Feb 18 2020
%C     add:    a(14) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(10)-a(13) from _Jeff Sponaugle_, Oct 16 2026
```

Each term k starts at after-decimal position k-2: 119539196692,
624015451223, 944411555022 and 3694208886239.

### 5. A153227 (k at position 2k) 🟢

```
DATA:  5, 95, 171, 529, 1913, 2753, 60597, 831092, 9552919, 781117981, 3798368934, 8629489856, 8357846872222, 8578142881930
%C     add:    a(15) > 4.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(10)-a(14) from _Jeff Sponaugle_, Oct 16 2026
```

The terms start at positions 1562235962, 7596737868, 17258979712,
16715693744444 and 17156285763860.

### 6. A153228 (k at position 3k) 🟢

```
DATA:  1, 2, 3, 85, 200, 447263, 998701890, 8692973146, 604961993591
%C     add:    a(10) > 3.3333*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(7)-a(9) from _Jeff Sponaugle_, Oct 16 2026
```

The terms start at positions 2996105670, 26078919438 and 1814885980773.

### 7. A366831 (reversed n at position n, 3 omitted) 🟢

```
DATA:  1, 50, 576, 242424, 746074, 10311073, 54848721, 103849853, 48438192357, 5434791881067, 50911484661729
%C     add:    a(12) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(10)-a(11) from _Jeff Sponaugle_, Oct 16 2026
```

"7601881974345" starts at position 5434791881067, and "92716648411905" at
position 50911484661729.

### 8. A366830 (reversed n at position n, 3 is the first digit) 🟢

```
DATA:  5, 1610, 5833, 82699856, 9633661255, 17292288245, 78246420246, 42757688036170
%C     add:    a(9) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(8) from _Jeff Sponaugle_, Oct 16 2026
```

"07163088675724" starts at digit 42757688036170, counting the 3 as digit 1.
That is after-decimal position 42757688036169.

### 9. A109514 (pithy numbers, tuples counted from the 3) 🟢

```
DATA:  5, 9696, 19781, 199898, 687784863, 4518673035, 7526556436, 2662672915168
%C     add:    a(9) > 7.6923*10^12. - _Jeff Sponaugle_, Oct 16 2026
%E     a(8) from _Jeff Sponaugle_, Oct 16 2026
```

This is the first 13-digit term: the 2662672915168th 13-tuple is 2662672915168.
It starts at after-decimal position (k-1)*13 = 34614747897171. Every 12-digit
k was checked, and every 13-digit k whose tuple fits in 10^14 digits (k up to
7692307692307).

### 10. A153221 (k at position k-3) 🟢

```
DATA:  51, 875, 62843, 242424, 4308765, 9710721, 24747689, 126987778, 44159961449, 73514522243, 249973441618, 4819181870297, 11576487652765
%C     add:    a(14) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(13) from _Jeff Sponaugle_, Oct 16 2026
```

The term starts at position 11576487652762.

### 11. A153223 (k at position k-4) 🟢

```
DATA:  9, 233, 1614, 9218, 27755974, 81259258, 120526011, 238732548, 651265325, 783609697, 4927138295, 29478491757, 6885005566681, 9029718698652, 64235541373067
%C     add:    a(16) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(15) from _Jeff Sponaugle_, Oct 16 2026
```

The term starts at position 64235541373063.

## Corrections

### 12. A049523 (first run of exactly n equal digits; digits 3,1,4,... indexed 1,2,3,...) 🟠

```
DATA:  1, 25, 154, 1590, 17535, 763, 710101, 22931746, 24658602, 386980413, 15647738229, 368299898267, 2164164669333, 5758910552710, 46970519777309
%C     replace: a(16) > 50*10^12, a(17) = 28642224609576. - _Dmitry Petukhov_, Oct 30 2021
%C     with:    a(16) > 9.9999*10^13, a(17) = 28642224609577. - _Jeff Sponaugle_, Oct 16 2026
%E     a(15) and a(17) in comment corrected by _Jeff Sponaugle_, Oct 16 2026
```

**Note to editors.** a(15) and the comment's a(17) were given as after-decimal
positions, but this sequence indexes the initial 3 as 1. A049522 had the same
off-by-one in its a(15)-a(17), corrected by Mike Keith on 2025-02-03. The
digits:

* **a(15):** after-decimal positions 46970519777307..46970519777323 read
  `3 777777777777777 3`. That is exactly fifteen 7s, starting at after-decimal
  position 46970519777308, which is index 46970519777309. A096761(15) =
  46970519777308 is the same run in after-decimal terms.
* **a(17):** positions 28642224609575..28642224609593 read
  `0 66666666666666666 9`. That is exactly seventeen 6s at after-decimal
  position 28642224609576, which is index 28642224609577, matching A049522(17).

The earlier terms already use the 1-based convention; for example a(14) =
5758910552710 = A096763(14) + 1. The scan of the first 10^14 digits found no
run of exactly 16 equal digits.

### 13. A084144 (first digit occurring consecutively exactly n times) 🔴

```
DATA:  3, 3, 1, 7, 0, 9, 3, 4, 7, 6, 1, 7, 8, 9, 7
%E     a(15) corrected by _Jeff Sponaugle_, Oct 16 2026
```

**Note to editors.** The first run of exactly 15 equal digits is fifteen 7s,
at index 46970519777309 (see A049523, A096761). No run of exactly fifteen 6s
occurs that early: A096760 has a(14)-a(16) > 10^14. The 6 belongs to the
at-least sequence A084145(15), where the first run of at least 15 is the
seventeen 6s at index 28642224609577. A full scan of the first 10^14 digits
found no earlier run of exactly 15 of any digit. The existing comment
"a(17) = 6" is correct.

## Terms derived from companion sequences (verified by the scan)

### 14. A065593 (first re-appearance of the first n digits of pi; 3 = index 1) 🟢

```
DATA:  10, 138, 2121, 3497, 88009, 176452, 25198141, 50366473, 1660042752, 7902183160, 260816757310, 1142905318635, 17475119650044, 43420162171516
%C     remove: a(10) > 6*10^9. - _Robert G. Wilson v_, Oct 25 2019
%C     add:    a(n) = A081876(n) + 1. a(15) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(10)-a(14) from _Jeff Sponaugle_, Oct 16 2026
```

The scan found each of these as the second occurrence of pi's first n
digits. They agree with A081876 + 1.

### 15. A084073 (starts of record-breaking runs of equal digits; 3 = index 1) 🟢

```
DATA:  1, 25, 154, 763, 710101, 22931746, 24658602, 386980413, 15647738229, 368299898267, 2164164669333, 5758910552710, 28642224609577
%C     add:    a(14) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 16 2026
%E     a(9)-a(13) from _Jeff Sponaugle_, Oct 16 2026
```

These are the distinct values of A049522. The runs are 11, 12, 13 and 14
equal digits, then seventeen 6s. They were computed directly by the scan. No
run of 18 or more equal digits occurs in the first 10^14 digits.

## Digit counts in the first 10^13 and 10^14 digits (a(13), a(14)) 🟢

Each data line ends in the new a(13) and a(14). Each a(13) column sums to
exactly 10^13 and each a(14) column to exactly 10^14. a(14) is the sum of
the main run's count over positions 1..83600000000000 and the top-up's count
over positions 83600000000001..10^14; the two runs cover disjoint ranges. Each
entry also gets the line `%E a(13)-a(14) from _Jeff Sponaugle_, Oct 16 2026`.

| Sequence | Digit | Proposed DATA |
|---|---|---|
| A099291 | 0 | 0, 8, 93, 968, 9999, 99959, 999440, 9999922, 99993942, 999967995, 10000104750, 99999485134, 999998191562, 9999995833530 |
| A099292 | 1 | 2, 8, 116, 1026, 10137, 99758, 999333, 10002475, 99997334, 1000037790, 9999937631, 99999945664, 1000000684480, 10000001801101 |
| A099293 | 2 | 1, 12, 103, 1021, 9908, 100026, 1000306, 10001092, 100002410, 1000017271, 10000026432, 100000480057, 1000000386875, 10000002114059 |
| A099294 | 3 | 1, 11, 102, 974, 10025, 100229, 999964, 9998442, 99986911, 999976483, 9999912396, 99999787805, 999999739413, 10000005646995 |
| A099295 | 4 | 1, 10, 93, 1012, 9971, 100230, 1001093, 10003863, 100011958, 999937688, 10000032702, 100000357857, 999999940252, 10000001346801 |
| A099296 | 5 | 3, 8, 97, 1046, 10026, 100359, 1000466, 9993478, 99998885, 1000007928, 9999963661, 99999671008, 999999900841, 9999994262591 |
| A099297 | 6 | 1, 9, 94, 1021, 10029, 99548, 999337, 9999417, 100010387, 999985731, 9999824088, 99999807503, 999998698040, 10000000625105 |
| A099298 | 7 | 0, 8, 95, 970, 10025, 99800, 1000207, 9999610, 99996061, 1000041330, 10000084530, 99999818723, 1000000215277, 9999997715558 |
| A099299 | 8 | 0, 12, 101, 948, 9978, 99985, 999814, 10002180, 100001839, 999991772, 10000157175, 100000791469, 1000001886148, 10000005776475 |
| A099300 | 9 | 1, 14, 106, 1014, 9902, 100106, 1000040, 9999521, 100000273, 1000036012, 9999956635, 99999854780, 1000000357112, 9999994877785 |

## Bound comments only (nothing new below 10^14) 🔴

Each line replaces the bound comment named, or adds one where the entry has
none. Each gets the signature ` - _Jeff Sponaugle_, Oct 16 2026`. Older bound
comments further back in these entries can stay as history. None of the 26 is
on OEIS yet (checked 2026-10-19).

**Wording.** In the A290977 draft (Oct 18), Michael S. Branicky suggested
writing these bounds as "a(14) requires more than 10^14 digits of Pi" instead
of "> 9.9999*10^13". You adopted that there. The same form fits every row
below, since the scan tested every window inside the first 10^14 digits: for
example, "a(11) requires more than 10^14 digits of Pi." for A153224.

| Sequence | Replace (the bound on OEIS now) | With | Last term on OEIS | Status |
|---|---|---|---|---|
| A153224 | (none) | a(11) > 9.9999*10^13. | a(10) | **🔴 To post** |
| A109513 | (none) | a(12) > 7.6923*10^12. (offset 0) | a(11) | **🔴 To post** |
| A049522 | a(18) > 50*10^12. (Petukhov, 2021) | a(18) > 9.9999*10^13. | a(17) | **🔴 To post** |
| A081876 | a(15) > 50*10^12. (Petukhov, 2021) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A090898 | (none) | a(16) > 9.9999*10^13. | a(15) | **🔴 To post** |
| A121280 | a(12) > 22*10^12. (Petukhov, 2020) | a(12) > 9.9999*10^13. | a(11) | **🔴 To post** |
| A068987 | a(12) > 22*10^12. (Petukhov, 2020) | a(12) > 9.9999*10^13. | a(11) | **🔴 To post** |
| A050279 (>= n 0's) | a(15) > 22*10^12. | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A035117 (>= n 1's) | (none) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A050281 (n 2's) | (none) | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A050282 (>= n 3's) | a(14) > 50*10^12. | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A050283 (n 4's) | a(14) > 22*10^12. | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A050284 (>= n 5's) | a(15) > 22*10^12. | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A050285 (>= n 6's) | a(18) > 50*10^12. | a(18) > 9.9999*10^13. | a(17) | **🔴 To post** |
| A050286 (>= n 7's) | a(16) > 50*10^12. | a(16) > 9.9999*10^13. | a(15) | **🔴 To post** |
| A050287 (>= n 8's) | (none) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A048940 (>= n 9's) | a(15) > 22*10^12. | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A096764 (exactly n 0's) | a(15) > 22*10^12. | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A096755 (exactly n 1's) | (none) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A096756 (exactly n 2's) | a(14) > 22*10^12. | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A096757 (exactly n 3's) | a(14) > 50*10^12. | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A096758 (exactly n 4's) | a(14) > 22*10^12. | a(14) > 9.9999*10^13. | a(13) | **🔴 To post** |
| A096759 (exactly n 5's) | a(15) > 22*10^12. | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A096761 (exactly n 7's) | a(16) > 50*10^12. | a(16) > 9.9999*10^13. | a(15) | **🔴 To post** |
| A096762 (exactly n 8's) | (none) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |
| A096763 (exactly n 9's) | (none) | a(15) > 9.9999*10^13. | a(14) | **🔴 To post** |

**No change.**

* A096760: it already says a(14)-a(16) > 10^14 (Petukhov, 2022).
* A084145: complete through a(17); its bound follows from A049522.

## Suggested order and logistics

1. **New terms** (edits 1-11). Start with the three 2020-bounded classics,
   A057679, A057680 and A064810.
2. **Corrections** (12-13), each with its note to editors and the digits from
   the appendix.
3. **Derived terms** (14-15) and the **digit counts** (16-25).
4. **Bound comments** (26-51).

**Draft limit.** OEIS limits how many drafts one contributor may have open at
once; your September edits went three at a time. So batch in that order.

**Suggested text for the "comments to editors" box:**

> Found with a C program (piself) that searched every digit window inside
> the first 10^14 decimal digits of pi (y-cruncher files of the Google 100T
> computation). Each term was confirmed by reading the digits at its position
> with an independent reader.

## Appendix: digits at every new term

The raw digits at the stated after-decimal position, read with `ycdtool dump`
on house1 on 2026-10-14 and 2026-10-16. Every line was confirmed.

| Sequence | Term | Position | Digits read there |
|---|---|---|---|
| A057679 a(9) | 96260601090786 | 96260601090785 | 96260601090786 |
| A057680 a(10) | 80621606055623 | 80621606055623 | 80621606055623 |
| A064810 a(13) | 70531809378758 | 70531809378759 | 70531809378758 |
| A064810 a(14) | 96496084321447 | 96496084321448 | 96496084321447 |
| A109514 a(8) | 2662672915168 | 34614747897171 | 2662672915168 |
| A153220 a(10) | 119539196694 | 119539196692 | 119539196694 |
| A153220 a(11) | 624015451225 | 624015451223 | 624015451225 |
| A153220 a(12) | 944411555024 | 944411555022 | 944411555024 |
| A153220 a(13) | 3694208886241 | 3694208886239 | 3694208886241 |
| A153221 a(13) | 11576487652765 | 11576487652762 | 11576487652765 |
| A153223 a(15) | 64235541373067 | 64235541373063 | 64235541373067 |
| A153227 a(10) | 781117981 | 1562235962 | 781117981 |
| A153227 a(11) | 3798368934 | 7596737868 | 3798368934 |
| A153227 a(12) | 8629489856 | 17258979712 | 8629489856 |
| A153227 a(13) | 8357846872222 | 16715693744444 | 8357846872222 |
| A153227 a(14) | 8578142881930 | 17156285763860 | 8578142881930 |
| A153228 a(7) | 998701890 | 2996105670 | 998701890 |
| A153228 a(8) | 8692973146 | 26078919438 | 8692973146 |
| A153228 a(9) | 604961993591 | 1814885980773 | 604961993591 |
| A366830 a(8) | 42757688036170 | 42757688036169 | 07163088675724 (reversed) |
| A366831 a(10) | 5434791881067 | 5434791881067 | 7601881974345 (reversed) |
| A366831 a(11) | 50911484661729 | 50911484661729 | 92716648411905 (reversed) |
| A049523 a(15) run | 46970519777309 (index) | 46970519777307 (one digit before) | 3 777777777777777 3 |
| A049523 a(17) run | 28642224609577 (index) | 28642224609575 (one digit before) | 0 66666666666666666 9 |

Digit-count totals per run, for reference:

| Digit | Positions 1..83600000000000 | Positions 83600000000001..10^14 |
|---|---|---|
| 0 | 8359994922775 | 1640000910755 |
| 1 | 8360002111049 | 1639999690052 |
| 2 | 8360005053540 | 1639997060519 |
| 3 | 8360001637081 | 1640004009914 |
| 4 | 8360002334174 | 1639999012627 |
| 5 | 8359993508385 | 1640000754206 |
| 6 | 8360001339987 | 1639999285118 |
| 7 | 8359997450222 | 1640000265336 |
| 8 | 8360004867849 | 1640000908626 |
| 9 | 8359996774938 | 1639998102847 |

## Addendum, later on 2026-10-16: piself 1.10.0 and pitable

Found while testing the two new tools on house1. These edits are separate from
the 51 above and can go whenever convenient.

| # | Sequence | Edit | Detail | OEIS now (Oct 20) | Status |
|---|---|---|---|---|---|
| 52 | A323036 | **correction** + 2 new terms | a(9)-a(12) are wrong: 427238911, 10585448370, 166617504076, 329366468458; a(13), a(14) from the 100T run | to a(12), still the wrong a(9)-a(12); your draft (the corrections, a(13)-a(14), the Google 100T link) is proposed | **🟡 Submitted** |
| 53 | A276993 | b-file | n = 1..10000 (OEIS has 1000) | DATA 53 terms; b-file n = 1..1000 (Alois P. Heinz); no draft | **🔴 To post** |
| 54 | A276686 | b-file | n = 1..10000 (OEIS has 45 terms) | DATA 45 terms, no b-file, no draft | **🔴 To post** |
| 55 | A277171 | b-file | n = 1..10000 (OEIS has 37 terms) | DATA 37 terms, no b-file, no draft | **🔴 To post** |
| 56 | A291599 | b-file | n = 1..10000 (OEIS has 1171) | DATA 33 terms; b-file n = 1..1171 (Michael S. Branicky); no draft | **🔴 To post** |
| 57 | A291600 | 18 new terms + b-file | a(7)-a(24) in DATA (exactly 260 characters); `bfiles/b291600.txt` n = 1..10000 (done 2026-10-19) | to a(24), ours, with the b-file to n = 10000 and the statistics comment, approved Oct 19 (the optional leading-zero comment was not added) | **🟢 Approved** |

### 52. A323036 (second occurrence of 1415926535..., pi's first n digits after the point) 🟡

**Status (Oct 20):** 🟡 submitted Oct 19 and proposed. Alper Ferudun fixed a typo and the %E year in the old comment and asked for the 10^14-digit source; you added the Google 100T link.

```
DATA:  3, 103, 295, 6955, 6955, 821582, 1457055, 191525093, 427238911, 10585448370, 166617504076, 329366468458, 18487852988933, 25043877525070
%C     add:    a(15) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 17 2026
%E     a(9)-a(12) corrected and a(13)-a(14) added by _Jeff Sponaugle_, Oct 17 2026
```

**Note to editors.** The published a(10)-a(12) are each exactly 10^8 too
large, and the published a(9) is the third occurrence, not the second. The
digits from position p on, read with `ycdtool` (an independent reader) from
the Google 100T y-cruncher files:

| n | Correct a(n) | Digits there | Published a(n) | Digits there |
|---|---|---|---|---|
| 9 | 427238911 | 1415926530 | 570434346 | 1415926533 (the third occurrence) |
| 10 | 10585448370 | 1415926535422 | 10685448370 | 9908634661590 |
| 11 | 166617504076 | 1415926535829 | 166717504076 | 5508216965584 |
| 12 | 329366468458 | 1415926535896 | 329466468458 | 8670604395302 |

piself's scan of the first 10^12 digits and a separate pifind listing of every
occurrence both put the second occurrences at these positions, with none
earlier.

**a(13) and a(14)** come from the piself run over the first 10^14 digits
(2026-10-17), which reproduced a(1)-a(8) and the corrected a(9)-a(12). The
digits, with one either side:

| n | a(n) | Digits read |
|---|---|---|
| 13 | 18487852988933 | 6 [1415926535897] 1 |
| 14 | 25043877525070 | 1 [14159265358979] 6 |

No 15-digit match occurs in the first 10^14 digits.

### 53-56. b-files for A276993, A276686, A277171, A291599 🔴

`bfiles/b276993.txt`, `bfiles/b276686.txt`, `bfiles/b277171.txt` and
`bfiles/b291599.txt`, 10,000 terms each, made by `pitable --nth K`. Each
agrees with every term OEIS already has: 1000, 45, 37 and 1171 terms. The
first three were made from a 1B-digit text file and again from the Google
y-cruncher files, with identical results. The
10,000th appearance falls at digit 9,700,546, 95,935,668, 958,503,856 and
about 9.6x10^9 respectively. LINKS line for each:

```
%H     Jeff Sponaugle, <a href="/A276993/b276993.txt">Table of n, a(n) for n = 1..10000</a>
```

(with the sequence number changed). Values are written without leading zeros,
as the entries do (for example "19" for 019).

### 57. A291600 (first 10-digit number to appear n times) 🟢

**Status (Oct 20):** 🟢 approved Oct 19 with the 24 terms, the b-file and the statistics comment. The leading-zero comment was not added (optional).

```
DATA:  3141592653, 4392366484, 9526413073, 7454969632, 1459184231, 3955267283, 2669922945, 5263329541, 8858438113, 5762246467, 5762246467, 2907884134, 2612299524, 1829353999, 632270116, 3534265881, 3534265881, 3534265881, 3534265881, 2878326162, 866810261, 9561884206, 2200341226, 484926452
%H     Jeff Sponaugle, <a href="/A291600/b291600.txt">Table of n, a(n) for n = 1..10000</a>
%C     add:    Terms with fewer than 10 digits stand for strings with leading zeros: a(15) is 0632270116. - _Jeff Sponaugle_, Oct 18 2026
%C     add:    Among the first 10000 terms there are 158 distinct values. The most frequent is 5324965743 (1679 times, including the 824 consecutive terms that end at a(6829)), then 1036687475 (1278 times). a(10000) = 1036687475, whose 10000th appearance starts at digit 93872088331591 (counting the initial 3). - _Jeff Sponaugle_, Oct 18 2026
%E     a(7)-a(24) from _Jeff Sponaugle_, Oct 19 2026
```

The DATA line is 260 characters in the stored form (commas, no spaces), the
most that fits: a(25) = 484926452 would make it 270. OEIS counts the stored
form; for example, A197123's approved DATA is 249 characters stored, and
would be 269 with spaces.

`bfiles/b291600.txt` holds n = 1..10000, made by `pitable --nth 10 --batch
8G` over the first 9.39*10^13 digits on house1 (2026-10-18/19, 25:23 at
1.03G digits/s; house1 `~/pitable_run/nth10.log`). The second comment line is
optional.

**Checks.**
* The first 6 terms equal the published ones.
* The first 27 equal a separate 50G-digit run.
* For a(7), a(9) and a(13), pifind's complete list of occurrences puts the 7th,
  9th and 13th appearance exactly where pitable does: digits 1,465,599,242,
  3,268,706,870 and 10,362,747,925 of 3.14159....
* The method (bucket-sorted batches) equals a one-thread counter, term for
  term, on 5G digits of these files, and in 18 other settings for K = 7..9.

413 of the 10000 values have fewer than 10 digits (a leading 0), and the b-file
writes them without it, as the entry's style does.


## Addendum, 2026-10-17: A197123 and A159345 (repeat finder, mathg)

Separate from the piself edits above. Found with the minimizer/sort repeat
finder (`pimatchscan`/`pimatchsort`/`pimatchverify`, this directory) on mathg,
searching every window of the Google 100T y-cruncher set exhaustively: the
first 6.71*10^13 digits in one pass (a(27)), the first 9.01*10^13 in a
second (a(28)), and all 10^14 in a third (no 29-digit repeat). Every pass was
exhaustive, so each term is the earliest.

| # | Sequence | Edit | Detail | OEIS now (Oct 20) | Status |
|---|---|---|---|---|---|
| 58 | A197123 | 2 new terms, b-file | a(27) = 711821262143976465504520010, a(28) = 8210743259261319996337585126; `b197123.txt` n = 1..28 | b-file to n = 28 and your a(28) comment, approved Oct 17 | **🟢 Approved** |
| 59 | A159345 | **correction** + 2 new terms, b-file | a(26) is 11975559504013, not ...012; a(27) = 37428859010373, a(28) = 89693177626596; `bfiles/b159345.txt` n = 1..28 | a(26) corrected and b-file to n = 28, approved Oct 17 (DATA stops at a(27); a(28) would also fit, optional) | **🟢 Approved** |

### 58. A197123 (first n-digit substring to repeat in the decimal expansion of pi) 🟢

```
DATA:  append 711821262143976465504520010, 8210743259261319996337585126 (b-file b197123.txt has n = 1..28)
%C     add:    a(27) = 711821262143976465504520010 occurs at positions 20980082470081 and 37428859010347; a(28) = 8210743259261319996337585126 at 38799937093171 and 89693177626569 (positions counted from the first digit after the decimal point). Exhaustive search of the first 9.01*10^13 digits; no 29-digit substring repeats within them. - _Jeff Sponaugle_, Oct 17 2026
%E     a(27)-a(28) from _Jeff Sponaugle_, Oct 17 2026
```

The final pass over all 10^14 digits (2026-10-20) found no 29-digit repeat, so
a bound comment can go in as well:

```
%C     add:    a(29) does not have its second occurrence within the first 10^14 digits. - _Jeff Sponaugle_, Oct 20 2026
```

**Note to editors.** Each term was found twice over: once as the earliest
second occurrence in the exhaustive candidate verification, and again by
reading the digits at both positions with `pifind` and with `ycdtool`, an
independent reader. The digit either side differs at both occurrences, so
each match is maximal (exactly 27 and exactly 28 digits). The expected number
of n-digit repeats within N digits is N^2/(2*10^n): 2.25 of 27 digits were
expected in 6.71*10^13 and 2 were found; 0.41 of 28 digits in 9.01*10^13 and 1
was found.

### 59. A159345 (number of digits of pi needed to contain a repeated n-digit substring) 🟢

```
DATA:  3, 22, 63, 135, 555, 1301, 4607, 15441, 33852, 240488, 694409, 857993, 5563724, 9289707, 28048931, 129440103, 262527982, 1982424660, 8858170624, 17601613350, 69658148258, 122027419743, 486503740555, 1024968002057, 2564331708905, 11975559504013, 37428859010373, 89693177626596
%E     a(26) corrected and a(27)-a(28) added by _Jeff Sponaugle_, Oct 17 2026
```

a(n) is the position (after the decimal point, first digit = 1) of the last
digit of the second occurrence of A197123(n), i.e. that occurrence's start
plus n-1.  The same 10^14 pass gives the bound
`%C a(29) > 10^14. - _Jeff Sponaugle_, Oct 20 2026`. The full line is over the DATA length limit; `bfiles/b159345.txt`
carries all 28 terms.

**Note to editors.** The published a(26) = 11975559504012 is one too small.
The second occurrence of A197123(26) = 21381728990849390313328992 starts at
position 11975559503988 and so ends at 11975559504013 (the digits at
11975559503987..11975559504014 are `7 21381728990849390313328992 6`). Every
other published term, a(1)..a(25), agrees with the positions found here:
for example a(25) = 2564331708881 + 24 = 2564331708905.

### Digits at every position (read with `ycdtool dump`, 2026-10-17)

One digit of context either side; the bracketed digits are the term.

| Term | Position | Digits read |
|---|---|---|
| A197123 a(27), first occurrence | 20980082470081 | 2 [711821262143976465504520010] 3 |
| A197123 a(27), second occurrence | 37428859010347 | 7 [711821262143976465504520010] 4 |
| A197123 a(28), first occurrence | 38799937093171 | 9 [8210743259261319996337585126] 5 |
| A197123 a(28), second occurrence | 89693177626569 | 1 [8210743259261319996337585126] 4 |
| A197123 a(26), second occurrence (for the A159345 correction) | 11975559503988 | 7 [21381728990849390313328992] 6 |

## Addendum, 2026-10-17: the piself 1.10.0 run over the first 10^14 digits

`piself --doubles --missing --prefix` over all 1000 blocks of the Google 100T
y-cruncher set on house1: positions 1..10^14 in 11:53:39 (`~/piself_run/
piself_new3.log`, `records_new3.txt`). It reproduced every published term of
these sequences, apart from the errors noted here and in edit 52 (A323036,
whose new a(13)-a(14) are in edit 52 above).

| # | Sequence | Edit | Detail | OEIS now (Oct 20) | Status |
|---|---|---|---|---|---|
| 60 | A287994 | new term | a(13) = 20023129049131 | to a(13), ours, approved Oct 18, with the a(14) bound | **🟢 Approved** |
| 61 | A290977 | new term | a(13) = 6717465457217 | to a(13), ours, approved Oct 19, with "a(14) requires > 10^14 digits of Pi" and the corrected second Mathematica program | **🟢 Approved** |
| 62 | A228988 | new term | a(14) = 1000000002616 | to a(14), ours, approved Oct 18 | **🟢 Approved** |
| 63 | A260627 | **correction** + new term | a(11) is 99999999998, not 9999999998 (a typo: 10 digits); a(14) = 99999999999998 | to a(14) with the a(11) fix, ours, approved Oct 19, with the corrected Python program | **🟢 Approved** |

### 60. A287994 (first time an n-digit number appears twice in a row) 🟢

```
DATA:  24, 413, 326, 8239, 107472, 1632152, 9719518, 106235025, 1267602413, 11732857329, 82401465264, 1701747216801, 20023129049131
%C     replace: a(13) requires > 10^13 digits of Pi. - _Jeff Sponaugle_, Sep 01 2026
%C     with:    a(14) > 9.9999*10^13. - _Jeff Sponaugle_, Oct 17 2026
%E     a(13) from _Jeff Sponaugle_, Oct 17 2026
```

### 61. A290977 (first n-digit number to appear twice in a row) 🟢

**Status (Oct 20):** 🟢 approved Oct 19 with a(13), the reworded bound and the corrected second Mathematica program.

```
DATA:  3, 59, 209, 9314, 64015, 886287, 7348278, 85105027, 669926997, 6024801436, 73533771380, 405287536357, 6717465457217
%C     replace: a(13) occurs past 10^13 digits of Pi. - _Jeff Sponaugle_, Aug 31 2026
%C     with:    a(14) occurs past 9.9999*10^13 digits of Pi. - _Jeff Sponaugle_, Oct 17 2026
%E     a(13) from _Jeff Sponaugle_, Oct 17 2026
```

The block starts at decimal place 20023129049131 = A287994(13). The digits
from 20023129049130 read `9 [6717465457217][6717465457217] 4`. The first
doubled 13-digit block of any kind starts there too: no block with a leading
zero came first.

**In the draft (Oct 18-19):**
* The bound now reads "a(14) requires > 10^14 digits of Pi", as Michael S.
  Branicky suggested.
* Alper Ferudun noted that the second Mathematica program (Robert G. Wilson
  v) returns positions.

**The programs, checked Oct 19:**
* **Mathematica #2 is wrong.** It returns 24, 413, 326, 8239, 107472,
  1632152, the positions, which are A287994. Alper's change makes it return
  the DATA:

  ```
  pi = StringDrop[ ToString[ N[Pi, 1632200]], 2]; f[n_] := Block[{k = 1}, While[ StringTake[pi, {k, k +n -1}] != StringTake[pi, {k +n, k +2n -1}], k++]; FromDigits[ StringTake[pi, {k, k +n -1}]]]; Array[f, 6] (* _Robert G. Wilson v_, Aug 17 2017, corrected by _Alper Ferudun_, Oct 18 2026 *)
  ```

  This was checked by emulating both versions in Python; there is no
  Mathematica here. Alper reports the same positions from the real program.
* **The other three are correct.** The first Mathematica program (De
  Vlieger, emulated) gives 3, 59, 209, 9314. The PARI program, run in gp,
  gives 3, 59, 209, 9314. The Python program, run, gives 3, 59, 209, 9314,
  64015.
* **Optional Python fix.** Its leading-zero test `s[0] != 0` compares a
  character with the integer 0, so it is always true. `s[0] != '0'` is what
  was meant. No term changes, because no leading-zero block comes first for
  any n up to 13.

### 62. A228988 (smallest number missing from the first 10^n digits after the point) 🟢

```
DATA:  0, 12, 103, 1001, 10000, 14523, 106945, 1001823, 10007363, 100023783, 1000020346, 10000031203, 100000070502, 1000000002616
%E     a(14) from _Jeff Sponaugle_, Oct 17 2026
```

Every number below 10^12 occurs in the first 10^14 digits, since every
12-digit string has appeared by A036903(12) = 27261146164637. So a(14) is the
smallest 13-digit number missing, 10^12 + 2616: 1000000000000 through
1000000002615 all occur, and 1000000002616 does not. A missing 13-digit
string is expected about once per 22,000 numbers, so 2616 is unremarkable.

### 63. A260627 (largest n-digit number missing from the first 10^n digits after the point) 🟢

**Status (Oct 20):** 🟢 approved Oct 19 with the a(11) fix, a(14) and the corrected Python program below.

```
DATA:  8, 96, 997, 9997, 99997, 999997, 9999997, 99999991, 999999998, 9999999999, 99999999998, 999999999998, 9999999999998, 99999999999998
%E     a(11) corrected and a(14) added by _Jeff Sponaugle_, Oct 17 2026
```

**Note to editors.** The published a(11) = 9999999998 has only 10 digits, so
it cannot be the largest missing 11-digit number. pifind over the first 10^11
digits finds 99999999999 once (at decimal place 27014073304) and 99999999998
not at all, so a(11) = 99999999998, which is also what the scan reports.

For a(14): fourteen 9s occur in the first 10^14 digits (the run of at least
14 nines at A048940(14) = 5758910552709), and 99999999999998 does not.

**Draft discussion (Oct 18).** Alper Ferudun noted that the entry's existing
Python program prints a(5) = 99998, while 99998 occurs at decimal position 764
and a(5) = 99997. Its `f.read` calls move through consecutive blocks instead of
rereading the first 10^n digits each time.

**Confirmed (Oct 19).** Run as published on a 1B-digit file, the program prints
99998, 999998 and 99999992 for a(5), a(6) and a(8), where DATA has 99997,
999997 and 99999991. Each read starts where the previous one stopped, so for
a = 5 it searches digits 11,109..111,108 instead of the first 100,000. The
first occurrences of 99998 (position 764), 999998 (763) and 99999992
(3,389,380) all come before the block searched for their length. Two smaller
faults:
* The first read includes the "3.".
* The candidates stop at 10^a - 2, so 99...9 is never tried.

The corrected program prints a(1)-a(9) exactly as in DATA. Replace the PROG
section with this, and reply in the draft's discussion:

```
(Python)
with open("pi-billion.txt", "r") as f:
    pi = f.read()[2:]  # the digits after "3."
for a in range(1, 10):
    for x in range(10**a - 1, 10**(a-1) - 1, -1):
        if pi.find(str(x), 0, 10**a) == -1:  # not within the first 10^a digits
            print(a, x)
            break
# _David Consiglio, Jr._, Nov 11 2015, corrected by _Jeff Sponaugle_, Oct 19 2026
# using the file http://stuff.mit.edu/afs/sipb/contrib/pi/pi-billion.txt
```

### How the missing numbers were found

Workers recorded which numbers occur in windows ending within the first 10^n
digits, for n up to 14. The numbers tracked were 10^(n-2) .. 10^(n-2) + 2^20
for A228988 and the top 2^16 n-digit numbers for A260627. The run reproduced
all 13 published terms of A228988 and 12 of A260627's 13; the 13th is the
a(11) typo above. The same code matched brute force on synthetic digits.

## Addendum, 2026-10-17: A076106 and A076130 a(12) (pitable)

`pitable --last-prime 12` on house1 over the Google 100T y-cruncher set
(`~/pitable_run/lp12.log`), 4:25:06 in all.

| # | Sequence | Edit | Detail | OEIS now (Oct 20) | Status |
|---|---|---|---|---|---|
| 64 | A076106 | new term | a(12) = 654557626441 | to a(12), ours, approved Oct 19, with "a(13) requires > 10^14 digits of Pi" | **🟢 Approved** |
| 65 | A076130 | new term | a(12) = 23156623403172 | to a(12), ours, approved Oct 19, with "a(13) requires more than 10^14 digits of Pi" | **🟢 Approved** |

### 64. A076106 (the last n-digit prime to appear in the digits of Pi, ignoring the initial 3) 🟢

**Status (Oct 20):** 🟢 approved Oct 19 with the bound "a(13) requires > 10^14 digits of Pi".

```
DATA:  7, 73, 373, 9337, 35569, 805289, 9271903, 43927427, 342263843, 7530425897, 70676925127, 654557626441
%C     remove: a(12) estimated to need ~26 trillion digits of Pi. - _Jeff Sponaugle_, Aug 29 2026
%E     a(12) from _Jeff Sponaugle_, Oct 17 2026
```

### 65. A076130 (the position where that prime first appears) 🟢

**Status (Oct 20):** 🟢 approved Oct 19 with the bound "a(13) requires more than 10^14 digits of Pi".

```
DATA:  13, 299, 5229, 75961, 715492, 11137824, 135224164, 1541659153, 20252853413, 238602469714, 2192839682323, 23156623403172
%C     remove: a(12) estimated to need ~26 trillion digits of Pi. - _Jeff Sponaugle_, Aug 29 2026
%E     a(12) from _Jeff Sponaugle_, Oct 17 2026
```

**How it was found.** There are 33,489,857,205 twelve-digit primes.
* **Phase 1** marked every 12-digit window starting in the first
  12,028,435,814,403 positions in a bitmap. 200,195 of the primes were unseen.
* **Phase 2** scanned on from there, in order, for the first occurrence of
  each of those 200,195. The last one to appear is 654557626441, at decimal
  place 23156623403172, after the scan had covered 2.32*10^13 digits.

The coupon-collector estimate was 10^12 (ln 3.35*10^10 + 0.58) = 2.48*10^13
digits, with a spread of about 1.3*10^12.

**Checks.**
* The digits from 23156623403171 read `6 [654557626441] 9` (with `ycdtool`).
* 654557626441 is prime, by Miller-Rabin and by trial division.
* The same program reproduced a(1)-a(10) of both sequences. Jeff's separate
  `a076106` program found a(8)-a(11).
