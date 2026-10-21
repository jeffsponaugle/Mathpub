# OEIS submissions — status board

**Last checked against the live OEIS: 2026-10-19** (previous check: 2026-10-03).
This check covered the raw entries (`oeis.org/search?q=id:…&fmt=text`), the full
revision history and draft page of each related entry, the whole draft queue
(413 pending drafts), and a term search for every candidate sequence. OEIS
changes over time, so re-check right before submitting.

**Legend**

| | Meaning |
|---|---|
| 🟢 | Done: in OEIS, nothing left to do |
| 🟡 | Partly done, or waiting on someone else |
| 🔴 | To do: still needs a submission or edit from us |
| ⚪ | Not possible yet: needs computation or code first |

## Status board

| | # | Item | OEIS today | What still needs to happen |
|---|---|---|---|---|
| 🟡 | 1 | **A253316 a(6)** = 4972955852202492 | 🟢 Term in OEIS (Kirill Khoruzhii, approved Sep 28).<br>🟢 Your confirmation is in the review discussion (Sep 28). | 🔴 Propose an edit adding a link to our C program, optionally with an "a(6) confirmed" line. The published entry has neither. |
| 🔴 | 2 | No distinct rows/columns rule: 1, 2, 90, 11222, 12413918 | Not in OEIS, no draft | ⚪ Compute n = 5, 6 (recommended), then 🔴 submit as a new sequence |
| 🔴 | 3 | Up to rotation, reflection, 0↔1 swap: 1, 1, 10, 321, 259400 | Not in OEIS, no draft | ⚪ Compute n = 5, 6 (recommended), then 🔴 submit |
| 🔴 | 4 | Up to rotation and reflection: 1, 1, 13, 589, 516478 | Not in OEIS, no draft | Same as #3; submit together |
| 🔴 | 5 | Distinct rows only: 1, 2, 72, 5868, 6417612 | Not in OEIS, no draft | Optional and low priority (may be judged derivative) |
| 🔴 | 6 | A177790 cross-references | Unchanged (rev #41, Sep 27); no pending edit | Propose `Cf. A253316, A398298.` |
| ⚪ | 7 | A253316 a(7) | Unknown; entry keeps keyword `more` | Needs the n = 7 port and weeks on the 4 TB machine |
| ⚪ | 8 | Rectangular 2m × 2n Takuzu arrays | Not in OEIS | Needs a non-square version of the program |
| 🟡 | 9 | **New:** A401261, minimum clues for a unique Takuzu puzzle (Khoruzhii's draft) | Draft, proposed Oct 19, under review | Nothing from us. Cite it in #2–#5 once approved |

## What changed since the Oct 3 check

- 🆕 **A401261** draft (Kirill Khoruzhii, Oct 19): "Minimum number of clues in a
  uniquely solvable 2n X 2n Takuzu puzzle", terms 1, 4, 5, 7, 8, 10. It is the
  only Takuzu-related draft in the queue (see #9).
- 🔍 **Found in the A253316 revision history** (it predates Oct 3 but was not
  checked then): your discussion comments from the a(6) review on Sep 28. This
  part of #1 is done, but discussion comments live only in the history, not in
  the published entry.
- **No other changes.** A253316 is still revision #30. Its temporary `changed`
  keyword has dropped off, leaving `nonn,more`. A177790, A398298, A058527 and
  A003440 are unchanged and none has a pending edit. None of #2–#5 appears in
  OEIS or in the draft queue.

## To-do, in priority order

- [ ] 🔴 **#1** Propose the A253316 edit: attach `a253316.c` and add the `%H`
      program link, optionally with the `%E` confirmation line. Ready now.
- [ ] ⚪ **#2, #3/#4** Compute n = 5 and n = 6. This needs a small variant mode
      in `a253316.c` for #2, and fixed-point counting code for #3/#4 (see
      "Extending the new sequences").
- [ ] 🔴 **#2** Submit as a new sequence; it can go now with 5 terms, but is
      stronger with 7.
- [ ] 🔴 **#3 + #4** Submit as new sequences, same as #2.
- [ ] 🔴 **#6** Propose the A177790 cross-reference edit. Small; ready now.
- [ ] 🔴 **#5** Optional.
- [ ] 🟡 **#9** When A401261 is approved, add `A401261` to the `Cf.` lines of #2–#5.
- [ ] ⚪ **#7** a(7): plan the n = 7 port for the 4 TB machine.

---

## 🟡 1. A253316 — a(6): confirmed in discussion, program link still to add

### Published entry (unchanged since Sep 28)

```
%I A253316 #30 Sep 28 2026 14:46:38
%S A253316 1,2,72,4140,4111116,48183195384,4972955852202492
%N A253316 Number of 2n X 2n Takuzu grids.
%H A253316 Kirill Khoruzhii, <a href="/A253316/a253316_2.cpp.txt">C++ program for computing a(n), n = 0..6</a>
%H A253316 Wikipedia, <a href="https://en.wikipedia.org/wiki/Takuzu">Takuzu</a>
%Y A253316 Cf. A058527.
%Y A253316 Number of possible rows equals A177790.
%K A253316 nonn,more
%O A253316 0,2
%A A253316 _Brian Kell_, Dec 30 2014
%E A253316 a(5) from _Frans J. Faase_, Dec 14 2015
%E A253316 a(6) from _Kirill Khoruzhii_, Sep 27 2026
```

### 🟢 Done: the review discussion (from the revision history)

| When (EDT) | Who | What |
|---|---|---|
| Sep 27, 19:10 | Kirill Khoruzhii | Proposed a(6) = 4972955852202492, computed in about 7 hours on 96 threads (2 × Xeon Gold 6342). Also suggested citing A177790 instead of A003440 for the number of possible rows. |
| Sep 28, 11:45 | Jeff Sponaugle | Asked whether the program reproduces the earlier terms. |
| Sep 28, 12:41 | Kirill Khoruzhii | Yes; a(5) takes a few seconds. |
| Sep 28, 13:19 | Jeff Sponaugle | "I can confirm this is correct - I built a tool in C to compute and found the same answer, although it only took at 25 mins on 12 ARM cores." |
| Sep 28, 14:46 | Michael De Vlieger | Approved (revision #30). |

### 🔴 Still to do: put the confirmation and the program into the entry

The approved entry has no link to our program and no confirmation line. The
discussion is only visible in the history. Two reasons the program is worth
adding:

- **Different algorithm, about 100× less compute.** Khoruzhii's program
  enumerates the first 9 rows and counts the last 3 from a bitmap index. That is
  about 650 single-thread hours per its header, consistent with 7 hours on 96
  threads. Ours splits the grid between rows 6 and 7 and counts compatible
  top/bottom halves for each symmetry class of middle-row pairs. It took 31
  minutes on 14 threads, about 7 CPU-hours.
- **Checked internally twice.** Two full runs used two independent
  pair-counting methods (bitset and inclusion–exclusion). All 5548 work units
  agree (`compare_ckpt.sh`). The self-test reproduces n = 1..5, and symmetry
  orbit checks pass on n = 6.

Proposed edit. Attach `a253316.c` in the edit form; OEIS assigns the file name
(probably `a253316_3.c.txt`). OEIS writes the plain name in `%H` lines and
`_Name_` in `%E` lines.

```
%H A253316 Jeff Sponaugle, <a href="/A253316/a253316_3.c.txt">C program (meet-in-the-middle; a(6) in about 7 CPU-hours)</a>
%E A253316 a(6) confirmed by _Jeff Sponaugle_, Sep 28 2026
```

The `%E` line is optional, since the confirmation is already on record in the
discussion. The program link is the main addition.

---

## 🔴 2. New sequence: no distinctness rule

**OEIS:** no match for `2,90,11222,12413918`, `1,2,90,11222`,
`90,11222,12413918` or `12413918`. No related draft in the queue. Last checked
Oct 19.

```
%N Number of 2n X 2n 0-1 matrices with n ones in each row and each column and no three consecutive equal entries in any row or column.
%C These are the Takuzu grids of A253316 without the requirement that all rows and all columns be distinct.
%C a(n) <= A058527(n), with equality for n <= 2 (a run of three is impossible in a balanced line of length 4).
%S 1,2,90,11222,12413918
%Y Cf. A058527, A177790 (number of possible rows), A253316.
%K nonn,more
%O 0,2
%A _Jeff Sponaugle_, <date>
```

**Provenance.** n ≤ 4 by brute force (`tools/variants_bruteforce.c`). M(4) was also
reproduced by an independent row-by-row dynamic program during development.

---

## 🔴 3 and 4. New sequences: Takuzu grids up to symmetry

**OEIS:** no match for `1,10,321,259400`, `10,321,259400`, `1,13,589,516478`,
`13,589,516478` or `516478`. The keyword search `takuzu` returns only A253316,
A398298 and A177790. Last checked Oct 19.

```
%N Number of 2n X 2n Takuzu grids up to rotations, reflections and complementation (interchanging 0 and 1).
%C See A253316 for the definition of a Takuzu grid.
%S 1,1,10,321,259400
%Y Cf. A253316.
%K nonn,more
%O 0,3
```

```
%N Number of 2n X 2n Takuzu grids up to rotations and reflections.
%S 1,1,13,589,516478
%Y Cf. A253316.
%K nonn,more
%O 0,3
```

**Provenance.** n ≤ 4 by canonical forms over all grids, cross-checked with
Burnside's lemma (`tools/symmetry_classes.c`). Both methods agree for every n.

### Burnside fixed-point counts (for comments, and for extending to n = 5, 6)

| n | identity | rot 90° | rot 180° | rot 270° | flip top↔bottom | flip left↔right | transpose | anti-transpose |
|---|---|---|---|---|---|---|---|---|
| 1 | 2 | 0 | 2 | 0 | 0 | 0 | 2 | 2 |
| 2 | 72 | 0 | 8 | 0 | 0 | 0 | 12 | 12 |
| 3 | 4140 | 0 | 156 | 0 | 0 | 0 | 208 | 208 |
| 4 | 4111116 | 8 | 2996 | 8 | 0 | 0 | 8848 | 8848 |

The same symmetries composed with complementation:

| n | complement | rot 90° | rot 180° | rot 270° | flip top↔bottom | flip left↔right | transpose | anti-transpose |
|---|---|---|---|---|---|---|---|---|
| 1 | 0 | 2 | 0 | 2 | 2 | 2 | 0 | 0 |
| 2 | 0 | 4 | 0 | 4 | 24 | 24 | 0 | 0 |
| 3 | 0 | 8 | 0 | 8 | 204 | 204 | 0 | 0 |
| 4 | 0 | 80 | 32 | 80 | 9192 | 9192 | 0 | 0 |

Five columns are always 0. A flip would repeat rows (top↔bottom) or columns
(left↔right). Complementation alone cannot fix a grid. Complement∘transpose and
complement∘anti-transpose would need an entry on the diagonal (or anti-diagonal)
equal to its own complement.

---

## 🔴 5. New sequence: distinct rows only (optional)

**OEIS:** no match for `2,72,5868,6417612`, `1,2,72,5868`, `72,5868,6417612` or
`6417612`. Last checked Oct 19.

```
%N Number of 2n X 2n 0-1 matrices with n ones in each row and each column, no three consecutive equal entries in any row or column, and all rows distinct.
%C By transposition, also the number of such matrices with all columns distinct.
%S 1,2,72,5868,6417612
%Y Cf. A253316, A058527.
%K nonn,more
%O 0,2
```

This is lower priority, since editors may consider it too close to #2 and A253316.
For reference, the brute-force split for n = 4 (`tools/variants_bruteforce.c`):

| n = 4 | count |
|---|---|
| all balanced, no-three-in-a-row grids (#2) | 12413918 |
| rows and columns distinct (A253316) | 4111116 |
| rows distinct, some columns repeated | 2306496 |
| columns distinct, some rows repeated | 2306496 |
| both a repeated row and a repeated column | 3689810 |

---

## 🔴 6. Minor edit: A177790 cross-references

A177790 (number of valid rows: 1, 2, 6, 14, 34, 84, 208, 518, 1296, …) is cited by
A253316 and A398298. Its own cross-reference line is still only
`Equals twice A003440 …`, and there is no pending edit. Proposed:

```
%Y A177790 Cf. A253316, A398298.
```

---

## 🟡 9. New related draft: A401261 (not ours)

| Field | Draft content (proposed Oct 19 2026 by Kirill Khoruzhii, under review) |
|---|---|
| Name | Minimum number of clues in a uniquely solvable 2n X 2n Takuzu puzzle. |
| Data | 1, 4, 5, 7, 8, 10 (n = 1..6) |
| Links | Two C++ programs: one shows at least a(n) clues are needed, one shows a(n) clues suffice |
| Cross-refs | Cf. A253316 |
| Keywords | nonn, hard, more |

**Action for us:** none now. Once it is approved, add `A401261` to the `Cf.`
lines of #2–#5. Checking its terms independently would need a puzzle solver,
not this counting program.

---

## Related entries: no action needed

| | Entry | Revision / last change | Pending draft | Notes |
|---|---|---|---|---|
| 🟢 | A398298 (valid row patterns, Stef Bordo) | #28, Aug 13 2026 | none | Already cites A177790 and A253316 |
| 🟢 | A058527 (balanced 0-1 matrices) | #61, Jun 28 2026 | none | Already cites A253316. Will need `Cf.` to #2 once that has a number; editors usually add it. |
| 🟢 | A003440 (A177790 / 2) | #50, Jul 06 2023 | none | Nothing to do. A253316 now correctly cites A177790. |

---

## ⚪ 7 and 8. Not possible yet

- **a(7)** (14 × 14). Estimated around 10²¹–10²². It needs about 1.1×10¹⁵
  half-grids of work, roughly 9–12 CPU-years, and up to about 5 TB per work unit.
  That is plausible only on the 4 TB machine, over weeks, after porting the
  program to n = 7.
- **Rectangular 2m × 2n Takuzu arrays.** No such table exists in OEIS. The seam
  method generalizes to rectangles, but `a253316.c` is square-only today.

---

## Extending the new sequences before submitting

OEIS favours more than 4–5 terms. Rough effort with what we have:

| Sequence | n = 5 | n = 6 | n = 7 |
|---|---|---|---|
| #2 (no distinctness) | minutes | under an hour (no pair checks needed) | about 10¹⁵ half-grids to enumerate but only small histograms to keep: roughly a week on this Mac, about a day on a large server |
| #3 / #4 (up to symmetry) | new code for the fixed-point counts; minutes of compute | same code; the 180°-rotation and complement∘flip counts need one pass over all ~10¹⁰ top halves (minutes), the transpose counts a separate small search | no |
| #5 (distinct rows only) | minutes | similar to the a(6) run or less | no |

#2 and #5 need a small "variant" mode in `a253316.c`: allow repeated rows and
equal middle rows, and drop one or both distinctness tests.

## How to submit

1. **Account.** Log in at <https://oeis.org/login>. You already have an account;
   the A253316 history shows your edits.
2. **Edit an existing entry** (#1, #6). Open the entry, click **edit**, add the
   lines, attach the program file, and submit for review.
3. **New sequence** (#2–#5). Use <https://oeis.org/Submit.html>. Check the format
   against the [Style Sheet](https://oeis.org/wiki/Style_Sheet): name, terms,
   offset, comments, cross-references, keywords and author.
4. **Programs.** `a253316.c` is about 1600 lines, so attach it as a file rather
   than an inline `%o` program. The small tools in `tools/` are short enough for
   inline `%o (C)` lines or attachments.
5. **Review.** Editors review each change, usually within days to a few weeks;
   expect questions or edits. Re-check the live entries just before submitting.

## Files backing these numbers

| File | Supports |
|---|---|
| `a253316.c`, `a253316_n6.ckpt`, `a253316_n6_ie.ckpt`, `compare_ckpt.sh` | #1: a(6), two independent full runs |
| `tools/variants_bruteforce.c` | #2, #5: n ≤ 4 |
| `tools/symmetry_classes.c` | #3, #4: n ≤ 4, with the Burnside tables |
