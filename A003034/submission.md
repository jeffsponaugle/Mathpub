# A003034 — submission notes (draft, Nov 9-12 2026)

Nothing here has been submitted. Text meant for OEIS is in code blocks so it can be
pasted as is. Everything behind a(15)..a(20) is finished. For a(21) the lower bound is
14 since Nov 11: level 13 is complete (three types with 13 simple points, none
stretchable), and since Nov 12 a second run of that level, which found the same three
types, is behind it. Nothing is running: level 14, which would decide between
a(21) = 14 and a(21) = 15, was stopped on Nov 12 at 221 of its 2400 parts (Jeff's
decision) and can be taken up again from there (section 7, **PAUSED**).
Section 6 is the checklist to go through before submitting.

## 1. The sequence and the live entry

A003034 (M2275), "Sylvester's problem: minimal number of ordinary lines through n points
in the plane." An ordinary line is a line through exactly two of the points; the n points
must not all lie on one line. Offset 3; keywords nonn, hard, nice; author N. J. A. Sloane.

Live entry (rev #27, May 30 2026; history checked Nov 10 2026: no pending edit, the
last two revisions are link fixes by Sean A. Irvine):

```
%S 3,3,4,3,3,4,6,5,6,6,6,7                                   (a(3) .. a(14))
%C An ordinary line contains exactly 2 points. The problem is to place n points, not all on a line, so as to minimize the number of ordinary lines.
%C Pach and Sharir give the following table for n >= 3: 3, 3, 4, 3, 3, 4, 6, 5, 6, 6, 6, 7, ?, 8, ?, 9, ?, ?, ?, 11, ... - _N. J. A. Sloane_, Dec 01 2010
%F Kelly and Moser showed that a(n) >= ceiling(3n/7); Csima and Sawyer showed that a(n) >= floor(6n/13) except for n=7.
```

It has no EXAMPLE, CROSSREFS or EXTENSIONS section. References: Brakke; Croft, Falconer
and Guy; Grünbaum; Hansen; Pach and Sharir; Sloane and Plouffe. Links: Borwein and Moser;
Crowe and McKee; Csima and Sawyer; Kelly and Moser (spelled "Kelley" in the link line).

What is known (dual form: n lines, not all through one point; a *simple point* lies on
exactly two of them; t_k = number of points on exactly k lines):

| fact | source |
|---|---|
| a(n) >= 3 for all n; t_2 = 3 + sum_{k>=4} (k-3) t_k + sum over faces (sides - 3) | Melchior 1941 |
| a(n) >= 3n/7 | Kelly and Moser 1958 |
| a(n) >= 6n/13 for n != 7, also for pseudolines | Csima and Sawyer 1993 |
| a(n) <= n/2 (n even, n >= 6); a(n) <= 3*floor(n/4) (n odd, n >= 7) | Böröczky's examples, in Crowe and McKee 1968 |
| a(13) = 6 | McKee's example, in Crowe and McKee 1968 |
| equality in the two upper bounds for all sufficiently large n | Green and Tao 2013 |
| a(15) = 9 | Bu, Gill and Yi, Sept 2026 preprint (Zenodo, not refereed, not in OEIS) |

So for even n from 6 to 24 the two bounds meet: a(n) = n/2, in particular a(16) = 8,
a(18) = 9, a(20) = 10, a(22) = 11, a(24) = 12. The "?" for n = 20 in the Pach-Sharir
table quoted in the entry is therefore out of date. Before this work the open odd cases
were a(17) in 8..12 and a(19) in 9..12 (as stated in the preprint) and a(21) in 10..15
(Csima-Sawyer and Böröczky; now 13..15, see section 5).

## 2. What could be updated

| item | proposal | status |
|---|---|---|
| DATA | add a(15)..a(20) = 9, 8, 12, 9, 12, 10 | ready: both programs agree on every level behind a(17) and a(19) |
| COMMENTS | even n <= 24; credit for a(15); the new results a(17) = a(19) = 12; pattern for odd n; bounds for a(21) | text in section 3; a(21) >= 14 is ready (levels 12 and 13 each run twice with program 2, same result both times) |
| FORMULA | sharpen "floor(6n/13)" to "ceiling(6n/13)"; add the upper bounds and a(n) = n/2 for even n <= 24 | ready |
| EXAMPLE | point sets attaining a(17) and a(19) | ready (checked in exact arithmetic) |
| LINKS | Bu-Gill-Yi preprint; Green-Tao; programs and certificates | ready, the program link needs the repository pushed |
| LINKS (fix) | "L. M. Kelley" should be "L. M. Kelly" | optional |
| KEYWORD | add "more" | optional |
| EXTENSIONS | a(15)-a(20) | ready |
| supporting file | `certificates.txt`: the five non-stretchable arrangements with Pappus certificates | ready (5 kB) |
| supporting file (with the a(21) comment) | `results/n21_T13_certificates.txt`: the three types of 21 pseudolines with 13 simple points, with Pappus certificates | ready (5 kB) |
| new sequence (optional) | the same minimum for pseudolines: differs first at n = 17 | draft in section 7; not in OEIS (searched Nov 10 2026) |

## 3. Proposed edit (paste-ready)

DATA

```
3, 3, 4, 3, 3, 4, 6, 5, 6, 6, 6, 7, 9, 8, 12, 9, 12, 10
```

COMMENTS (new lines; leave the existing two as they are)

```
a(n) = n/2 for even n with 6 <= n <= 24: the Csima-Sawyer bound gives a(n) >= ceiling(6n/13) = n/2 for these n, and Böröczky's examples (the vertices of a regular (n/2)-gon together with the n/2 points at infinity in the directions of its sides and diagonals; see Crowe and McKee) have n/2 ordinary lines. So in the table above the "?" for n = 20 is 10, and a(22) = 11, a(24) = 12. - _Jeff Sponaugle_, Nov 10 2026
```

```
a(15) = 9 was proved by Bu, Gill and Yi (2026) by a computer classification of the partial linear spaces on 15 points with at most 8 ordinary lines. - _Jeff Sponaugle_, Nov 10 2026
```

```
a(17) = a(19) = 12, by an exhaustive computer search in the dual setting, for arrangements of pseudolines. An arrangement of 17 pseudolines, not all through one point, has at least 10 simple points, and exactly four combinatorial types have fewer than 12 (three with 10, one with 11). An arrangement of 19 pseudolines has at least 11 simple points, and exactly one type has fewer than 12. None of these five arrangements is stretchable (each violates Pappus's theorem), and 12 ordinary lines are attained (see Example). So 17 is the smallest n for which some arrangement of n pseudolines has fewer simple points than every arrangement of n lines. - _Jeff Sponaugle_, Nov 10 2026
```

```
For odd n the known values are a(n) = 3*floor(n/4) for n = 7, 9, 11, 15, 17, 19, and a(13) = 6. Green and Tao proved that a(n) = n/2 for even n and a(n) = 3*floor(n/4) for odd n when n is sufficiently large. - _Jeff Sponaugle_, Nov 10 2026
```

a(21) — use the best bound proved when submitting (see section 5). Since Nov 11 it is
14: no arrangement of 21 pseudolines has 12 or fewer simple points, exactly three
combinatorial types have 13, and none of the three is stretchable (program 2 only):

```
14 <= a(21) <= 15: an arrangement of 21 pseudolines, not all through one point, has at least 13 simple points, and the three combinatorial types with exactly 13 are not stretchable (each violates Pappus's theorem). - _Jeff Sponaugle_, Nov 11 2026
```

What is behind it: level 12 (empty) and level 13 (the three types) were each run twice
with program 2, the second time with the other orbit representative, and the two runs
of level 13 give the same three types (section 5). Program 1 was not run at these
levels. (The weaker comment "13 <= a(21) <= 15" that stood here while level 13 had only
one run is no longer needed.)

Level 14 would replace it: a stretchable arrangement there gives a(21) = 14 with an
explicit point set, none gives a(21) = 15. It is **PAUSED** at 221 of 2400 parts
(section 7), so "14 <= a(21) <= 15" is the comment to use for now.

FORMULA (replace the existing line by the first one, add the other two)

```
Kelly and Moser showed that a(n) >= ceiling(3n/7); Csima and Sawyer showed that a(n) >= ceiling(6n/13) except for n=7.
a(n) <= n/2 for even n >= 6 and a(n) <= 3*floor(n/4) for odd n >= 7 (Böröczky's examples, see Crowe and McKee), with equality for all sufficiently large n (Green and Tao). - _Jeff Sponaugle_, Nov 10 2026
a(n) = n/2 for even n, 6 <= n <= 24. - _Jeff Sponaugle_, Nov 10 2026
```

Note for the editors on the first line: Csima and Sawyer prove t_2 >= 6n/13, so the
integer bound is the ceiling; "floor" is true but weaker and does not give a(16) = 8.

EXAMPLE

```
a(17) = 12: the vertices and the center of a regular octagon together with the 8 points at infinity in the directions of its sides and diagonals. These 17 points span 12 ordinary lines, 24 lines with 3 points, 4 lines with 4 points and the line at infinity with 8 points.
a(19) = 12: the vertices of a regular decagon together with 9 of the 10 points at infinity in the directions of its sides and diagonals, the omitted direction being one that is not parallel to a side. These 19 points span 12 ordinary lines, 41 lines with 3 points and the line at infinity with 9 points.
```

Optional third line (there are exactly two combinatorial types of 17 points with 12
ordinary lines; this is the other one):

```
a(17) = 12 is also attained by the vertices of a regular nonagon together with 8 of the 9 points at infinity in the directions of its sides and diagonals: 12 ordinary lines, 32 lines with 3 points and the line at infinity with 8 points.
```

LINKS (add; the Green-Tao DOI resolves to Springer — confirm the title on that page when pasting)

```
Bryan Zachary Bu, Karam Gill, and Hyunjun Yi, <a href="https://doi.org/10.5281/zenodo.23343345">Fifteen points determine at least nine ordinary lines</a>, Zenodo, 2026.
Ben Green and Terence Tao, <a href="https://doi.org/10.1007/s00454-013-9518-9">On sets defining few ordinary lines</a>, Discrete Comput. Geom., 50 (2013), 409-468; <a href="https://arxiv.org/abs/1208.4714">arXiv:1208.4714</a>.
Jeff Sponaugle, <a href="/A003034/a003034.txt">The arrangements of 17 and 19 pseudolines with fewer than 12 simple points, with Pappus certificates</a>
Jeff Sponaugle, <a href="https://github.com/jeffsponaugle/Mathpub-/tree/main/A003034">C programs, checks and notes</a>
```

The third line needs `certificates.txt` uploaded as a supporting file (OEIS names it
a003034.txt); drop the line if the file is not uploaded. The fourth needs the folder
pushed to GitHub first (nothing is committed yet).

LINKS (optional fix of an existing line): "L. M. Kelley" -> "L. M. Kelly".

KEYWORD

```
nonn,hard,nice,more
```

EXTENSIONS

```
a(15)-a(20) from _Jeff Sponaugle_, Nov 10 2026 (a(15) is due to Bu, Gill and Yi)
```

## 4. Notes to go with the submission (discussion box)

```
a(15) = 9 is the result of the Sept 2026 preprint of Bu, Gill and Yi (Zenodo, not yet refereed). I confirmed the lower bound independently, and for pseudolines too: no arrangement of 15 pseudolines has 8 or fewer simple points.
a(16) = 8, a(18) = 9 and a(20) = 10 are not new: Csima-Sawyer lower bound ceiling(6n/13) plus Böröczky's examples. They are needed to continue the data past a(15).
a(17) = 12 and a(19) = 12 are new (the preprint gives 8..12 and 9..12).
Method: search in the dual. One line of the arrangement is put at infinity; the others form a wiring diagram, swept from left to right, each step being a crossing of k >= 2 adjacent wires (a point on k lines). By Euler's formula t_2 = 3 + sum_{k>=4} (k-3) t_k + sum over faces (sides - 3), so a search for t_2 <= T has a budget of T - 3 to spend on points of multiplicity >= 4 and on faces with more than 3 sides; a branch is cut when the budget is exceeded. Every straight-line arrangement appears, as do non-stretchable pseudoline arrangements, which are removed afterwards.
Results: 17 pseudolines: none with t_2 <= 9, three combinatorial types with t_2 = 10, one with t_2 = 11. 19 pseudolines: none with t_2 <= 10, one type with t_2 = 11. All five violate Pappus's theorem; the supporting file lists them with the nine points of a Pappus configuration each, which can be checked by hand. The upper bound 12 is attained by the examples in the entry (verified in exact arithmetic over Q(sqrt 2) and Q(sqrt 5)).
Checks: two programs written independently of each other (different normal form for the sweep, different choice of the line at infinity, different pruning) give the same lists up to isomorphism for every level above. Both reproduce a(3)..a(16) and the complete list of arrangements of up to 9 pseudolines (1, 2, 4, 9, 22, 65, 365 types for n = 3..9), and for 12 to 16 points they find exactly the known extremal sets. The second program was also run with the Euler bound as its only pruning rule.
```

The last sentence is now true for every level above: the Euler-bound-only runs of the
second program cover n = 15, 17 and 19 completely (the last one, 19 lines with at most
11 simple points, finished Nov 10 12:24 UTC).

If the a(21) comment is included, add this line:

```
a(21) >= 14: the second program finds no arrangement of 21 pseudolines with 12 or fewer simple points (2.1*10^12 search nodes; repeated using the other representative of each symmetry class, 2.9*10^12 nodes). With 13 simple points it finds exactly three combinatorial types (1.8*10^13 nodes; the repeat, 2.5*10^13 nodes, finds the same three), each of which violates Pappus's theorem. These levels were not run with the first program, which would need weeks for them.
```

## 5. Evidence

### Search results (pseudoline arrangements with at most T simple points)

Program 1 = `a003034.c`; program 2 = `verify/a003034_verify.c`, written in a separate
session without reading program 1. "fast" = all of program 2's extra pruning rules,
"pure" = only the Euler budget and its symmetry rules. Node counts are not comparable
between programs. All class lists agree up to isomorphism (`verify/iso_check.py`
prints an explicit bijection of the lines).

| n, T | types found | program 1 (nodes) | program 2 fast (nodes) | program 2 pure (nodes) |
|---|---|---|---|---|
| 15, 8 | 0 | 83,148,742 | 3,073,382 | 52,328,570 |
| 15, 9 | 6 (2 stretchable) | yes | 19,304,438 | 333,592,309 |
| 16, 7 | 0 | yes | 417,500 | yes |
| 16, 8 | 1 (Böröczky) | yes | 4,399,200 | 150,636,266 |
| 17, 9 | 0 | 5,833,828,752 | 111,208,161 | 3,516,176,273 |
| 17, 10 | 3 | 35,949,059,658 | 806,765,379 | 25,691,991,418 |
| 17, 11 | 4 | 201,268,066,852 | 5,415,119,509 | 172,213,708,713 |
| 19, 9 | 0 | 41,442,721,450 | 539,683,689 | 31,297,259,358 |
| 19, 10 | 0 | 429,037,023,503 | 4,774,000,684 | 272,311,914,906 |
| 19, 11 | 1 | 2,958,940,679,143 | 39,071,183,161 | 2,186,606,607,915 |
| 21, 9 | 0 | — | 2,255,780,998 | — |
| 21, 10 | 0 | — | 23,990,716,276 | — |
| 21, 11 | 0 | — | 234,545,257,752 | — |
| 21, 12 | 0 | — | 2,130,587,386,963 (40 parts) | — |
| 21, 13 | 3 | — | 18,070,626,734,394 (240 parts) | — |
| 21, 14 | **PAUSED** at 221 of 2400 parts: 25 so far, none stretchable | — | 13,498,938,364,423 nodes in the 221 parts (work-sharing build); started Nov 10 21:49 UTC, stopped Nov 12 18:03 UTC (Jeff's decision) | — |

Positive controls, one level higher (program 2 fast only; details in section 6, item 3):

| n, T | types found | stretchable | nodes |
|---|---|---|---|
| 17, 12 | 258 | 2 (octagon example; nonagon set) | 33,855,382,286 |
| 18, 9 | 1 | 1 (Böröczky) | 164,613,626 |
| 19, 12 | 42 | 1 (decagon example) | 297,987,481,350 |
| 20, 10 | 1 | 1 (Böröczky) | 7,146,850,881 |

The four 17-line types: t_2 = 10 with (t_3, t_4) = (32, 5), (34, 4), (36, 3), and
t_2 = 11 with t_3 = 29, t_4 = 3, t_5 = 2. The 19-line type: t_2 = 11, t_3 = 44, t_4 = 3,
t_5 = 1. The three 21-line types of level 13: t_2 = 13 with (t_3, t_4, t_5, t_6) =
(48, 3, 2, 1), (53, 3, 2, 0) and (51, 4, 2, 0); the last two were each found in two
different parts. In the first one every face is a triangle (the Euler identity leaves
nothing over: 13 = 3 + 3 + 4 + 3), so it is a simplicial arrangement of 21 pseudolines.
All three violate Pappus and fail the exact algebra in both implementations
(`results/n21_T13_certificates.txt`, `results/n21_T13_realize.txt`,
`results/n21_T13_realize_check.txt`). All 240 parts ended with exit status 0, report the
same 118,876,626 work units and the same options, and their node counts add up to the
merged total.

Level 14 as far as it got (221 of 2400 parts, 9.2 % of its work units; parts 0..100,
1280..1352 and 1997..2043): 30 sweeps, 25 types. One has 13 simple points and is the
second type of level 13 again (identical line list); 24 have t_2 = 14, with
(t_3, t_4, t_5) = (60, 1, 1) once, (56, 3, 1) three times, (54, 4, 1) ten times,
(52, 5, 1) seven times and (48, 7, 1) three times. All 25 violate Pappus and fail the
exact algebra in both implementations (`results/n21_T14_partial_certificates.txt`,
`results/n21_T14_partial_realize.txt`, `results/n21_T14_partial_realize_check.txt`).
This says nothing yet about a(21): the other 2179 parts have not been searched. A
complete level 14 must contain all three types of level 13; these parts contain one.

The 21-line levels rest on program 2 alone. As a cross-check, levels 10 to 13 were
repeated with `-lexmax`, which searches the other representative of every symmetry class
of the points on the line at infinity and so walks a different search tree. Levels 10,
11 and 12 are empty again (31,652,702,416, 316,561,952,475 and 2,925,408,482,801 nodes;
level 12 in 16 parts on jeff-model1, finished Nov 11 11:57 UTC). The repeat of level 13
(Jeff's decision) ran from Nov 11 14:08 UTC to Nov 12 12:22 UTC on the three VMs with
the work-sharing build: 400 parts at split depth 4, 135,029,974 work units,
25,080,313,272,880 nodes, 5 sweeps in four of the parts, three types. They are the three
types of the first run: `verify/iso_check.py` finds an isomorphism for each
(`results/n21_T13_lexmax_iso.txt`, written by `cluster/collect.sh`; its last line is
"RESULT: the two lists are the same up to isomorphism"). All 400 parts ended with exit
status 0, report the same work units and the same options, and their node counts add up
to the merged total. Level 14 was stopped while this ran (`cluster/pause14.sh`).
Program 1 visits 40 to 90 times as
many nodes for 17 and 19 lines; at that rate it would need about two days for level 11
and weeks for level 12 on jeff-model1. Not run.

A check against the literature that also covers 21 lines: an arrangement is simplicial
(every face a triangle) exactly when t_2 = 3 + sum_{k>=4} (k-3) t_k. M. Cuntz, Simplicial
arrangements with up to 27 lines, Discrete Comput. Geom. 48 (2012), arXiv:1108.3000,
doi:10.1007/s00454-012-9423-7, lists all simplicial arrangements of up to 27 lines with
their t-vectors and counts the non-stretchable simplicial arrangements of pseudolines.
Each of the class lists of program 2 named below contains exactly one simplicial type:

| n, T | simplicial type found, (t_2, t_3, ...) | here | Cuntz |
|---|---|---|---|
| 12, 6 | (6, 15, 0, 0, 1) | realizable | A(12,1) |
| 13, 6 | (6, 18, 3) | realizable | A(13,4) |
| 14, 7 | (7, 21, 0, 0, 0, 1) | realizable | A(14,1) |
| 15, 9 | (9, 22, 0, 3) | realizable | A(15,5) |
| 16, 8 | (8, 28, 0, 0, 0, 0, 1) | realizable | A(16,1) |
| 17, 12 | (12, 24, 4, 0, 0, 0, 1) | realizable | A(17,1) |
| 18, 9 | (9, 36, 0, 0, 0, 0, 0, 1) | realizable | A(18,1) |
| 19, 12 | (12, 36, 6, 0, 1) | violates Pappus | no line arrangement (smallest t_2 for 19 lines is 20); 35 of the 36 non-stretchable ones violate Pappus |
| 20, 10 | (10, 45, 0, 0, 0, 0, 0, 0, 1) | realizable | A(20,1) |
| 21, 13 | (13, 48, 3, 2, 1) | violates Pappus | no line arrangement (smallest t_2 for 21 lines is 15, A(21,1)); all 168 non-stretchable ones violate Pappus |

In every row the catalogue has no other arrangement of n lines with t_2 <= T, so each
list has exactly the simplicial line arrangements it should have, and no stretchable
type that the catalogue lacks. The check is limited: it sees only simplicial
arrangements, and Cuntz prints no t-vectors for the non-stretchable ones, so the 19-line
and 21-line finds cannot be matched to his list one by one.

Further runs of the same levels with one rule switched off at a time, all with the same
class lists: program 1 at (15, 8) with only the Euler budget and the normal form
(8,354,988,601 nodes) and at (17, 10) without its second bound (314,349,700,257 nodes)
and without its canonical line at infinity (163,437,738,245 nodes); program 2 at
(17, 10) and (17, 11) with every rotation of the line at infinity, without its key rule,
and with the other orbit representative (`verify/REPORT.md`).

### Non-stretchability

- `certificates.txt` (made by `certify.py`, a short script that shares no code with
  `realize.py`): each of the five arrangements with a Pappus configuration whose three
  derived points are not collinear in the structure. Checking one by hand takes a few
  minutes: eight lines to look up in the block list, then the three derived points.
- `realize.py` reaches the same verdict in two ways for each: its own Pappus/Desargues
  search, and exact algebra (coordinates from a projective frame with one free
  parameter, gcd of the collinearity determinants, Sturm count of real roots): no
  solution from 12 different frames each.
- `realize_check.py` is a second implementation of the exact algebra (rational
  coefficients, Euclidean gcd, another construction order, no code shared with
  `realize.py`). It tests each structure from 20 frames, which must agree, and prints the
  conditions that have no common root. It also finds all five not realizable.
- Controls: the two pipelines (`realize.py`; `certify.py` + `realize_check.py`) agree on
  every class list of the searches. At (15, 9) four of the six types violate Pappus and
  the other two get exact coordinates (Böröczky's set over Q(sqrt 2); a set with
  t_3 = 22, t_5 = 3 over the cubic field of t^3 - t - 1); the known extremal sets for 12,
  13, 14, 16, 18 and 20 points are found realizable; the second 14-line type violates
  Desargues, as reported in the preprint. At (17, 12), 258 types: 253 Pappus and 2
  Desargues certificates, and the second algebra, run on all 258, agrees with every
  certificate and finds the same two realizable types. At (19, 12), 42 types: 40 Pappus
  and 1 Desargues certificate, the second algebra again agrees on all 42, and the one
  realizable type is the decagon example (`verify/iso_check.py` prints the bijection
  with the point set of `boroczky.py -blocks`).

### Upper bounds

`boroczky.py` (exact arithmetic in Q(sqrt 2) and Q(sqrt 5)) prints the line counts of
the examples: 15 points 9 ordinary lines, 16: 8, 17: 12, 19: 12, 20: 10, 21: 15. With
`-blocks` it also prints their lines in the format of the search programs, for
`verify/iso_check.py`.

### How the programs were validated

- Both: number of simple wiring diagrams up to commutation = A006245; minima a(3)..a(16);
  complete enumeration of all arrangements of n <= 9 pseudolines (1, 2, 4, 9, 22, 65, 365
  types), identical with and without pruning.
- Program 2 additionally: a brute-force Python enumeration without normal form or
  pruning (n <= 8) gives the same types; all 48 combinations of its extra rules against
  the complete enumeration for every T (n <= 9); results independent of thread count
  and split depth.
- The three changes made to program 2 on Nov 10 (a size limit that stopped 21-line runs;
  the `-part i/k` option used to share a level between machines; work sharing between
  threads, used from level 14 on) leave earlier results unchanged: (17, 11) gives the
  identical node count, and (15, 9) in 7 parts and (17, 10) in 3 parts merge to exactly
  the unpartitioned run. The work-sharing build reproduces the node counts, sweep counts
  and class lists of (17, 9), (17, 10) pure, (17, 11), (19, 10), (21, 10) and of the
  level-13 part of n = 21 that found an arrangement, and 150 small runs with different
  thread counts and split depths (`verify/REPORT.md`, addendum).

### Files

| file | what |
|---|---|
| `a003034.c`, `Makefile` | program 1; `make test` is its self test |
| `verify/a003034_verify.c`, `verify/REPORT.md` | program 2 and its own report |
| `realize.py`, `realize_check.py` | stretchability test (closure filters + exact algebra); second implementation of the algebra |
| `certify.py`, `boroczky.py` | Pappus and Desargues certificates; upper bounds |
| `certificates.txt` | the five arrangements with certificates (candidate supporting file) |
| `results/`, `verify/results/` | outputs of the runs in the table |
| `cluster/` | job queue scripts for the three VMs, `merge_parts.py`, `collect.sh` (fetch, merge and test everything finished) |

## 6. Before submitting

1. DONE (Nov 10, 07:41 UTC) — program 1, 19 lines, level 11 on jeff-model1: exactly one
   type (88 sweeps, 2,958,940,679,143 nodes, 4.7 hours on 96 threads), isomorphic to
   program 2's (`verify/iso_check.py` prints the line map), not stretchable
   (`realize.py`, `certify.py`).
2. DONE (Nov 10, 12:24 UTC) — program 2 "pure", 19 lines, level 11 on jeff-model2:
   exactly one type (2 sweeps, 2,186,606,607,915 nodes, 5.6 hours on 22 threads), with
   the same block list as the fast run. So the a(19) claim does not depend on program
   2's extra rules either.
3. Positive controls (program 2, jeff-model3, Nov 10): the search at the known minimum
   must find the known examples.
   - 17 lines, T = 12: DONE. 258 types (33,855,382,286 nodes); exactly two are stretchable,
     both with 12 simple points: the example in the entry (t_3 = 24, t_4 = 4, t_8 = 1,
     coordinates over Q(sqrt 2)) and a regular nonagon with 8 of its 9 points at infinity
     (t_3 = 32, t_8 = 1, coordinates over the cubic field of t^3 - 3t^2 + 3). Of the other
     256, 253 violate Pappus and 2 violate Desargues (hand-checkable certificates in
     `results/n17_T12_certificates.txt`); the last one (t_3 = 32, t_8 = 1 like the nonagon
     set) has no certificate and fails the exact algebra in both implementations
     (`results/n17_T12_realize.txt`, `results/n17_T12_realize_check.txt`).
   - 18 lines: T = 8 empty (14,539,445 nodes); T = 9 exactly one type, Böröczky's
     (t_3 = 36, t_9 = 1), stretchable. 20 lines: T = 9 empty (590,031,816 nodes); T = 10
     exactly one type, Böröczky's (t_3 = 45, t_10 = 1), stretchable.
   - 19 lines, T = 12: DONE (Nov 10, 09:50 UTC). 42 types (297,987,481,350 nodes): the
     type with 11 simple points from above and 41 with 12. Exactly one is stretchable:
     t_3 = 41, t_9 = 1, coordinates over Q(sqrt 5), isomorphic to the decagon example in
     the entry (`results/n19_T12_decagon_iso.txt`). Of the other 41, 40 violate Pappus
     and 1 violates Desargues (`results/n19_T12_certificates.txt`), and both algebra
     implementations reject all 41 (`results/n19_T12_realize.txt`,
     `results/n19_T12_realize_check.txt`). So the set of 19 points with 12 ordinary lines
     is unique up to combinatorial type.
4. DONE (Nov 12 17:13 UTC) — a(21) >= 14: level 13 is complete (240 parts, three types,
   each with a Pappus certificate and rejected by both algebra implementations), and so
   are the cross-checks with `-lexmax`: level 12 is empty again, and the repeat of level
   13 (400 parts, Nov 11 14:08 UTC to Nov 12 12:22 UTC) finds the same three types
   (`results/n21_T13_lexmax_iso.txt`).
   **PAUSED** (Nov 12 18:03 UTC, Jeff's decision) — level 14, at 221 of 2400 parts.
   Not needed for the edit of section 3. If it is taken up again (section 7):
   `cluster/collect.sh` merges what is finished and tests every type found, and the
   complete list must contain all three types of level 13.
5. Re-check https://oeis.org/history?seq=A003034 for a new pending edit, and look for a
   newer version of the Bu-Gill-Yi preprint (title, authors, DOI).
6. Commit and push the folder so the program link works; upload `certificates.txt` if
   the supporting-file link is kept.
7. Put the submission date in the signatures and the EXTENSIONS line.

## 7. Optional follow-ups

**A new sequence: the pseudoline version.** Minimal number of simple points in an
arrangement of n pseudolines, not all through one point. Not in OEIS (search for the
terms, Nov 10 2026).

```
NAME:     Minimal number of simple points (points on exactly two of the curves) of an arrangement of n pseudolines in the real projective plane, not all through one point.
DATA:     3, 3, 4, 3, 3, 4, 6, 5, 6, 6, 6, 7, 9, 8, 10, 9, 11, 10, 13, 11
OFFSET:   3,1
COMMENTS: a(n) <= A003034(n), since every arrangement of lines is an arrangement of pseudolines (A003034 in its dual form). Equality holds for n <= 16 and for n = 18, 20, 22, 24; a(17) = 10 < 12 = A003034(17), a(19) = 11 < 12 = A003034(19) and a(21) = 13 < 14 <= A003034(21).
          a(n) >= 6n/13 for n != 7 (Csima and Sawyer, whose proof covers pseudolines).
KEYWORD:  nonn,hard,more
CROSSREFS: Cf. A003034, A006247 (number of simple arrangements of pseudolines).
```

Support: for n <= 16 both programs find no arrangement below A003034(n); n = 17 and 19
from the table above; n = 18, 20 and 22 from Csima-Sawyer and Böröczky (and the runs in
item 3 of section 6). The term 13 for n = 21: level 12 is empty and level 13 has three
types, none stretchable (each level run twice with program 2, with different orbit
representatives, see section 5), so n = 21 is the third n where pseudolines do better
than lines. The
A006247 cross-reference should be checked before use.

**Number of extremal point sets.** The searches give, as a by-product, the number of
combinatorial types of n-point sets with a(n) ordinary lines: 2 for n = 12, 1 for 13,
1 for 14, 2 for 15 (the classification the preprint leaves open), 1 for 16, 2 for 17,
1 for 18, 1 for 19, 1 for 20. Could become a comment ("the extremal set is unique for
n = 16, 18, 19, 20") or a sequence once n = 3..11 are tabulated the same way. The
realizable types are confirmed by both algebra implementations (`realize.py`,
`realize_check.py`); every other type has a Pappus or Desargues certificate, except one
17-point type that both implementations reject. The counts for n = 17..20 come from
program 2 alone (the positive controls of section 6); program 1 was not run at those
levels.

**a(21).** Needs every arrangement of 21 pseudolines with at most 14 simple points.
Measured: level 11 2.3*10^11 nodes, level 12 2.1*10^12, level 13 1.8*10^13 (about 20
hours on the three VMs together).
Level 14 should be about 1.47*10^14 nodes (its first 205 parts average 6.1*10^10, with a
spread from 4.1*10^10 to 1.1*10^11). Level 13 found nothing stretchable, so a(21) is 14
or 15 and level 14 decides which. With nothing else running, the three VMs together do
about 3.2*10^8 nodes per second on it (jeff-model1 1.86*10^8, jeff-model3 8.6*10^7,
jeff-model2 4.4*10^7; measured Nov 12 — the Nov 11 figure for jeff-model1 was taken
while other jobs shared the machine and was a sixth too low). On Nov 12 17:16 UTC the
parts were re-divided so that the three machines finish together (1383, 667 and 350
parts).

**PAUSED.** On Nov 12 18:03 UTC the search was stopped on all three VMs (Jeff's
decision). Level 14 stands at 221 of 2400 parts (13,498,938,364,423 nodes; jeff-model1
101 of its 1383 parts, jeff-model3 73 of 667, jeff-model2 47 of 350). The six parts that
were running were cut off and count as not started. Left to do: 2179 parts, about
1.33*10^14 nodes, 117 hours on the three VMs together. Everything is still on the VMs
in `~/src/math/A003034/verify` (programs, queue files, all reports in `results/`), and
all finished reports are also here in `verify/results/`. To take it up again, on each
VM in that directory: `rm HALT`, `./runq2.sh -clean`, then start two level-14 runners
(command in the README, "Running a level on several machines"). The queue files
decide which machine runs which part, so the three VMs are needed as they are; on other
hardware, make new queue files from the parts that have no report yet.

Level 14 was queued on Nov 10 (Jeff's decision): 2400 parts, lined up behind level 13
on each VM (`cluster/queue14_vm*.txt`), run with the work-sharing build of program 2
(`verify/REPORT.md`, addendum, item 3). `cluster/collect.sh` merges whatever is finished
and runs the realizability tests on every type found. If level 14 ends with no
stretchable type, a(21) = 15 and the DATA line gets one more term; that result would
rest on program 2 alone (program 1 cannot reach these levels), so a repeat of level 14
with `-lexmax` (about 2.0*10^14 nodes, seven and a half more days on the three VMs;
level 13 has its repeat) is the cross-check to consider before putting a(21) into DATA.
If level 14 finds a stretchable type, a(21) = 14: the upper bound is then an explicit
point set that can be checked by hand, and the lower bound is level 13, which has been
run twice.
