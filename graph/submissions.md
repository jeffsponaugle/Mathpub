# OEIS submissions from the planar-graph enumeration

Status as of **2026-10-19**, checked against the live OEIS entries, b-files and edit
histories on that date. (Previous revision: 2026-10-03.)

The source data is the pruned-geng enumeration of unlabeled connected planar graphs:
a(14) = 117,243,822,184 and a(15) = 2,385,519,362,107, together with the full edge
distributions (rows 14 and 15 of the connected triangle). Everything below is either
already in the OEIS from those runs, derivable from them by a formula, or a correction
found while cross-checking.

**Legend**

| Marker | Meaning |
|---|---|
| 🟢 | Done: approved and live on the OEIS |
| 🟡 | Submitted, waiting for editor approval (none at the moment) |
| 🔴 | Still to submit; values and proposed text are below |
| ⚪ | Optional improvement, no new data involved |
| 🔵 | Needs a new computation first |

## 1. Summary

| Status | Sequence | Counts | In the OEIS today | What is left |
|---|---|---|---|---|
| 🟢 | A003094 | connected planar graphs, by nodes | a(14), a(15) approved Sep 11 / Sep 21; stale b-files removed by editors Oct 4-9, synthesized b-file now covers 0..15 | ⚪ method comment, PROG line, a(15) verification file |
| 🟢 | A005470 | all planar graphs, by nodes | a(13)..a(15) approved; synthesized b-file 0..15 | nothing |
| 🟢 | A049334 | connected planar graphs, by nodes and edges | b-file rows 1..15 (289 terms) approved Sep 21 | ⚪ four formulas |
| 🟢 | A039735 | all planar graphs, by nodes and edges | b-file rows 1..15 (289 terms) approved Sep 21 | nothing |
| 🟢 | A145270 | connected nonplanar graphs | a(14), a(15) approved Oct 4 | nothing |
| 🟢 | A145269 | nonplanar graphs | a(13)..a(15) approved Oct 7 | nothing |
| 🔴 | A173422 | partial sums of A003094 | ends at a(12); no edits since 2018 | **submit a(13)..a(15)**, fix name typo |
| 🔴 | A173310 | partial sums of A005470 | ends at a(12); no edits since Jul 2025 | **submit a(13)..a(15)** |
| 🔴 | A049369 | planar graphs with no isolated node | ends at a(12); no edits since 2021 | **submit a(13)..a(15)** and a formula |
| 🔴 | A174573 | partial sums of A049369 | ends at a(11); no edits since 2022 | **submit a(12)..a(15)** and a formula |
| 🔴 | A343873 | connected planar graphs, by edges and nodes | b-file still the malformed 286-term file (no edits since Jul 2023) | **submit `b343873_corrected.txt`** |
| 🟢 | A046091 | connected planar graphs, by edges | ends at 22 edges | nothing; our data agrees for 0..14 edges |
| 🔵 | A021103, A049336 | 2-connected planar graphs | end at n = 14 (2009) | pruned geng with `-C` for row 15 |
| 🔵 | A126201 | rooted connected planar graphs | ends at n = 10 | orbit counts in an output procedure |
| 🔵 | A049339, A049371, A243337, A243787 | planar subclasses | end at n = 12..14 | output filters on an existing run |

Five 🔴 items remain. Four are single DATA edits with the values in section 3; the fifth is a
one-file upload. Nothing is currently 🟡.

## 2. What changed on the OEIS between Oct 3 and Oct 19

- **A145270**: a(14)-a(15) submitted Oct 3 by Jeff Sponaugle, reviewed by Andrew Howroyd,
  approved by Hugo Pfoertner Oct 4. Live values match section 3 of the Oct 3 revision.
- **A145269**: a(13)-a(15) submitted and approved Oct 7 (Alois P. Heinz). Live values match.
- **A003094**: Eric Weisstein added a MathWorld link (Oct 4). Pontus von Brömssen then
  removed the b-file link (the one that stopped at n = 14 with the garbled credit line), and
  Sean A. Irvine deleted the uploaded files from the server, noting there were four of them
  (Oct 9). The entry now has no uploaded b-file, so the server synthesizes one from the data
  field, which runs through a(15). The upload proposed on Oct 3 is therefore unnecessary and
  `b003094.txt` in this directory is moot.
- **A005470, A049334, A039735, A343873, A173422, A173310, A049369, A174573**: no edits.
  The cross-checks in section 4 were re-run on Oct 19 against freshly downloaded files and
  all pass again; the newly approved A145270 and A145269 terms also satisfy their defining
  formulas against today's A001349 and A000088 b-files.

## 3. Open items with values and proposed text

Author credit uses the OEIS user name _Jeff Sponaugle_. Put the actual submission date in
each EXTENSIONS line.

### 🔴 A173422, partial sums of A003094

Live: ends at a(12) = 331953037. Offset 0, keywords `hard,nonn`. The name reads
"Partials sums"; fix it to "Partial sums" in the same edit.

| n | a(n) |
|---|---|
| 13 | **6274211345** |
| 14 | **123518033529** |
| 15 | **2509037395636** |

EXTENSIONS: `a(13)-a(15) from _Jeff Sponaugle_, Oct 19 2026`

### 🔴 A173310, partial sums of A005470

Live: ends at a(12) = 353222210. Offset 0, keywords `nonn,hard,more`.

| n | a(n) |
|---|---|
| 13 | **6649057405** |
| 14 | **130546832878** |
| 15 | **2646690316454** |

EXTENSIONS: `a(13)-a(15) from _Jeff Sponaugle_, Oct 19 2026`

### 🔴 A049369, planar graphs with minimum degree at least 1

Live: ends at a(12) = 314631443 (Sean A. Irvine, 2021). Offset 1, keywords `nonn,nice,hard`.
The entry has no formula. A planar graph with an isolated node is a planar graph on n-1
nodes plus that node, so a(n) = A005470(n) - A005470(n-1); every published term satisfies this.

| n | a(n) |
|---|---|
| 13 | **5962522744** |
| 14 | **117601940278** |
| 15 | **2392245708103** |

FORMULA: `a(n) = A005470(n) - A005470(n-1).`
EXTENSIONS: `a(13)-a(15) from _Jeff Sponaugle_, Oct 19 2026`

### 🔴 A174573, partial sums of A049369

Live: ends at a(11) = 18681007, although a(12) has been derivable since 2014. Offset 1.
The sum telescopes: a(n) = A005470(n) - A005470(0) = A005470(n) - 1.

| n | a(n) |
|---|---|
| 12 | **333312450** |
| 13 | **6295835194** |
| 14 | **123897775472** |
| 15 | **2516143483575** |

FORMULA: `a(n) = A005470(n) - 1.`
EXTENSIONS: `a(12)-a(15) from _Jeff Sponaugle_, Oct 19 2026`

### 🔴 A343873, connected planar graphs by edges and nodes (transpose of A049334)

Live and unchanged: b-file by Georg Grasegger, "Table of n, a(n) for n = 0..285 (rows 0..22)",
with rows 0..19 from Andrew Howroyd. Rows 0..22 of this triangle hold 276 terms, not 286,
so the link text and the file disagree. Aligning the file against A049334, A000055,
A001429, A001435 and A054924 shows exactly what happened:

- Rows 0..20 agree with every available reference: all cells with at most 15 nodes match
  A049334, and each row ends with A001435(n-1), A001429(n), A000055(n+1).
- Row 21 is missing its last entry T(21,22) = A000055(22) = 5,623,756 (trees on 22 nodes).
- Row 22 is missing its last two entries T(22,22) = A001429(22) = 164,235,501 and
  T(22,23) = A000055(23) = 14,828,074. Its other entries check out: T(22,21) = 911,325,798
  = A001435(21), T(22,20) = 3,288,208,176 = A054924(20,22), and T(22,10..15) match A049334.
- The last 13 terms (indices 273..285) are a partial row 23 for 1..13 nodes
  (0 x 9, 2306, 962057, 52417175, 894803870), which matches column 23 of A049334.

Because of the missing entries, every term from index 252 on is at the wrong index.

`b343873_corrected.txt` contains rows 0..22 (n = 0..275): the original terms with the three
missing values inserted and the partial row removed. After the fix every row n >= 4 ends
with A001435(n-1), A001429(n), A000055(n+1), as it must. Row 23 cannot be completed from
existing data: it needs connected planar graphs with 23 edges on 16..20 nodes. (Our rows
supply 14 and 15 nodes, 6,737,246,119 and 26,778,167,163, and A001435, A001429, A000055
supply 21..24 nodes, but 16..20 are unknown.)

Submit the corrected b-file with link text `Table of n, a(n) for n = 0..275 (rows 0..22)`,
keeping Grasegger's and Howroyd's credits, and a short note in the edit discussion
describing the three missing terms. This is a correction to someone else's upload, so it
is worth being explicit about the evidence above.

### ⚪ A003094, optional improvements

Live: DATA through a(15); EXTENSIONS lines for a(14) and a(15); COMMENT "a(14) calculated
using nauty with enhanced PREPRUNE functions to decrease search space by ~100x"; LINK
`a003094.txt` (verification terms for a(14), the contents of `Compute14.txt`); PROG line
still the old `geng -c $n | planarg -q | countg -q`. No uploaded b-file (synthesized, 0..15).

1. Replace the a(14) comment with one covering both terms and naming the method:
   `a(14) and a(15) were computed with nauty's geng using a PREPRUNE hook that rejects any intermediate graph that is nonplanar (planarity is closed under vertex deletion), with a left-right planarity test; candidates with more than 3n-6 edges are rejected without testing and a new vertex of degree <= 1 (or degree 2 with adjacent neighbors) is accepted without testing. Compared with generating all connected graphs and filtering, this reduces the work by a factor of roughly 100 at n = 14. - _Jeff Sponaugle_, Oct 19 2026`
2. A verification file for a(15) in the same format as `a003094.txt` (the n = 15 aggregate
   log is not in this directory).

### ⚪ A049334, optional formulas

Live: b-file rows 1..15, credited to Jeff Sponaugle with rows 1..11 from Andrew Howroyd and
rows 12..13 from Georg Grasegger. Formulas present: T(n,n-1) = A000055(n), row sums = A003094,
and the log relation to A039735. The data supports four more:

- `T(n,k) = A054924(n,k) for n >= 4 and k <= n+2, since a connected graph with cyclomatic number at most 3 is planar (subdivisions of K_{3,3} have cyclomatic number 4).`
- `T(n,n) = A001429(n) for n >= 3 (unicyclic graphs).`
- `T(n,3n-6) = A000109(n) for n >= 3 (triangulations).`
- `T(n,3n-7) = A049336(n,3n-7) for n >= 4, because a connected graph with a cut vertex has at most 3n-8 edges.`

### 🟢 Done, for the record

- **A003094**: a(14) (Sep 11) and a(15) (Sep 21). Growth ratios a(n)/a(n-1) for n = 11..15:
  16.57, 17.96, 18.96, 19.73, 20.35, with smoothly shrinking increments.
- **A005470**: a(13)-a(15), confirmed by the Euler transform (check 3 below).
- **A049334** and **A039735**: rows 1..15, 289 terms each, approved Sep 21.
- **A145270**: a(14) = 29003370219025877, a(15) = 31397378757241879853, approved Oct 4.
- **A145269**: a(13) = 50495735532757, a(14) = 29054031759460015,
  a(15) = 31426483453660825192, approved Oct 7.
- **A046091**: nothing to add; rows 1..15 of A049334 determine it only through 14 edges,
  and those agree.

## 4. Cross-checks of the live data

All of the following were first run on 2026-10-03 and re-run on 2026-10-19, each time
against the live OEIS files of that day. Every check passed both times.

| # | Check | Result |
|---|---|---|
| 1 | Row sums of the live A049334 b-file (rows 1..15) equal A003094(1..15) | pass |
| 2 | Row sums of the live A039735 b-file (rows 1..15) equal A005470(1..15) | pass |
| 3 | Euler transform of A003094(0..15) equals A005470(0..15), so a(13), a(14), a(15) of A005470 are consistent | pass |
| 4 | Two-variable Euler transform of A049334 rows 1..15 reproduces the live A039735 rows 1..15 term for term | pass |
| 5 | Sparse end of rows 14 and 15: T(n,k) = A054924(n,k) for k = n-1..n+2 (cyclomatic number at most 3 forces planarity), and the first deficit appears exactly at k = n+3 | pass |
| 6 | Dense end: T(14,36) = A000109(14) = 339,722 and T(15,39) = A000109(15) = 2,406,841 (triangulations) | pass |
| 7 | Row 14, k = 33..36 against the 2-connected triangle A049336 row 14: excesses 10,378,594; 633,015; 0; 0, each explained exactly by cut-vertex graphs (plantri + nauty, September) | pass |
| 8 | Row 15, k = 38: must equal the number of distinct graphs obtained by deleting one edge from a 15-node triangulation (no cut vertex is possible at 38 edges); plantri + deledgeg + shortg give 46,427,839 | pass |
| 9 | Rows 14 and 15 against Grasegger's transposed triangle A343873: 10 cells of row 14 (k = 13..22) and 9 cells of row 15 (k = 14..22) agree | pass |
| 10 | Column sums of A049334 for 0..14 edges equal A046091(0..14) | pass |
| 11 | Growth: a(n)/a(n-1) for n = 11..15 is 16.57, 17.96, 18.96, 19.73, 20.35, with smoothly shrinking increments | consistent |
| 12 | Live A145270(13..15) = A001349 - A003094 and live A145269(13..15) = A000088 - A005470 (added Oct 19) | pass |

Check 8 in detail: deleting each of the 39 edges from each of the 2,406,841 triangulations
on 15 nodes gives 93,866,799 graphs, of which 46,427,839 are pairwise non-isomorphic, exactly
the live T(15,38). This is an independent reference (A049336 has no row 15), so the dense
end of row 15 is pinned at k = 38 and 39.

What is **not** independently verified: the middle of the two new rows, k = 23..32 of row 14
and k = 23..37 of row 15. Those cells hold almost all of a(14) and a(15) and rest on the
single pruned-geng computation. Both ends of each row, the totals' consistency across six
sequences, and the two transposed-triangle overlaps are all pinned by independent data.

A by-product of check 8: the vertex-rooted 14-node triangulations number R(14) = 4,717,745,
so if anyone computes the 2-connected row 15 (A049336), its k = 37 entry must be
426,720,176 - 4,717,745 = 422,002,431. That closes the last dense-end cell of row 15.

## 5. How the checks were run

Tools: nauty 2.8.9 (geng, deledgeg, shortg, countg, planarg, and a 20-line orbit counter
linked against nauty.a) and plantri 5.8, built from source. Reference values came from the
OEIS b-files of A000055, A000088, A000109, A001349, A001429, A001435, A046091, A049336,
A054924 and A343873. The Euler transform used the divisor-sum recurrence
b(n) = (1/n) * Sum_{k=1..n} c(k) b(n-k) with c(k) = Sum_{d|k} d a(d); the two-variable
version was done directly as a product of (1 - x^n y^k)^(-T(n,k)) truncated at 15 nodes
and 39 edges.

The dense-end identities use three facts: a planar graph with n >= 3 nodes has at most
3n-6 edges, with equality only for triangulations; a 2-connected planar graph with 3n-7
edges is a triangulation minus one edge (its single non-triangular face is a 4-cycle, and
at most one of its two diagonals can already be an edge); and a connected graph with a cut
vertex has at most 3n-8 edges (blocks of sizes n1 + n2 = n + 1 give 3(n+1) - 12 edges,
or 3(n-1) - 6 + 1 for a pendant vertex). The excess of T(n,3n-8) over the 2-connected count
is therefore the number of vertex-rooted triangulations on n-1 nodes.

## 6. 🔵 Needs a new computation, but within reach of the same generator

- **A021103 and A049336** (2-connected planar graphs, by nodes and by nodes and edges):
  both end at n = 14, from Gagarin, Labelle, Leroux and Walsh (2009), who never generated
  the graphs. Running the pruned generator with geng's `-C` switch gives row 15 directly,
  independently confirms rows 12..14, and settles the predicted T(15,37) value 422,002,431.
  The 2-connected graphs are a subset of the connected ones, so the cost is below the
  connected run.
- **A126201** (rooted connected planar graphs, ends at n = 10): a(n) is the total number of
  vertex orbits over the graphs counted by A003094(n). Calling nauty on each generated graph
  in an output procedure gives n = 11..13 cheaply and n = 14 at a few times the cost of the
  original run.
- **Subclasses countable by a filter at output time**, all currently well short of n = 15:
  A049339 and A049340 (all degrees even, end at n = 14), A049371 (minimum degree 3, n = 12),
  A243337 (K4-free connected planar, n = 12), A243787 (chordal planar, n = 14). Each adds a
  cheap test per output graph to a run that already exists.
- **A003094(16)**: the n = 13 and n = 14 logs show the work growing about 21-fold per step
  in planarity tests (4.73e9 to 9.83e10) and about 25-fold in CPU (1.81 to 44.4 core-hours).
  Extrapolating, n = 16 is on the order of 25,000 to 30,000 core-hours with an expected
  value near 5e13. Feasible on a cluster, not on one machine.
- **A046091 and A343872** (edge-indexed): extending them needs sparse graphs on up to 24
  nodes, a different regime where the planarity prune helps far less.

## 7. Files

| Status | File | Contents |
|---|---|---|
| 🔴 | `b343873_corrected.txt` | A343873 rows 0..22 (n = 0..275) with the three missing terms inserted; the one upload still needed |
| 🟢 | `b003094.txt` | A003094, n = 0..15; no longer needed, the OEIS now synthesizes an identical file |
| ⚪ | `b005470.txt` | A005470, n = 0..15; not needed, the synthesized file is identical |
| 🟢 | `b049334txt`, `b039735.txt` | September drafts through row 14; superseded by the live 289-term files |
| 🟢 | `Compute13.txt`, `Compute14.txt` | run logs; `Compute14.txt` is what is posted as `a003094.txt` on the OEIS |
| 🟢 | `planarprune.c` | prototype geng plugin using nauty's own planarity test; not the production code |
