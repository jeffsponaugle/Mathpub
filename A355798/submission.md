# A355798 / A355799 / A355800 / A355801: proposed OEIS edits (draft, not submitted)

All four DATA sections are already at the ~260-character limit, so the extension goes in b-files. Scott Shannon's 2022 discussion note says "Have bfiles if accepted", but no b-file was ever uploaded.

## Files

The b-files are written by `make_bfiles.py`, which checks the result tables first (see Verification).

- `b355798.txt`: n = 1..1000, regions
- `b355799.txt`: n = 1..1000, vertices
- `b355800.txt`: n = 1..1000, edges
- `b355801.txt`: A355801 read by rows, rows n = 1..500 (2978 terms)

The first three come from `results/table_1_1000.txt` (`a355798`, method B; columns `n regions vertices edges`). The fourth comes from `results/a355801_rows.txt` (`a355801`; columns `n regions vertices edges T(n,3) ... T(n,kmax)`).

## Verification

### A355798 / A355799 / A355800

- n = 1..40: both methods reproduce the published data of A355798 and A355799, and of A355800 for n = 1..39.
- n = 41..300: method A (brute force, about n^4 log n) and method B (number theory, about n^3) agree on all three counts for every n.
- n = 360, 420, 480, 504, 512, 600, 720, 840: method A also agrees. These n were chosen because they are highly composite and so have the most multiple points.
- n = 1..500: the region, vertex and edge totals of `a355801` agree. That program builds the whole figure cell by cell and shares no code with `a355798`.
- n = 39..44: a separate all-pairs exact-rational Python count (no symmetry, no shared code) agrees.
- Built-in checks for every n:
  - (method B) C(N,2)^2 V-V pairs; exact divisions in the per-j hit bookkeeping; N(i,j) = N(j,i) symmetry for i,j >= 2; N(1,1) >= 0.
  - (method A) k divides k*N_k; sum_k C(k,2) N_k = 2 C(N,2)^2 + N^4.
  - Euler's formula, edges = regions + vertices - 1, holds for all 1000 rows.

### A355801

- Rows n = 1..17 agree with the published data and example.
- Rows n = 1..40 agree with `check_a355801.py`. That is an independent Python brute force: the whole figure with exact fractions, no cells, no symmetry, every face of the planar graph traced, corners counted geometrically.
- n = 17..60: doing every cell instead of one cell per symmetry orbit gives the same rows.
- For every n = 1..500:
  - The rows add up to A355798(n) as computed by `a355798`.
  - sum_k k T(n,k) = 2 A355800(n) - 4n.
  - The region, vertex and edge totals of `a355801` equal the `a355798` table.
- Per cell, built in: Euler's formula; the sides of the regions add up to the edges; every walk closes.

## Proposed edits

### A355798

- LINKS: `Jeff Sponaugle, <a href="/A355798/b355798.txt">Table of n, a(n) for n = 1..1000</a>`
- LINKS (optional): link to the program in the Mathpub- repository.
- COMMENTS (optional): `a(n) = 1 + 2*(n-1)^2 + Sum_P (k_P - 1), where the sum runs over the interior intersection points P and k_P is the number of segments through P. If all intersections were simple this would be 1 + 2*(n-1)^2 + 2*binomial(n-1,2)^2 + (n-1)^4; a(1000)/1000^4 = 1.2927...`

### A355799

- LINKS: `Jeff Sponaugle, <a href="/A355799/b355799.txt">Table of n, a(n) for n = 1..1000</a>`

### A355800

- DATA: append a(40) = 5455476. It equals A355798(40) + A355799(40) - 1 = 2852688 + 2602789 - 1. Check whether it still fits in the 260-character limit; the b-file covers it either way.
- LINKS: `Jeff Sponaugle, <a href="/A355800/b355800.txt">Table of n, a(n) for n = 1..1000</a>`

### A355801

- LINKS: `Jeff Sponaugle, <a href="/A355801/b355801.txt">Table of n, a(n) for n = 1..2978</a> (rows 1..500, flattened)`
- LINKS (optional): link to the program in the Mathpub- repository.
- COMMENTS: the current comment reads "Up to n = 50 the maximum sided k-gon created is the 8-gon. It is plausible this is the maximum sided k-gon for all n, although this is unknown." Change 50 to 500, or add a signed comment such as: `For n <= 500 no region has more than 8 sides, and every row from n = 13 on has 8-gons. - Jeff Sponaugle, Oct 28 2026`
- COMMENTS (optional): `Every region lies inside one of the n^2 unit squares cut out by the segments that join opposite points (which are the lines x = i and y = i).`

## First new terms

A355798 / A355799 / A355800 for n = 41..50 (regions / vertices / edges):

| n | A355798 | A355799 | A355800 |
|---|---|---|---|
| 41 | 3293600 | 3069097 | 6362696 |
| 42 | 3467216 | 3152193 | 6619408 |
| 43 | 4005664 | 3734441 | 7740104 |
| 44 | 4268992 | 3917829 | 8186820 |
| 45 | 4683452 | 4307421 | 8990872 |
| 46 | 5189424 | 4789129 | 9978552 |
| 47 | 5770244 | 5385053 | 11155296 |
| 48 | 6019592 | 5496381 | 11515972 |
| 49 | 6788596 | 6314709 | 13103304 |
| 50 | 7227944 | 6645885 | 13873828 |

Later terms: a(100) = 121887808, a(500) = 80253892408, a(1000) = 1292734828400.

A355801, rows 18..20 (T(n,3), ..., T(n,8)):

```
18: 41248, 42924, 11312, 3292, 168, 40
19: 50732, 59900, 16344, 5216, 680, 160
20: 64240, 67588, 18184, 5476, 536, 48
```

Row 500: see the b-file.
