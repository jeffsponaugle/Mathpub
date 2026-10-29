# A355798 / A355799 / A355800 / A355801: chords between opposite sides of a square

Each side of a square is divided into n equal parts. Every one of the n-1 division points on a side is joined to every one of the n-1 division points on the opposite side, which gives 2(n-1)^2 chords.

| sequence | counts | OEIS terms (2022) | computed here |
|---|---|---|---|
| [A355798](https://oeis.org/A355798) | regions | n = 1..40 | n = 1..1000 (`a355798.c`) |
| [A355799](https://oeis.org/A355799) | vertices (including the 4n boundary points) | n = 1..40 | n = 1..1000 |
| [A355800](https://oeis.org/A355800) | edges | n = 1..39 | n = 1..1000 |
| [A355801](https://oeis.org/A355801) | regions with k sides (irregular table) | rows n = 1..14 (data), 15..17 (example) | rows n = 1..500 (`a355801.c`) |

## a355798.c: regions, vertices, edges

`a355798.c` computes all three counts exactly for any n (tested to n = 1500). The method is explained in the header comment. In short:

* regions = 1 + C + sum over interior points P of (k_P - 1), vertices = V_int + 4n, and edges = sum k_P + C + 4n. Here k_P is the number of chords through P and C = 2(n-1)^2.
* **Method B** (the default) uses number theory. A point where two "vertical" chords meet lies at height np/(p+q). The vertical chords through it are the lattice points of a line q a + p b = L inside [1,n-1]^2. Line-length histograms come from a closed form. Horizontal chords can pass through such a point only for one residue class of their start point, so the work is about n^3 steps (times a divisor-sum factor) rather than n^4.
* **Method A** (`-b`) is brute force. For every chord (up to symmetry) it computes the exact height of every crossing, radix-sorts, and counts multiplicities. That is about n^4 log n of work and has nothing in common with method B. `-c` runs both methods and compares them.

## a355801.c: k-gons

The k-gon counts need the actual shape of every region, so `a355801.c` builds the whole figure. The method is in the header comment. In short:

* The chords from (a,0) to (a,n) and from (0,c) to (n,c) are the grid lines x = a and y = c. So every region lies inside one unit cell, and the cells can be done one at a time. The square's 8 symmetries cut that to about n^2/8 cells.
* In a cell, every pair of the (up to about 6n) chords crossing it is intersected exactly. Each chord's points are sorted (equal exact values form one vertex), and every region is walked once, counterclockwise from its lowest corner.
* Every vertex on a region's boundary is a corner, so a k-gon is a region with k edges.
* Checks:
  * In every cell: Euler's formula, and the sides of the regions add up to the edges.
  * For every n: the totals give the region, vertex and edge counts, which must equal the `a355798` table. That table comes from a separate method that shares no code with `a355801.c`.
  * The program dies on any failed check.

`check_a355801.py` is an independent brute force in Python. It builds the whole figure with exact fractions (no cells, no symmetry), traces every face of the planar graph, and counts corners geometrically. It agrees with `a355801` row for row for n = 1..40.

## Build and run

```
make
./a355798 selftest            # n = 1..40, both methods vs the OEIS data
./a355798 1 1000 > table.txt  # "n regions vertices edges", method B
./a355798 -c 41 300           # both methods, must agree
./a355798 -b -v 12            # method A, also prints N_k (points where exactly k chords meet)

./a355801 selftest            # rows n = 1..17 vs A355801, n = 1..40 vs A355798..A355800
./a355801 1 500 > rows.txt    # "n regions vertices edges T(n,3) ... T(n,kmax)"
./a355801 -a 17 60            # every cell, no symmetry (must give the same rows)
python3 check_a355801.py 1 30 # independent check, same output format
python3 make_bfiles.py        # cross-check results/ and write the four b-files
```

## Timings

`a355798` (method B) for a single n:

| n | M1 Pro, 8 threads | orin1 (Jetson Orin Nano, 6 threads) |
|---|---|---|
| 300 | 0.12 s | 0.46 s |
| 1000 | 3.8 s | 15.3 s |
| 1500 | 21 s | |

Method A: n = 150 takes 0.35 s on the M1 Pro and 1.3 s on orin1; n = 300 takes 24 s on orin1. It scales as n^4.

`a355801` for a single n:

| n | M1 Pro, 8 threads | atom1 (DGX Spark, 20 threads) |
|---|---|---|
| 150 | 0.97 s | |
| 200 | 3.1 s | 1.4 s |
| 300 | | 7.8 s |
| 400 | | 27 s |
| 500 | | 71 s |

The time grows like n^4.25. Rows 1..500 took 56 minutes, split over both Sparks (atom1 n = 1..438, atom2 n = 439..500), using under 4 GB of memory (2.9 GB at n = 448). Rows 501..1000 would take about 35 more hours on both.

## Results

`results/` holds the tables and logs:

* `table_1_1000.txt`: `a355798`.
* `a355801_rows.txt`: `a355801`, rows 1..500.
* `check_a355801_py.txt`: the Python check, rows 1..40.
* The cross-check runs.

`make_bfiles.py` checks the tables against each other and against the OEIS data, then writes `b355798.txt`, `b355799.txt`, `b355800.txt` (n = 1..1000) and `b355801.txt` (rows 1..500). See `submission.md`.

a(n)/n^4 is about 1.29 at n = 1000. For comparison, the value with only simple crossings would be 1 + C + 2 binomial(n-1,2)^2 + (n-1)^4, which is about 1.5 n^4. No region has more than 8 sides for n <= 500, and every row from n = 13 on has 8-gons. At n = 500 about 35.6% of the regions are triangles, 46.8% quadrilaterals and 0.11% 8-gons.
