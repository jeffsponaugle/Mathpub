# A088202 — chromatic number of the n × n queen graph

[OEIS A088202](https://oeis.org/A088202): a(n) = chromatic number of the graph
whose vertices are the squares of an n × n board, two squares adjacent when a
queen can move between them. Every row is a clique, so a(n) ≥ n, and
**a(n) = n exactly when the board can be split into n non-attacking n-queens
placements** ("classes").

## Status (2026-11-09)

**The sequence was not extended.** OEIS has a(1)…a(26); a(27) is the first
open case and it is still open after this work.

| n | a(n) | why |
|---|------|-----|
| 27 | **27 or 28** | open (≤ 28 because a(28) = 28) |
| 28 | 28 | Vasquez 2004; certificate in `results/queen28.txt` |
| 29 | 29 | prime > 3: colour (i, j) with (j − 2i) mod n |
| 30 | 30 | Vasquez & Vimont 2017 (no certificate reproduced here) |
| 31 | 31 | prime |
| 32 | 32 | Vasquez 2004; certificate in `results/queen32.txt` |
| 33, 34 | ? | open |

So **six terms (27…32) can be added the moment a(27) is settled**, and
nothing can be added before that.

What this project did produce:

* A fast search program that reproduces every published hard case up to
  n = 28 in seconds to minutes, with certificates checked by an independent
  verifier (`results/`).
* **New values, not obtainable from the published constructions and, as far
  as a literature search in Nov 2026 could tell, not published: a(36) = 36,
  a(40) = 40, a(44) = 44, a(48) = 48** (certificates in `results/`). They do not extend the OEIS data
  (terms must be consecutive) but are worth a comment on the entry.
* An exact census for n = 12 that matches the published count: 356 colourings
  are mirror-symmetric, 258 of those are symmetric in both mirrors, and
  356 + 356 − 258 = **454**, the total found by Vasquez–Habet and by
  Hamlyn–Stertenbrink.
* A clear picture of why 27 is hard, including three structures that can be
  *proved* useless (below), so nobody needs to burn CPU on them again.

## Build and use

```
make            # builds qclass and qklein
make test       # ~15 s self-test
make verify     # re-checks every stored colouring
```

```
./qclass -n N -L LEVELS [-seed S] [-budget NODES] [-t SEC] [-pins i,j,..] [-count] [-o FILE] [-v]
./qklein -n N [-L LEVELS] [-seed S] [-budget NODES] [-t SEC] [-o FILE] [-v]
python3 verify.py FILE...
```

`LEVELS` is a string with one letter per orbit of classes placed
(see below), e.g.

```
./qklein -n 36 -seed 1 -o q36.txt            # 9 Klein orbits, 4 s
./qclass -n 21 -L qqqqq -seed 1 -o q21.txt   # 5 rotation orbits + centre class, 6 s
./qclass -n 15 -L oqccccc -seed 6 -budget 300000000 -o q15.txt
```

`-budget` restarts with new random choices after that many search nodes;
without it the search is a plain depth-first search and "search exhausted"
is a proof that the structure has no colouring (for that choice of `-pins`).
`qclass` handles n ≤ 31; `qklein` handles even n ≤ 64 (128-bit diagonal masks).
`verify.py` shares no code with the search programs: it checks all
n(n−1)(5n−1)/3 attacking pairs directly.

## Method

The search follows Vasquez (2004–2006) and Vasquez–Vimont (2017): impose a
symmetry on the colouring and place whole orbits of classes at a time, each
found by a depth-first n-queens search.

| letter | orbit placed per level | board |
|--------|------------------------|-------|
| `k` | {S, VS, HS, R²S} — Klein group, V and H the two mirrors | n even |
| `v` | {S, VS} — mirror pair | n even |
| `q` | {S, RS, R²S, R³S} — R = 90° rotation | n odd |
| `c` | {S, R²S} — 180° pair | n odd |
| `o` | the class through the centre, R²-symmetric, placed first | n odd |
| `f` | a single class, no symmetry | any |

Pruning uses the **skip budget**: the ℓ squares of a diagonal are pairwise
adjacent, so in an n-colouring exactly n − ℓ classes have no queen on it.
After i classes are placed each diagonal may hold at most n − i uncoloured
squares, which turns into "the placement being built must hit at least q of
these 2 (or 4) lines"; this is propagated together with row, column and
mandatory-diagonal hidden singles. One pinned square per level removes the
symmetry between orbits, so an exhausted search is a real proof.

## Results

Times are for one core of an M4 Max; "(x of y)" = seeds that finished within
the time allowed.

| n | structure | time | note |
|---|-----------|------|------|
| 12, 16, 20, 24 | `k` × n/4 | < 0.1 s | |
| 28 | `k` × 7 | 0.1–0.2 s | |
| 32 | `k` × 8 | 1 s | |
| **36** | `k` × 9 | 4 s | new |
| **40** | `k` × 10 | 81 s | new |
| **44** | `k` × 11 | 4 min | new |
| **48** | `k` × 12 | 4–8 min (2 of 4) | new |
| 14 | `kk` + `vvv` | < 1 s | |
| 18 | `kkk` + `vvv` | 1–12 s | |
| 22 | `kkkk` + `vvv` | 1–4 min | |
| 26 | `kkkkk` + `vvv` | 4–8 min (2 of 8) | 16 days in 2005 |
| 30, 34 | `k…k` + `vvv` | not found in ~3 CPU-hours each | 30 is known (2017), 34 is open |
| 21 | `qqqqq` | 6 s | |
| 25 | `qqqqqq` | not found in 5 min | (25 has the modular colouring) |
| 15 | `oqccccc` | 20–270 s (7 of 12) | |
| 19, 23 | any `o`/`q`/`c` mix | **not found** in several CPU-hours | although modular colourings exist |
| 27 | everything below | **not found** | |

Mirror symmetry makes the problem easy; rotation symmetry does not. Pure
mirror pairs (`v` only) cost about 6× more per two extra rows (n = 18: ~45 s,
n = 20: ~5 min), Klein orbits are far cheaper still, while the rotation
structures go from ~200 CPU-seconds at n = 15 to nothing in hours at n = 19.

## Why 27 is hard, and what was ruled out

**Only one symmetry is available.** On an odd board a mirror or a diagonal
reflection fixes a line of squares, so a class meeting that line would have
to be its own mirror image, which is impossible. A 90° rotation fixes the
centre, whose class would need n ≡ 0 or 1 (mod 4). So a 27-colouring can
only be symmetric under the 180° rotation R², the weakest symmetry — and
27 ≡ 3 (mod 4), 3 | 27 is the first size where nothing else helps
(15 was done this way by Vasquez; 21 has the 90° rotation).

**What was tried for n = 27** (with `qclass`; these are probes of a few CPU-
minutes per structure, not long campaigns — the point was to see how far each
gets, and none gets close):

| structure | how far the search got |
|-----------|------------------------|
| 13 pairs, centre class left over (`c` × 13) | 11 pairs placed, never the 12th |
| centre class first, then 13 pairs (`o` + `c` × 13) | 11 pairs, never the 12th |
| 5 rotation orbits + 3 pairs (`qqqqqccc`) | 2 pairs, never the 3rd — see (2) |
| 4 rotation orbits + 5 pairs (`qqqqccccc`, `oqqqqccccc`) | 3 pairs, never the 4th |
| 3 rotation orbits + 7 pairs (`qqqccccccc`) | 6 pairs once, never the 7th |
| 5 rotation orbits + 7 unconstrained classes (`qqqqq` + `f` × 6) | 3 of the 7 classes |

Two generic methods were also tried and dropped early: simulated annealing on
a Latin-square encoding stalls at 7–16 conflicts already for n = 11…15, and a
dancing-links exact cover on single squares did not finish n = 10 in ten
minutes.

**Things that are now known not to work** (S, T denote classes; D₊₁, D₋₁,
A₊₁, A₋₁ the four diagonals of length n − 1, each missed by exactly one
class):

1. *Three leftover classes.* If all classes except three come in 90°-rotation
   orbits, the union E of the three is rotation-invariant; it meets the main
   diagonal in the centre and two squares (i, i), (i′, i′), hence the
   anti-diagonal in the centre and (i, i′), (i′, i). The class through (i, i)
   needs an anti-diagonal square, and both candidates share a row or column
   with (i, i). So at most (n − 7)/4 rotation orbits can occur: 5 for n = 27.
2. *Seven leftover classes* (the next case): no colouring exists for n = 11
   (one rotation orbit) or n = 15 (two) — exhaustive search over all choices
   of the leftover diagonal squares, whether or not the seven classes are
   required to be R²-symmetric. For n = 19, 23, 27 none was found. One
   rotation orbit plus five pairs does exist for n = 15 (19 examples found).
3. *"Almost-mirror" colourings.* Pair the classes so that T is the mirror
   image of S except in two rows, where S, T use the middle column; the
   squares left over form one more class Z. Empty for every odd n: if
   (mid − 1, mid) belongs to S, then T has no queen on D₊₁ or A₋₁, so T is
   the unique class missing each; Z must then hit both, and the class whose
   middle-column row is the row of such a hit also misses that diagonal, so
   both hits lie in T's middle row — they coincide, at (mid − 1, mid), which
   is S's square. (If the square is Z's, repeat with row mid + 1.)
   Exhaustive search agrees for n ≤ 15.
4. *Collapsing a mirror-symmetric 28-colouring.* If the corner class N of an
   M-colouring contains, for every other class C with border queens
   (r, M−1), (M−1, c), the square (r, c), and that square is on no diagonal
   of C, then deleting the last row and column gives an (M−1)-colouring.
   Klein-symmetric M-colourings are abundant, so this looked promising, but
   no mirror-symmetric colouring can collapse: C misses both diagonals
   through its square of N, the mirror exchanges D₊₁ with the anti-diagonal
   r + c = M − 2, and chasing the unique missers of those two lines, and then
   of D₋₁ and r + c = M, gives a contradiction in every case (two queens of
   one class in one row, or two different places for N's first-column queen).
   The search (n = 7, 11, 15, 19 exhaustive; n = 23, 27 sampled) agrees.

**Cost of brute force.** The best rotation structure needs ~10¹⁰ search
nodes at n = 15 and found nothing in ~4·10¹¹ nodes at n = 19 or ~2·10¹¹ at
n = 23, where colourings certainly exist. That is a growth factor of at least
40 per four rows, and only a lower bound. Even taking it at face value,
n = 27 needs more than 10¹⁵ nodes (about a month of this 12-core machine at
4·10⁷ nodes per core-second); realistically it is several orders of magnitude
more. And it cannot be excluded that a(27) = 28, in which case no search of
this kind ever terminates.

## Ideas not tried

* A CDCL SAT / CP-SAT attack on the R²-symmetric instance with the skip
  budgets as cardinality constraints (no solver was installed here; published
  SAT work stops at n = 10).
* Class-level local search with an exact end-game.
* n = 34, 38, 42 (`k…k` + `vvv`) and n = 52, 56, 64 (`k` only) with more CPU:
  these look feasible and would be new (n = 52 was not found in 20
  CPU-minutes), as would n = 33, 45 (`q` only), which look hard.

## Files

* `qclass.c` — orbit search for n ≤ 31, all level types.
* `qklein.c` — the same search for even n ≤ 64, `k` and `v` levels only.
* `verify.py` — independent checker.
* `results/queenNN.txt` — one colouring per size found here, with the command
  that produced it.
* `known/chvatal_NN.txt` — the colourings printed on Chvátal's page
  (Vasquez, Stertenbrink), used as test data.

## References

* M. Vasquez, *New results on the queens_n² graph coloring problem*,
  J. Heuristics 10 (2004) 407–413.
* M. Vasquez, D. Habet, *Complete and incomplete algorithms for the queen
  graph coloring problem*, ECAI 2004, 226–230.
* M. Vasquez, *Coloration des graphes de reines*, C. R. Acad. Sci. Paris
  Ser. I 342 (2006) 157–160. <https://www.numdam.org/item/10.1016/j.crma.2005.11.022.pdf>
* M. Vasquez, Y. Vimont, *On solving the queen graph coloring problem*,
  IWOCA 2017, LNCS 10765, 244–251. doi:10.1007/978-3-319-78825-8_20
* V. Chvátal, *Colouring the queen graphs*,
  <https://users.encs.concordia.ca/~chvatal/queengraphs.html>
