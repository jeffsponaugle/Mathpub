# Magic-square enumeration: feasibility prototypes

Prototype code from a sizing study (November 2026) of two open OEIS terms.

- **A006052(7)**, 7×7 magic squares: out of reach with known methods.
- **A027567(7)**, 7×7 pandiagonal magic squares: reachable with a purpose-built
  method (fix every cell mod 7 first, then lift), at an estimated 10^5–10^6 GPU-hours.

Nothing here is the full counter. These programs measure problem sizes and
validate the method on small cases and on random samples.

Requirements: a C compiler and Python 3 (standard library only).

## pandiagonal/

| File | What it does |
|---|---|
| `explore.py` | Solution-space dimension (24), symmetry group (order 2352), how quickly cells become forced. |
| `gen.py` | Writes a search-plan header for `bt.c`: a cell order plus formulas for the forced cells. |
| `bt.c` | Brute-force counter and search-tree size estimator. Exact at order 5. |
| `lattice.py` | Integer lattice of pandiagonal arrays; writes its reduction mod 7 to `nprime7.h`. |
| `e2.c` | Lift counter, version 1 (meet in the middle). Also samples the balance probability and runs symmetry self-tests. |
| `e3.c` | Lift counter, version 2 (linear algebra over GF(2)), about 12× faster. |
| `s1.c` | Size of the stage-1 tree (enumerating the mod-7 patterns). |
| `aggregate.py` | Turns sampling output into an estimate of A027567(7). |
| `results/sampling_runs.txt` | Raw output of the runs behind the estimate 1.163(5)×10^17. |

### Build and check

```
cd pandiagonal
make            # generates the headers and builds everything
make check      # about 10 seconds
make estimate   # recomputes the estimate from results/sampling_runs.txt
```

`make check` should report 1152 order-5 squares with 1 at the origin
(1152 × 25 / 8 = 3600 = A027567(5)) and identical output from `e2` and `e3`.

### Running the pieces

```
./bt5 1 1                    # order 5, exhaustive
./bt7_greedy 24 3000000 11   # order 7: probe the search tree (prefix depth, probes, seed)
./e3 100 7                   # lift 100 random balanced mod-7 patterns, seed 7
./e2 3 7 self                # the same with symmetry self-tests
./e2 100000000 7 bal         # balance probability only (draws, seed)
./s1 20000000                # stage-1 tree size by random probing
```

`bt7_lines` and `bt7_cross` are the same counter with other cell orders.

### The method

Write each entry as `a = 7X + Y + 1` with digits `X, Y` in 0..6.

1. The pattern `Y` lies in a 24-dimensional affine space over GF(7), so there are
   7^24 candidates. About 2.02×10^-4 of them use each residue exactly seven times.
2. For such a `Y`, `X` must be a permutation of 0..6 on each residue class, with
   every row, column and broken-diagonal sum fixed by `Y`.
3. `X` is found one binary digit at a time. Each digit is a GF(2) linear system
   plus a weight condition per residue class: 2^18 candidates give about 3,870
   parity patterns, each gives 2^11 candidates and about 37 survivors, and the
   last digit is a small linear solve.

On average a balanced `Y` has 24.05 completions.

### Not done

- Enumerating the patterns `Y` once per symmetry class. `s1.c` only sizes the unreduced tree.
- A tuned or GPU kernel. `e3` takes about 0.15 s per pattern on one core.
- A second, independent full pass to catch hardware errors.

## magic/

`sizes.c` computes exact subset counts and sampling estimates of the number of
tuples of pairwise disjoint magic series, the quantities behind the A006052(7)
sizing. It takes about three minutes.

```
cd magic
cc -O2 -o sizes sizes.c -lm && ./sizes
```
