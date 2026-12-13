# A086832 — extension

A086832(n) = number of tilings of an n X n board (black border) with bbbb, bbww, wbbw, bwwb, wwbb
= number of n X n 0/1 matrices whose rows and columns have only even-length runs of 1s
= number of sets of always-turning disjoint cycles in the n X n grid graph
= main diagonal of A220614.

## Files

| file | purpose |
|---|---|
| `a086832.c` | transfer-matrix program (OpenMP), prints a(n) mod p for given primes |
| `run.py` | picks the primes (rigorous bound + extra check primes), runs workers, CRT |
| `bound.py` | rigorous upper bound for a(n) from strips with free cut edges |
| `make_bfile.py` | rebuilds every a(n) from residue files, re-checks, writes `b086832.txt` |
| `collect.sh` | pulls residue files from the machines and runs `make_bfile.py` |
| `campaign.sh`, `launch37.sh` | NUMA-pinned runs on the Linux boxes |
| `b086832.txt` | the b-file |
| `oeis_edit.txt` | suggested edits for the OEIS draft |

## Method

Row-major, cell by cell. State = n bits: bit j = 1 iff the run of 1s in column j is open with odd
length. The carry along the row equals the parity of the state, so it is not stored (2^n states).
Each cell is a butterfly on pairs (b, b + 2^j): parity(b) even: (x, y) -> (x+y, x); odd: (x, y) -> (y, x);
the last column also kills states with an open row run.

Only half the board is computed: a(2k) = sum u[b]^2 after k rows; a(2k+1) = sum u[b](u[rev(b)^2^k] +
[b_k = 0, parity(b) = 0] u[rev(b)]) after k rows and k cells (the other half is the 180-degree rotation).

Columns are processed in passes over cache-sized tiles (first ~16 columns in place, the rest in
strided tiles of ~10 columns), arithmetic mod primes < 2^31 (`-DW=32`) or < 2^15 (`-DW=16`, half the
memory). Memory is 2^n entries: n = 37 with W=16 needs 256 GiB.

## Verification

- a(1)..a(16) equal the OEIS data; rectangles up to 15 X 18 and 8 X 25 equal Hardin's A220614 b-file;
  full-board runs (no symmetry) agree with the half-board method for n = 17..22.
- Each term: CRT over primes whose product exceeds 2 x a rigorous upper bound, plus >= 2 extra
  primes that must agree; ARM (clang) and x86 (gcc) builds give identical residues.

## A220614 (the whole table)

`a086832 k -R p` (table mode) prints T(R', k) mod p for R' = A086832_RMIN..R from one sweep of about
R/2 rows: after m rows T(2m, k) = sum u[b]^2; halfway through the next row the state is glued to its
180-degree rotation, giving T(2m+1, k) (with the centre-cell formula for odd k, sum u[b]u[rev b] for even k).
`table.py run D --kmin A --kmax B` runs widths A..B for antidiagonals up to D; `table.py bfile D files...`
rebuilds and cross-checks (rigorous bounds, extra moduli, T(R,k) = T(k,R) symmetry) and writes
`b220614.txt`. `collect_table.sh` / `rebuild_all.sh` pull the residue caches from the machines.

## Word sizes

`-DW=32` (moduli < 2^31), `-DW=16` (< 2^15), `-DW=8` (any modulus <= 128, including prime powers such
as 128, 125, 121, 81, 49: the computation only adds, so it works modulo any integer). The 8-bit build lets
machines that cannot hold the 16-bit array contribute residues: `run.py N --w 8 --moduli ...` there, and
`run.py N --w 16 --credit-bits B` for the rest; `make_bfile.py` combines everything.

## Running

```
make                                   # macOS (Homebrew libomp); on Linux: gcc -O3 -march=native -fopenmp -DW=16 ...
python3 run.py 30 --w 32 --extra 2 --hmax 13
python3 make_bfile.py residues.txt
```
