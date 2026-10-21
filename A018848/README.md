# Strobogrammatic squares (OEIS A018848)

[A018848](https://oeis.org/A018848) lists the perfect squares that read the same
when turned upside down (rotated 180 degrees):

| term | square |
|---|---|
| 0 | 0² |
| 1 | 1² |
| 6889 | 83² |
| 69169 | 263² |
| 109181601 | 10449² |

The OEIS entry says the sequence is "probably finite" and lists only these five terms.

**Result: there are no other strobogrammatic squares below 10^60.** Every square with
1 to 60 digits was searched exhaustively (October 2026), with every surviving
candidate checked in exact integer arithmetic. So if a sixth term a(6) exists, it is
larger than 10^60, and the number it is the square of is larger than 10^30.

| digits of n² | program | how |
|---|---|---|
| 1–52 | `strobsq` | exact GMP arithmetic, one run per length |
| 53–60 | `strobsq2` | fast CPU version, each length split into 64 parts run in parallel |
| 44–58 (even), plus 40, 47, 53 | `strobgpu` | Metal GPU version; spot runs and validation, nothing found |

The raw output is in `results.txt` / `log.txt` (1–52 digits) and `results2.txt` /
`log2.txt` (53–60 digits, one log line per part). The results files contain only the
known terms.

## The problem

Turned upside down, the digits 0, 1 and 8 stay the same, 6 and 9 swap, and
2, 3, 4, 5 and 7 stop being digits. A number with digits d[D-1] ... d[1] d[0]
(d[0] = units) is *strobogrammatic* when every digit is one of 0, 1, 6, 8, 9 and

    rot(d[p]) == d[D-1-p]   for every position p,

so the digits pair up from the outside in, and a middle digit (odd D) must be 0, 1 or 8.
For example 6889 → rotate → 6889: the outer pair is 6/9 and the inner pair is 8/8.

The question is whether any square beyond 109181601 has this property. Testing every n
is hopeless at the sizes involved: the squares with 60 digits need about 10^30 values
of n.

## How the search works

### The key idea: the low digits of n² fix its high digits

1. The last j digits of n² depend only on the last j digits of n, because
   n² ≡ r² (mod 10^j) with r = n mod 10^j.
2. If n² is strobogrammatic, its first j digits are the rotations of its last j
   digits, read in reverse order.
3. Knowing the first j digits T of n² pins n down to a narrow interval:
   n² ∈ [T·10^(D-j), (T+1)·10^(D-j)), so n ∈ [√(T·10^(D-j)), √((T+1)·10^(D-j))).

So the search builds n from the right, one digit at a time. Each new digit of n
produces one new digit at the bottom of n², and that digit must be rotatable, which
removes about half of the choices. Its rotation then becomes the next digit at the
top of n², which narrows the interval for n by a factor of 10.

**Example (4-digit squares).** Take n ending in 3. Then n² ends in 9, so it must
start with rot(9) = 6, so n² ∈ [6000, 6999] and n ∈ [78, 83]. The only candidate
ending in 3 is n = 83, and 83² = 6889 is strobogrammatic.

### Why this is fast

At depth j there are about 5^j surviving residues r = n mod 10^j: at each step 4 or 6
of the 10 possible next digits survive (which of the two depends on the part of r²
carried up from the lower digits, H below). Meanwhile
the number of n ≡ r (mod 10^j) inside the interval falls by a factor of 100 per
level (the interval shrinks 10x and the spacing grows 10x). Around j ≈ D/4 only a
handful of candidates per residue remain, and they are tested directly. The total
work is therefore about

    5^(D/4) ≈ 10^(0.175·D)     instead of     10^(D/2) for trying every n,

which is about 3·10^10 candidates instead of 10^30 for 60-digit squares. The search
logs confirm the growth rate: the work multiplies by about 5 for every 4 extra digits
(about 2.24 per 2 digits). For example, `strobsq2` processed 1.7·10^9 leaves at 53
digits, 8.4·10^9 at 57 and 2.4·10^10 at 60.

### Making each step cheap (`strobsq2.c`)

* **No big numbers in the tree.** Each node carries H = ⌊r²/10^j⌋. For the child
  r' = r + c·10^j the identity ⌊r'²/10^j⌋ = H + 2rc + c²·10^j holds exactly, so the
  new digit of n² is that value mod 10 and the child's H is that value / 10: one
  64-bit multiply-add per child.
* **Cheap filtering at the leaves.** The candidates in a leaf are n = q·10^j + r. The
  next low digit of n² depends only on q mod 10, so it comes from a 10-entry table.
  The matching high digit comes from δ = n² − T·10^(D−j), which is a quadratic in q
  and is evaluated in double precision from an exact 256-bit starting value. Only
  about one candidate in 20 survives both tests and is squared exactly.
* **Splitting.** `strobsq2 D parts index` searches one of `parts` disjoint pieces,
  so a length can be spread over many cores or machines.

### The GPU version (`strobgpu.m` + `strob.metal`)

Apple GPUs have no double precision and no fast 64-bit division, so the GPU code is
built around integers and "float-float" numbers (pairs of 32-bit floats with about
48 bits of precision):

1. The CPU walks the tree down to a depth j0 and computes exact (256-bit) starting
   data for each subtree, called a *task*.
2. The **expand** kernel (one thread per task) walks the next L levels using only
   64-bit integer arithmetic and writes a compact 16-byte record for each leaf.
3. The **leafscan** kernel (one thread per leaf) enumerates the leaf's candidates and
   tests four more digit pairs at once:
   * *low side, exactly:* writing n = r + b·10^jL, the next four low digits of n² are
     (H + 2·r·b) mod 10^4. b increases by exactly 1 from one candidate to the next, so
     this value changes by a constant step: one 32-bit addition per candidate;
   * *high side, in float-float:* the four digits of n² just below the top jL come
     from the scaled quadratic, and must be the rotations of the four low digits.
4. About one candidate in 160,000 is reported back, and the CPU verifies each one
   exactly.

Using two kernels instead of one matters: when one thread per task both walked the
tree and scanned the leaves, threads in the same SIMD group stalled on each other's
leaf loops, which made it about 3x slower.

### Exactness: why rounding cannot lose a solution

* `strobsq` uses exact GMP square roots throughout.
* `strobsq2` and `strobgpu` compute the interval for n with double-precision square
  roots and then widen it by a margin of 10^-15 (relative). The worst-case rounding
  error, including the error in the table of powers of 10 above 10^22, is
  5.6·10^-16, so the margin covers it 1.8x over. The GPU narrows each leaf's range in
  float-float with a further margin of ±2 candidates, far above its rounding error.
* All floating-point digit tests treat values near a digit boundary as passing, so
  rounding can only let extra candidates through, never reject a real one.
* Every candidate that survives the filters is checked with exact integer
  arithmetic before anything is reported.

## How the results were checked

* **Brute force.** Both CPU programs reproduce exactly the squares found by testing
  every n < 10^6 (all squares with up to 12 digits).
* **Splitting.** For 40-digit squares, the 4 parts of a split run add up to exactly
  the counts of a single run.
* **GPU against exact CPU counts.** The GPU program reports every candidate with at
  least jL+4 matching digit pairs. That count was compared with an exact CPU count of
  the same set, made by modified copies of `strobsq2` (one squares every candidate
  without filtering; a faster one counts inside its exact check):
  * 23 configurations covering 18–38 digits, with L = 1–5 and various leaf sizes;
  * 40, 44, 47, 50, 53 and 56 digits, each with L = 3 and L = 4.

  Every count matched exactly, for example 29,170 of 29,170 at 53 digits and
  884,608 of 884,608 at 56 digits. The reference programs used for this are not
  included in this directory.
* **Comments only.** When the source comments were added, the code was confirmed
  unchanged: identical token streams for all four files, byte-identical object files
  for the three C/Objective-C programs, and a successful compile of the commented
  kernel.

## Running the programs

```sh
make                     # builds strobsq (needs Homebrew gmp), strobsq2, strobgpu
./strobsq2 30            # all 30-digit strobogrammatic squares (none exist)
./strobsq2 9             # prints: 9 10449 109181601
```

Each solution is printed on stdout as `D n n²`. A line on stderr reports statistics
and marks that the run finished, which is the only evidence of a search that found
nothing.

A length split over 64 parts, 12 at a time (each part appends its "done" line to the
log; check that all 64 are there):

```sh
seq 0 63 | xargs -P 12 -I{} ./strobsq2 60 64 {} >> out60.txt 2>> log60.txt
```

The GPU version (macOS, Metal):

```sh
./strobgpu 56            # D, optionally: L (GPU levels, default 4), leafK, parts index
```

`STROB_VERIFY=P ./strobgpu D` also counts the reported candidates whose outer P digit
pairs match exactly; this is the self-test used for validation.

### Rough speed

These were measured on an Apple M4 Max while other jobs were running, so treat them as
rough. Each extra 4 digits costs about 5x.

| program | 44 digits | 50 digits | 56 digits |
|---|---|---|---|
| `strobsq`, 1 core | ~20 s | | |
| `strobsq2`, 1 core | 2.0 s | 15 s | |
| `strobsq2`, 13 processes | | | 61 s (407 s CPU) |
| `strobgpu` | 0.08 s | 0.26 s | 4.8 s |

Extrapolating at x5 per 4 digits: covering 61–68 digits (bound 10^68) would take
roughly half an hour on the GPU or about 6 hours on 13 CPU cores, and going on to
72 digits (10^72, the limit of `strobsq2`; the GPU code stops at 68) about a day and
a half on the CPU.

## Files

| file | contents |
|---|---|
| `strobsq.c` | first version: exact GMP arithmetic, simple, slower |
| `strobsq2.c` | fast CPU version, no dependencies, splittable |
| `strobgpu.m` | GPU host program: CPU tree walk, batching, exact verification |
| `strob.metal` | GPU kernels `expand` and `leafscan`, float-float arithmetic |
| `Makefile` | builds all three; embeds `strob.metal` into `strobgpu` |
| `results*.txt`, `log*.txt` | output and per-run statistics of the searches |

Every function in the sources has a comment block describing its inputs, outputs,
method and failure modes.

## Limitations

* `strobsq2` handles up to 72 digits (n must fit in 128 bits). `strobgpu` handles
  17–68 digits with its default settings. `strobsq` works for any length but becomes
  very slow above about 76 digits.
* `strobsq` misses the term 0 for one-digit squares (it requires a non-zero last
  digit, which is right for every longer square); `strobsq2` special-cases it.
* Command-line arguments are barely validated. In particular `strobsq` without an
  argument crashes, and a split index ≥ the number of parts searches nothing.
* `strobgpu` needs IEEE-exact float math: the kernel is compiled with fast math off,
  and must stay that way. Because the kernel source is embedded at build time,
  rebuild with `make` after editing `strob.metal`. An earlier version read the file
  at run time, and pairing an old binary with a changed kernel hung the GPU.

## Is the sequence finite?

Probably, but there is no proof. A heuristic: there are about 4·5^(D/2−1)
strobogrammatic numbers with D digits, and a random number near N is a square with
probability about 1/(2√N). Adjusting for the last digit (a strobogrammatic number
ends in 1, 6, 8 or 9, and squares end in 1, 6 or 9 twice as often as random numbers
and never in 8), the expected number of strobogrammatic squares is:

| digits | expected | actual |
|---|---|---|
| 2–9 | 1.8 | 3 |
| 10–60 | 0.12 | 0 |
| more than 60 | 3·10^-9 | ? |

The expected count per length falls like (1/2)^(D/2), so the expected number of terms
beyond what has been searched is negligible.

## OEIS status (checked 2026-10-12)

* **A018848** (this sequence): the published entry is unchanged since August 2014.
  Proposed edits awaiting review:
  * a Mathematica program by Alexander Krivilev (Oct 2026), searching n ≤ 10^6;
  * the keyword `more`, added by Michel Marcus (Oct 5, 2026);
  * the comment "a(6) > 10^56." by Jeff Sponaugle (Oct 10, 2026; punctuation edited
    by Jason Yuen, Oct 12).

  The search described here supports the stronger statement a(6) > 10^60. In the
  discussion, Alexander Krivilev conjectures that the sequence is finite and relates
  it to a subsequence of A018849.
* **[A018849](https://oeis.org/A018849)** (the same question with calculator-style
  digits, where 2 and 5 also read as themselves): a proposed extension by Alexander
  Krivilev adds terms beyond 10^16 and a "Conjecture" link. The current draft lists
  22 terms, ending with (10^10+1)² = 100000000020000000001. Two larger values from the
  proposal, 10001110001² and 10010101001², are valid but are not in the current draft.
* **[A000787](https://oeis.org/A000787)** (strobogrammatic numbers): last revised
  February 2026 (cross-references reorganized); nothing that affects this sequence.
