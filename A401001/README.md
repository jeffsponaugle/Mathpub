# Searching for more terms of OEIS A401001

[A401001](https://oeis.org/A401001): numbers k such that the digit sum of k in base b
is not prime for every base b with 2 <= b <= floor(sqrt(k)).

Known terms: 1, 2, 3, 4, 8, 16, 64, 114, 190, 204, 294, 366, 378, 390, 554, 1470, 1650.
The entry conjectures that the sequence is finite and records that a(18) > 10^7.

Equivalently, A401001 is the set of k with **A355034(k) > floor(sqrt(k))**.
[A355034](https://oeis.org/A355034)(n) is the least base b >= 2 in which the digit sum
of n is prime. Below it is written w(k).

## Result

**No further terms below 3.8357×10^13.**

| range | machine | time | result |
|---|---|---|---|
| [1, 10^13) | M4 Max, 14 threads | 378 s | exactly the 17 known terms |
| [1, 29334052798464) | M4 Max | 1140 s | the 17 known terms |
| [29334052798464, 38357671346176) | M4 Max | 357 s | no terms |
| [6.04×10^13, 72557083230208) | M2 Ultra, 24 threads | 360 s | no terms |

The second and third rows join without a gap. The runs were stopped there on purpose,
and checkpoints are kept in `runs/`. [1, 10^13) was searched twice, independently.

## Why more terms are very unlikely

A term needs w(k) > floor(sqrt(k)). The largest values of w(k) actually observed are
tiny by comparison. Every k with w(k) > 256 was logged (`-L`), so the table is complete:

| k < | max w(k) for 1650 < k | attained at k | sqrt of the bound |
|---|---|---|---|
| 10^4 | 80 | 9480 | 100 |
| 10^5 | 140 | 24150 | 316 |
| 10^6 | 180 | 173880 | 1000 |
| 10^7 | 212 | 6725550 | 3162 |
| 10^8 | 272 | 79734900 | 10^4 |
| 10^9 | 404 | 886813620 | 31623 |
| 10^10 | 432 | 5117532420 | 10^5 |
| 10^11 | 570 | 13389538470 | 316228 |
| 10^12 | 630 | 699311818590 | 10^6 |
| 10^13 | 678 | 7933830696330 | 3162278 |
| 3.8357×10^13 | 774 | 26373933795300 | 6193357 |

In [6.04×10^13, 7.2557×10^13) the maximum is 782, at k = 69077684128110.

The hardest numbers are highly divisible even numbers, for example
26373933795300 = 2^2·3·5^2·7·13·19·563·90313. The reason is s_b(k) ≡ k (mod b-1): when
gcd(k, b-1) > 1 the digit sum shares that factor and can rarely be prime, so such k
have fewer usable bases. Still, roughly sqrt(k)·phi(k)/k bases remain. If each gives a
prime with probability about 1/log b, the chance that all of them fail falls like
exp(-c·sqrt(k)/log k). At small k that is plausible, which is why the terms stop at 1650;
beyond that it never comes close.

### Records of A355034 (not in the OEIS)

Positions of records in A355034, complete for n < 3.8357×10^13. Note that 8, 16, 64,
114, 294, 366 and 1470 are terms of A401001.

2, 8, 16, 64, 114, 294, 366, 1470, 5670, 7560, 9480, 13950, 24150, 173880, 1730040,
5442702, 6725550, 11822850, 20123400, 45213060, 79734900, 128788650, 177707670,
228208470, 241204110, 670095426, 886813620, 5117532420, 10837556730, 13389538470,
373860921210, 699311818590, 7933830696330, 25664636243610, 26373933795300

Record values:

3, 4, 8, 18, 20, 26, 48, 62, 72, 74, 80, 84, 140, 180, 182, 200, 212, 228, 240, 264,
272, 278, 284, 290, 324, 350, 404, 432, 444, 570, 572, 630, 678, 714, 774

Sources, for k < 10^4 from `ref -R`, for k < 10^9 from `ref -r` (sequential brute force),
and beyond that from the `-L` logs. Where they overlap, from 4.5·10^7 to 8.9·10^8, the
two methods agree exactly. Up to n = 10^4 the records also agree with the OEIS b-file
of A355034. See `OEIS_NOTES.md` for draft entries.

## Method

`a401001.c` is a multithreaded (pthreads) sieve over bit masks.

* Integers are processed in chunks of 2^18, stored as 4096 64-bit words. Bit i of
  word w stands for k = c0 + 64w + i.
* For each base b, the 64-bit mask of positions with a prime base-b digit sum costs
  O(1) per word: a few table lookups and shifts, with no work per individual k.
  * **b = 2^j**: digit sums add over disjoint bits, so
    s_b(c0 + 64w + i) = s_b(c0) + s_b(64w) + s_b(i). The mask is one table entry (or,
    for b >= 64, a 64-bit window of the prime bitmap).
  * **b = 3, 5, 6, 7**: write K0 = qB + lo with B = b^m >= 64. Then
    s_b(K0 + i) = s_b(q) + s_b(lo + i) until lo + i reaches B. The mask is
    `TAB[s_b(q)][lo] | TAB[s_b(q+1)][0] << (B - lo)`.
  * **9 <= b < 64**: the same with B = b^2, using a table whose row y and column l0
    give the primality pattern of y + (l0+i)/b + (l0+i)%b. Because the rows have
    stride b, the index is simply `b*s_b(q) + (K0 mod b^2)`, which takes a single
    multiply-shift division.
  * **b >= 64**: a word spans at most two runs of consecutive digit sums, so the
    mask is two windows of the prime bitmap.
  * The digit sums s_b(q) for the consecutive q values a chunk touches are filled
    with vector adds.
  * All selects in the inner loops are branch-free.
* Words whose bits are all eliminated leave the live list.
* Two filters cut the work:
  * **Odd bases.** For odd b, b-1 is even, so s_b(k) ≡ k (mod 2). An even k
    therefore has an even digit sum, which is prime only if it equals 2. Odd bases
    are applied only to words that still have odd k alive.
  * **Base order.** Bases with gcd(b-1, 6) = 1 are tried first, because the
    longest survivors are multiples of 6.
  Together these bring the work down to about 22 word-passes per 64 integers.
* Every number still alive when two or fewer words of a chunk remain, and every
  number that survives all bases <= 256, gets an exact check of all bases
  2..floor(sqrt(k)). The filters only decide the order of work: a number is
  eliminated only when it has a prime digit sum in some base b <= sqrt(k), so no
  term can be missed.
* Numbers below 2^18 are checked directly.

`ref.c` is an independent brute-force implementation (repeated division for every
k and every base), used only for validation.

## Validation

* Both programs output exactly the 17 known terms for k < 10^7.
* `a401001` and `ref` agree exactly on the term list and on the 24 numbers with the
  largest w(k), in [1, 10^7), [10^9, 2·10^9), [10^12, 10^12 + 5·10^8) and
  [10^14, 10^14 + 3·10^8). For these comparisons a401001 was run with `-B 64`, so
  every number with w(k) > 64 was rechecked exactly. The same agreement was
  re-confirmed on the M2 Ultra.
* Check mode (`-C`) compares every word after every base pass with a direct
  computation. It reported zero mismatches for chunks near 2^20, 10^9, 10^13, 10^14,
  6.3·10^14, 7·10^14, 2^50 and 2^62 (including partial chunks), with bitmask base
  limits of 16, 100, 256 and 1024.
* The A355034 values computed here match the OEIS b-file at every record position
  up to 10^4.
* Interrupting a run with Ctrl-C and resuming it gives the same result as a run
  that was never interrupted.

## Performance

| | throughput |
|---|---|
| ref.c, plain division, 14 threads | ~8×10^7 k/s |
| a401001, Apple M4 Max (10P+4E) | 2.6×10^10 k/s |
| a401001, Apple M2 Ultra (16P+8E) | 3.3×10^10 k/s |

Simulation suggests that words built from one residue class mod 30 (stride 30)
instead of 64 consecutive integers would need about 25% fewer passes.

## Usage

```bash
make
./a401001 1 10^13                    # search 1 <= k < 10^13
./a401001 -c run.ckpt 10^13 10^14    # long run; checkpoints every minute, resumes if rerun
./a401001 -L hard.log 1 10^12        # also log every k with w(k) > 256
./a401001 -C 10^12 10^12+2^20        # self-check the bitmask passes against direct computation
./ref 1 1e7                          # brute-force reference
./ref -R 10000                       # records of A355034
python3 records.py runs/*.hard       # records and per-decade maxima from -L logs
```

Numbers can be written as `123`, `1e12`, `10^12`, `2^40` or sums such as `10^12+5`.
Options:

* `-t` sets the thread count.
* `-B` sets the largest base in the bitmask stage (default 256).
* `-n` turns off odd-base skipping.
* `-O` sets the base order.

Output lines:

* `TERM k`: printed as soon as a term is found.
* `term k`: the final sorted term list.
* `top w k`: the hardest numbers found, exact and complete for w > 256.

Ctrl-C finishes the current chunks and writes the checkpoint.
