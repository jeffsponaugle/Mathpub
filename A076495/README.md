# A076495 — independent check and extension

A076495: a(n) = smallest x with σ(x) mod x = n, or 0 if there is none.

The occasion is an email from Sean Edward Sullivan asking for independent checks of
two claims before he proposes an edit to the entry (revision #34):

1. a(898) = 140729946996736 = 2^23 · 16776317.
2. a(5) > 10^20, if a(5) exists.

Our programs were written from scratch (C11 + pthreads, and CUDA for the GPU sieve),
without Sean's programs, and before we had read Max Alekseyev's `sigma_linear_eq.sage`.
After they were done, we also ran Max's tool itself, with Sean's fix applied, as a
separate check (section "Max Alekseyev's tool"). Its results are listed apart from ours.

Machines: an M4 Max laptop, a Mac Studio (M2 Ultra, 24 cores), and two DGX Sparks
(GB10: 20 Arm cores and a Blackwell GPU, sm_121).

## Results (2026-12-01)

| claim | result | how |
|---|---|---|
| a(898) = 140729946996736 | **Confirmed by two independent methods.** It is the only x ≤ 140729946996736 with σ(x) mod x = 898. | (1) `lpf`, an exhaustive search by largest prime factor, gives identical output on three machines with two compilers. (2) `gsieve` (GPU) and `bfsieve` (CPU) computed σ(x) for every x ≤ 140729946996736 on the two Sparks in 3.75 h. The two methods agree for every n ≤ 1000. |
| a(5) > 10^20 | **Confirmed: no solution x ≤ 10^32.** | parity argument + `a5 sqdfs` (x = m², 2m², to 10^32) + `a5 kdfs` (odd x, σ(x) = 3x + 5). The odd case to 10^32 ran as 48 parts on the Studio and both Sparks: 4.53·10^12 nodes, 39.1 machine-hours (to 10^31: 24 parts, 1.19·10^12 nodes, 9.4 machine-hours). |
| a(5), with Max Alekseyev's tool | no solution x ≤ 10^38 (k = 1..16, with Sean's fix): 10^36 in 608 s on atom2, Sean's run repeated; 10^38 in 58 min on atom1. **No solution x ≤ 10^42** either: all 1,773 slices on all three machines, 2026-12-01 19:30 to 2026-12-02 19:03 (71 Spark-hours of wall time, about 65 at full speed). **With `sle`, our C version of the same search, a(5) > 10^54**: no x ≤ 10^54 with σ(x) ≡ 5 (mod x). Odd x with σ(x) = 3x + 5 took 13.9 min to 10^50 and 2.09 h to 10^52 on the M5. To 10^54 it took 7.35 h on the M5, atom2 and the Studio together (20.7 M5-hours, 3.7·10^11 nodes). All other cases took 5.8, 6.0 and 6.2 min (see the C version section) | not independent of Sean's run (same program), but a different platform, OS and Sage build |
| extension | **b-file n = 1..3341** in `results/b076495_ext.txt`, against n = 1..1000 now | `lpf` to 2^60, `lpfw --band` to 2·10^20, `bfsieve` for ⌊σ(x)/x⌋ = 1; a(2518) from `sle` (next row). n = 2518..3341 were added on 2026-12-04 by `scripts/extend_bfile.py` (`runs/maxale/sle_open/NOTES.md`) |
| a(1510) | **= 147573939610285244416 = 2^33 · 17179867673** | `lpfw --band` to 2·10^20 (19 min on the Studio) |
| a(2518) | **= 10141204801820162928242952503296 = 2^51·4503599627367977**, its 2^k·p bound | `sle -X` over every x up to the bound (k = 1..7 by Robin's bound): 721 slices, 9.3·10^10 nodes, 9,152 s on atom1, exactly one solution, the bound itself; `check_settle.py` passes. It rests on `sle` alone, a port of Max's algorithm. Before it, our search found nothing ≤ 2.36·10^21 and Max's tool nothing ≤ 10^24 (`runs/maxale/sle_2518/NOTES.md`) |
| first unknown | a(3342): no x ≤ 2.36·10^21 (our search) and none ≤ 10^28 (`sle -X`, every slice: 658 slices, 3.8·10^11 nodes, 7.7 h on atom1; `check_settle.py` passes), and a(3342) ≤ 2^56·144115188075852529 ≈ 1.04·10^34 | the 2^k·p family below; `runs/maxale/sle_open/NOTES.md` |
| eleven more terms past the b-file | a(5826) = 2^34·34359732541, a(6546) = 2^34·34359731821, a(4258) = 2^35·68719472477, a(5722) = 2^35·68719471013, a(7018) = 2^35·68719469717, a(6982) = 2^39·1099511620793 = 604462905968369738973184, a(9822) = 2^40·2199023245729 = 2417851628428755629768704, a(4018) = 2^43·17592186040397 = 154742504875321036506136576, a(9922) = 2^45·70368744167741 = 2475880078221626025560768512, a(8326) = 2^47·281474976702329 = 39614081255960247731237158912: in each case the 2^k·p bound itself. **a(7626) = 855157542697840136475 = 3·5²·7·31·61·113·411001·18547013**, odd (σ(x) = 2x + 7626), far below its 2^k·p bound of 1.1·10^40 | The first seven: Max's tool (fixed copy), every x up to the bound (`maxale/settle5.sh`, `maxale/settle.sh`; 9822 finished on atom1 on 2026-12-04). Our own `lpfw --band` to 2.36·10^21, all n ≤ 10^4 (1.5 h on the Studio), finds the same first five, so those have two independent methods, and finds a(7626) as the only x ≤ 2.36·10^21 for n = 7626. `sle -X`, which runs the same algorithm, also confirms a(6982) and a(9822) (`runs/maxale/sle_settle/`). a(4018), a(9922) and a(8326) rest on `sle -X` alone: 26 s, 62 s and 402 s on atom1, exactly one solution each (the bound), and `check_settle.py` passes for each (`runs/maxale/sle_open/NOTES.md`). Max's tool, every x up to 855157542697840136475, finds a(7626) and nothing smaller, so a(7626) also has two methods. Each value checked in Python. |

The extended b-file differs from the OEIS b-file only at n = 898 (0 → 140729946996736).
a(5) is written as 0, the entry's value for "no solution known". Every nonzero value
was re-checked (σ(x) mod x = n) with an independent factorization in Python.

The upper bounds come from x = 2^k·p with p = 2^(k+1) − 1 − n prime, for which
σ(x) = 2x + n. The b-file first stopped at 2517, because the least such bound for 2518
is about 10^31, far beyond the 2·10^20 search. `sle` settled a(2518) at that bound on
2026-12-04, and the b-file now runs to 3341. It stops there because a(3342)'s bound is
about 1.0·10^34. `sle` has found no solution for 3342 up to 10^28 (7.7 h on atom1); scaled
from that run, a search to the bound would take about 2.3 to 4.4 years on atom1.

Other n ≤ 10^4 with no x ≤ 2·10^20: 3342, 4018, 4258, 4362, 4498, 4942, 5466, 5470,
5722, 5826, 5878, 6310, 6546, 6982, 7018, 7626, 7750, 8326, 9362, 9822, 9922, 9982. Of
these, 4258, 5722, 5826, 6546 and 7018 have 2^k·p bounds below 2.4·10^21, and 6982 has
6.0·10^23. A search with Max's tool up to each bound finds nothing smaller, so those six
values are now known (table above). Our `lpfw --band` to 2.36·10^21 = a(4258) finds the
same five values and one more, a(7626) = 855157542697840136475, which Max's tool
confirms. It is odd and far below its 2^k·p bound of 1.1·10^40. The other 16 (6982
included, consistent with a(6982) = 6.0·10^23) have no x ≤ 2.36·10^21. Their next bounds
are 9822 (2.4·10^24), 4018 (1.5·10^26), 9922 (2.5·10^27), 8326 (4.0·10^28), 5466
(2.5·10^30), 2518 (1.0·10^31) and 3342 (1.0·10^34); the rest are above 10^34. An odd
solution like a(7626) can be far below its bound, so the bound order is not the order in
which these values will fall. Since then (2026-12-03 to 12-05), Max's tool and `sle`
settled a(9822), and `sle` alone settled a(4018), a(9922) and a(8326), each at its bound
(table above). Apart from n = 5, the n ≤ 10^4 still open are 3342, 4362, 4498, 4942, 5466,
5470, 5878, 6310, 7750, 9362 and 9982 (11 of them, or 12 with n = 5).

## The programs

All of them print one line per residue, `n count min_x hash`. `hash` is the sum of
mix64(x) over the solutions (mod 2^64), so two programs that find the same set of
solutions print the same line. mix64 is invertible, so a hash can also identify a
missing number (used once below).

### `bfsieve`: brute-force reference (CPU)

A segmented sieve over x computes σ(x) exactly for every x in [lo, hi]. All primes up
to √hi are sieved; the cofactor left over is 1 or a prime. Large primes use a bucket
sieve, so each 2^15-number segment stays in L2. Speed near 10^14: about 1.6·10^8
numbers/s per M4 core, 2.0–2.3·10^9/s on the Studio (24 threads), 1.9–2.4·10^9/s on
a Spark (18 threads). `--selftest` compares every σ(x) with trial division.

Filters for validating the other tools:
- `--sq`: only x = m² or 2m²
- `--odd`: only odd x
- `--filter-k K`: only x with ⌊σ(x)/x⌋ = K
- `--kmin K`: only x with ⌊σ(x)/x⌋ ≥ K

### `cuda/gsieve`: brute-force sieve on the GPU (DGX Spark, sm_121)

The same computation as `bfsieve`, with identical output.
- A scatter kernel writes the multiples of every prime 2048 < p ≤ √hi into per-tile
  hit lists. Each entry carries a "p² | x" flag from a running counter of (x/p) mod p.
- A tile kernel keeps (x / sieved part, σ of sieved part) for 2048 numbers in shared
  memory. It handles odd primes ≤ 2048 directly and the large primes from the list.
  Exact division is multiplication by p⁻¹ mod 2^64, so no FP64 or 64-bit division is
  needed.
- Two CUDA streams overlap the scatter of one pass with the tiles of the previous one.

It runs at 3.8·10^9 numbers/s on one Spark (3.4·10^9/s while `bfsieve` uses the CPU
cores), checkpoints every minute (`--checkpoint FILE`), and needs hi < 2^48.

### `lpf` / `lpfw`: exhaustive search by largest prime factor

Write x = m·p^e with p = P(x) the largest prime factor of x, and P(m) < p. A
depth-first search visits every m that can still take a larger prime within the
bound, keeping s = σ(m) as it goes.

- e = 1: σ(x) = s(p+1) = Kx + n is the same as **p(Km − s) = s − n**. So for each
  K the prime p is fixed by n, and only K with 0 < Km − s < s/P(m) can work. Two
  edge cases:
  - Km = s (m multiperfect): every prime p works. These are the infinite families
    n = 1, 12, 56, 360, 992, 2016, …. Only the least member is recorded (`--stats`
    enumerates them all).
  - Km < s: only possible for small m.
- e ≥ 2: checked directly.

Every candidate is re-verified with an exact σ(x) mod x, and p is proven prime
(deterministic Miller–Rabin below 2^64). All n ≤ nmax are handled in the same pass.
The cost is the number of nodes, which grows about 5.5× per decade: 7.7·10^9 nodes
for N = 1.407·10^14 (3.7 s on the Studio), 7.8·10^12 for N = 2^60 (58 min).

`lpfw` is the 128-bit version (N up to 10^25), with two prunings that are valid for
K = ⌊σ(x)/x⌋ ≥ 2. K = 1 solutions have x ≤ (n−1)², so `bfsieve --filter-k 1` to
10^8 covers them for n ≤ 10^4.
- `--prune2` drops branches that cannot reach σ(x)/x ≥ 2.
- `--band` also drops a node m with K0 = ⌊σ(m)/m⌋ ≥ 2 when σ(m) − K0·m ≥ nmax and
  no x in its subtree can reach σ(x)/x ≥ K0 + 1. Every such x has
  σ(x) − K0·x ≥ (σ(m) − K0·m)·(x/m) ≥ nmax, so its residue is out of range. At 2^60
  this visits 5.9·10^9 nodes instead of 7.8·10^12 (50 s instead of 58 min), with
  identical results. Growth falls to about 4× per decade.

### `a5`: n = 5

Parity reduction. Suppose σ(x) = Kx + 5.
- x even ⇒ σ(x) odd ⇒ x = m² or 2m².
- x odd, K even ⇒ σ(x) odd ⇒ x = m².
- x odd, K odd ⇒ x is not a square, and:
  - K = 1 is impossible. A composite x has σ(x) − x ≥ 1 + √x, so x ≤ 16, and none
    works (5 is untouchable).
  - K ≥ 5 is impossible. Odd x ≤ 10^32 have at most 21 distinct prime factors, so
    σ(x)/x < 4.02.
  - That leaves K = 3: **σ(x) = 3x + 5**.

The three engines:
- `a5 sqsieve`: brute force over m (sieve factorization of m) for x = m² and 2m².
- `a5 sqdfs`: the same set by DFS over m = a·q^f, where q is the largest prime of m.
  For f = 1, σ(x) = A(1 + q + q²) with A = σ(a²) or σ(2a²). For c < A, the equation
  A(1+q+q²) = K w q² + c has exactly one candidate, q = ⌊A/D⌋ + 1 with D = Kw − A.
  Solutions with c ≥ A have q ≤ A ≤ cmax and are enumerated directly.
- `a5 kdfs --K 3 --odd`: odd x with σ(x) = 3x + c. Same largest-prime DFS, solving
  for the last prime, with branches pruned by σ(x)/x < σ(m)/m · ∏ p/(p−1) over the
  fewest primes that fit (a 10^-9 log margin keeps the pruning on the safe side).

`kdfs` details:
- Most nodes (84% at 10^22, more at larger N) are children m·q that can take only
  one more prime. A dedicated loop handles them: the last prime is p = ⌊(s₂ − c)/D⌋,
  estimated in double precision and then corrected exactly. That makes `kdfs` about
  4× faster at 10^24. `--nofast` gives the old path.
- `--part i/k` splits the work into k interleaved parts, run by
  `scripts/k3work.sh` on several machines.

## Max Alekseyev's tool

Sean's note about a bug in Max Alekseyev's `sigma_linear_eq.sage` (arXiv:2601.17832)
led us to install it once our own programs were done: SageMath 10.10 from conda-forge
(Miniforge) on the Studio and both Sparks. Its `res_solve_sigma_abc(a, b, c, U)` solves
a·σ(n) = b·n + c for n ≤ U. It builds n from its smallest primes up, prunes with
abundancy bounds, and finds the last two primes together from the divisors of
C = a(b+c) − bc, since (Ap + B)(Aq + B) = C with A = a − b, B = a. It never loops over
the second-largest prime, which is where most of `kdfs`'s time goes, so it is far
faster: c = 5 to 10^32 takes 26 s on one Spark, against 39 machine-hours for `kdfs`.

- Source: github.com/maxale/multiplicative_functions at b728e223 (`maxale/VERSIONS`).
  Our changes are in `maxale/fixes.diff`:
  - Sean's fix, `if C > 0 and d*d >= C:` in the two-prime loop. The old test exited
    at once when C < 0.
  - A try/except around a stack-limit call that macOS refuses. On macOS, start sage
    after `ulimit -s 65520`.
- The C < 0 bug cannot affect c = 5. C < 0 needs b > a and c > ab/(b − a) > a, so the
  prefix M has σ(M) < c after common factors are removed. For c = 5 that means
  M = 1, 2 or 3, and none of them completes to a solution M·p·q.
- `maxale/slice.sage` splits a search into slices. The x = Q·y with gcd(y, S) = 1
  are res_solve_sigma_abc(σ(Q), k·Q, c, U//Q, coprime_to=S), with brute force when
  U//Q ≤ 10^4. The slices over all Q ≤ U built from the primes of S cover each x once.
  `split.sage` runs slices from a job file, and `runjob.sh` / `sparkq.sh` run them one
  core each, many at a time.
- Sage on Linux can exit with idle `map_reduce` workers still alive, holding the
  output open. `runjob.sh` runs each job in its own session and kills the session's
  process group afterwards.

| run (outputs in `runs/maxale/`) | result |
|---|---|
| smoke test (Studio, both Sparks): c = 898 to 10^15, c = 5 to 10^12 | {2: [140729946996736]}; no solution |
| `splitcheck.sage` (atom2). Brute force to 10^6 (c = 2, 3, 24, 120, 2518; k = 1..7) vs the tool unsplit and in slices with S = 2 and S = 6. Unsplit vs slices to 10^12 (S = 2), c = 898 to 10^15, and to 10^10 (S = 6). | 88 comparisons, 0 mismatches |
| fixed copy vs the b-file, n ≤ 1000 at U = a(n), k = 1..8 (Studio; the range Sean checked) | 995 of 999 agree, a(898) = 140729946996736 included. The four exceptions are the families n = 1, 56, 360 and 992, whose least solutions (2, 84 = 28·3, 840 = 120·7, 1488 = 496·3) the tool skips by design. |
| fixed copy vs our b-file, n = 1001..2517 at U = a(n), k = 1..8 (Studio, `validate.sage`) | 1516 of 1517 agree. The exception is n = 2016 = σ(672), whose least solution 3360 = 672·5 is in the family 672·p that the tool skips by design (with a WARNING). This includes the three largest values, a(1510), a(2050) and a(2262). |
| a(5): c = 5, k = 1..16 as in Sean's run, fixed copy, 20 cores of a Spark | no solution x ≤ 10^38. Time: 10 s to 10^30, 26 s to 10^32, 120 s to 10^34, 608 s to 10^36 (atom2), 3496 s to 10^38 (atom1), nearly all of it k = 3 |
| c = 2518, k = 1..7, one core per slice Q = 2^m (atom1, atom2) | no solution x ≤ 10^24. Core-seconds: 157 to 10^18, 333 to 10^19, 630 to 10^20, 934 to 10^21, 2934 to 10^22, 21,630 to 10^24. The odd slice (m = 0) grows fastest: 13, 36, 93, 300, 1029, 13,055 s |
| c = 2518, k = 1..8, unsplit, 24 cores (Studio) | k = 2 takes 2.8 s to 10^16, 12.1 s to 10^18, 56.0 s to 10^20; the other k are under 6 s |
| n = 5826, 6546 (to 5.9·10^20), 4258, 5722, 7018 (to 2.4·10^21), every slice, atom1 (`settle5.sh`) | one solution each, the 2^k·p bound. The odd slice of k = 2 is much slower when 3 divides n (5826 and 6546: 549 s on 20 cores) than otherwise (4258, 5722, 7018: under 2 min) |
| n = 6982 (to 6.0·10^23), every slice, atom1 (`settle.sh 6982:39`) | one solution, the bound 2^39·1099511620793; 1468 s on 20 cores |
| n = 7626 (to 855157542697840136475, the value `lpfw` found), every slice, atom2 (`slices.sh settle_7626`) | one solution, the value itself, in the odd slice of k = 2 (901 s). 490 slices in 1053 s on 20 cores, shared with an a(5) job |
| c = 2518, odd slice only (k = 2, Q = 1, S = 2), 24 cores (Studio) | no solution. 52 s to 10^22, 613 s to 10^24: 3.4× per decade, the same rate as from 10^21 to 10^22 on one core. The run to 10^26 was stopped unfinished after 10,490 s (2.9 h) to free the Studio for a(5), so from 10^24 the rate is at least 4.1× per decade. A search to 1.01·10^31 would take months of all three machines at least |
| c = 5, k = 3 by slice, one core each (atom2, `c5prof.sh`): Q = 2^m (S = 2) to 10^34; odd x by Q = 3^b (S = 6) and 3^b·5^e (S = 30, b ≤ 3) to 10^32 and 10^34. Output `runs/maxale/c5_slice_profile.txt` | Odd x carries nearly all of k = 3: the even slices take 19 core-s in all at 10^34. By the power of 3, at 10^32 b = 6 takes 70 of 181 core-s, then b = 10, 13, 3, 12, 4, 7. At 10^34, b = 3, 4, 10, 12 and 13 take 85–120 s each and b = 6 more. Within b = 3 the cost sits on even powers of 5 (e = 2 and 6: 43 s each); odd e take no time |
| a(5) to 10^42: c = 5, k = 1..16, 332 jobs / 1,773 slices from `genq.py 5 42`, shared queue on atom1, atom2 and the Studio (`runs/maxale/a5_1e42/`, `a5_1e42_jobs.txt`) | no solution, 0 failed, 0 skipped. 2026-12-01 19:30 to 2026-12-02 19:03; job wall time 23.5 h (atom1), 23.6 h (atom2), 22.0 h (Studio), 71 Spark-hours in all (atom1 ran at half speed for 11.7 h, sharing with n = 9822). The largest slices: Q = 3⁶·5² (on atom1 from 19:30, about 10.6 Spark-hours), Q = 3⁶·5⁶ (28,510 s on the Studio) |
| the 10^42 job layout (`genq.py`) at 10^12, run by the shared-queue workers (`qworker.sh`, 18 on atom2, `qtest.sh`), k = 1..16, splitting k = 2 (c = 90, 150, 462, 1170) or k = 3 (c = 24, 2518), vs the unsplit tool | the same solutions in all six cases (19, 10, 9, 23, 9 and 0). 36 of them are odd solutions of the split k = 2, so the 3^b·5^e slices are exercised |

## Completion without factoring, and a C version (`maxale/c/sle.c`)

**Where the time went.** A serial profile of one slice (σ(x) = 3x + 5, x = 3³·5²·y with
gcd(y, 30) = 1, x ≤ 10^34; `maxale/prof.sage`) took 31 s for only 1,357 nodes. 99% of it
was `divisors(C)`: factoring C = a(b+c) − bc (40–62 digits, up to 2.3 s each) at the
149 nodes whose C passes the range test. At every one of them, the smaller prime p could
only be one of at most 53 integers (`maxale/prof2.sage`). The tree is small; factoring is
what grows, which is why the cost per two decades rose from 6× to 8×.

**The change.** A node (a, b, c, M) is completed by m = p^k or m = p·q with
a·σ(m) = b·m + c. Both completions are now found from bounds, and the tree is unchanged:

- m = p^k: 1 + 1/p ≤ σ(p^k)/p^k = b/a + c/(a·p^k) < p/(p−1) gives
  (a − c)/A ≤ p ≤ (a − 1)/A + 1 with A = b − a > 0, so p is one of about c/A + 2 integers.
- m = p·q, p < q, pq ≤ U/M: with s = p + q and t = pq the equation is A·t − a·s = a − c,
  so a·s ≡ c − a (mod |A|). Each s in the range allowed by t ≤ U/M and s² > 4t gives t,
  then p and q. At the nodes that matter there are 0 or 1 values of s.
- If either set has more than 10^5 candidates, it factors as before (PARI). For c = 5
  that happens at 1–13 nodes per slice.

**Two implementations.**
- `maxale/fast/sigma_linear_eq.sage`: Max's code with only these two steps changed
  (`maxale/fast/`, built by a script from the fixed copy). `VERIFY = True` does both at
  every node and stops if they differ. `fastcheck.sage` runs the checks.
- `maxale/c/sle.c`: C (GMP, pthreads with work sharing, PARI with one stack per thread for
  the fallbacks). It reads the same job lines as `split.sage` ("k c U Q S") and prints the
  same SOL/JOB lines. `-V` factors at every node as well and stops on any difference.
  Build: `maxale/c/build.sh` (macOS, static PARI and GMP; Linux on the Sparks).
  `genk3.py` writes the odd-x slices of σ(x) = 3x + c, `genrest.py` all the others
  (k = 2 for all x, k = 3 for even x, k = 1 and 4..16 for all x).

**The square cases in C.** Max's "odd sigma" branch (a and b + c both odd, so the
cofactor is a square or twice a square) is ported too: the even exponents and bigomega
bounds, the Legendre test on the prime factors of σ(p^k), the test that −cb is a square
mod a, and the last step t² ≡ −c/b (mod a). That last step is also done from bounds where
it can be: t² ≤ U/M < a², so t² = r + j·a for at most U/(M·a) values of j, and only when
those are more than 10^5 does `sle` factor a and take all square roots mod a (Tonelli–
Shanks, Hensel lifting, CRT). With `-X`, `sle` builds Max's tree node for node. Without
it (the default) two things differ, and both can only drop branches that hold no solution
or keep branches the Sage code drops:

- Jumps in the prime wheel. A child for smallest prime p has a cofactor m = p^k·m' with
  m' > 1, whose smallest prime r > p appears to at least the wheel's exponent. Then
  σ(m)/m ≥ (1 + 1/p)(1 + 1/r), so r·((b − a) − a/p) ≥ a(1 + 1/p) − c/p^k. If
  (b − a)p ≤ a, no p up to a/(b − a) works. Otherwise r ≥ r_lb(p), which decreases in p,
  and m ≥ p^k·r_lb^e: the wheel skips every p whose bound exceeds U/M, and stops once
  p^k(p+1)^e > U/M. In σ(x) = 2x + 5, the nodes x = 2^k·m with a = 2^(k+1) − 1 need
  σ(m)/m within 1/a of 1, and the Sage code walks every prime up to (U/M)^(1/4) there;
  at 10^42 one of them took 82 s on its own.
- The Legendre and squareness tests use only cheap steps (the Jacobi symbol, primes
  below 1000, a prime cofactor). When those cannot settle it, the child is kept, and its
  own square-root step rejects it quickly. With `-X` they factor completely, as Max's code
  does.

| check (outputs in `runs/maxale/sle/`) | result |
|---|---|
| patched Sage vs original, the profiled slice at 10^34, verify mode | same 1,357 nodes, no difference at any node; 0.11 s against 29.6 s |
| patched Sage vs original, 160 searches: k = 1..4, c = 1..40, all x ≤ 10^12 | same results and node counts in all 160; 313 solutions |
| C vs original Sage, 521 slices: k = 1..5, c ≤ 999, U = 10^14–10^30, S = 2 (odd x; and Q = 2^m) and S = 30 (Q = 3^b·5^e) (`val1.*`) | the 425 slices C handles: identical solutions (115) and node counts. The other 96 need the square-root branch |
| C verify mode, all 1,340 odd-x slices of σ(x) = 3x + 5 to 10^36 (M5, one process per slice, `k3odd_1e36.verify.out`) | fast completion = factoring completion at all 111,725 nodes; no solution |
| node counts, C vs patched Sage, at 10^42 | identical: 68,685 (Q = 3³·5²), 802,669 (Q = 3⁶·5²), 333 and 29 (Q = 3³¹, 3³⁵, S = 6) |
| C on macOS (clang, M5) vs Linux (gcc, a Spark), all 1,619 odd-x slices to 10^42 | identical: 3,159,227 nodes, no solution (7.4 core-s on the Spark) |
| with the square-root branch: the same 521 slices (`val1.sq*.out`) | all 521 identical to Sage, solutions (130) and node counts, also in verify mode |
| 476 square-heavy slices (`val2.*`): k = 2, c = 1..200, all x ≤ 10^16; k = 1 and 4, c = 1..100, all x ≤ 10^14; k = 3, even x (Q = 2^m), c = 1, 5, 7, 12, 24, 120, x ≤ 10^20; c = 5, k = 1..16, all x ≤ 10^24 | the 474 Sage ran (two k = 3 even slices have 7–9 million nodes): identical solutions (1,430) and node counts, exact tree and verify mode. Verify mode also took all square roots mod a at 3.3 million square-root steps and matched them against the j-enumeration |
| σ(x) = 2x + 5, all x, `-X` vs Sage | identical node counts: 1,104 / 1,295 / 1,857 / 9,409 / 16,583 / 82,641 / 153,504 at 10^24 / 10^26 / … / 10^36 |
| default mode (jumps, cheap tests) vs exact tree and Sage, `val1` and `val2` | the same 130 and 1,431 solutions; node counts differ where the jumps or the cheap tests apply |

**a(5), odd x (σ(x) = 3x + 5), every slice, `sle` on the M5 (18 cores; 10^54 on three
machines):**

| bound | slices | nodes | wall | core-s |
|---|---|---|---|---|
| 10^42 | 1,619 | 3,159,227 | 0.8 s | 8 |
| 10^44 | 1,711 | 14,177,983 | 2.7 s | 41 |
| 10^46 | 1,805 | 81,863,909 | 14 s | 243 |
| 10^48 | 1,896 | 549,759,861 | 112 s | 1,897 |
| 10^50 | 1,990 | 4,349,875,666 | 13.9 min | 14,665 |
| 10^52 | 2,082 | 38,452,153,610 | 2.09 h | 134,966 |
| 10^54 | 2,176 (as 2,852 pieces) | 369,451,195,186 | 7.35 h on 3 machines (20.7 M5-hours) | about 1.34·10^6 at the M5's rate |

No solution in any of them: **no odd x ≤ 10^54 has σ(x) = 3x + 5.**

- **Versions.** The runs to 10^50 used the version before the square-root port
  (`maxale/c/sle_odd_v1.c`). It builds Max's tree node for node, the same as `sle -X` on
  these slices. 10^52 used `sle -X` (the 18:12 build, `sle-mac6`); outputs are in
  `runs/maxale/sle/k3odd_1e52.*`. 10^54 used `sle -X` built from the 22:10 source
  (`sle-mac7`, `sle-linux7`, `sle-studio7`), as 65 queue jobs; outputs are in
  `runs/maxale/a5_1e54/q/done/`.
- **Sage comparison.** The Sage run of the same slices to 10^42 took about 50
  Spark-hours.
- **Growth.** The node count grows 8–10× per two decades (9.61× from 10^52 to 10^54), but
  the time per node barely changes: 3.2–3.6 µs of one M5 core with `-X`.
- **Largest slice.** Q = 3⁶·5²: 367 s on 18 cores at 10^50 (1.9·10^9 nodes), and 3,428 s at
  10^52 (1.7·10^10 nodes). At 10^54 it was split. Its largest piece,
  Q = 3⁶·5²·7·11⁶·13⁴ (S = 30030), took 9,826 s on atom2 (5.2·10^10 nodes). The longest
  job was x_0001 on the Studio: 11,786 s.

The rest of a(5) is x = m² or 2m² (k = 2 for all x, k = 3 for even x, the other k). In
Sage that part goes through the square-root branch, whose time is per node (about
1.5–2 ms, mostly calls to GAP), so the patched copy does not help there.

**a(5), every other slice (`genrest.py`: k = 2, all x; k = 3, even x, one slice per 2^m;
k = 1 and 4..16, all x), `sle` default mode on the M5 (18 cores):**

| bound | slices | nodes | wall | core-s |
|---|---|---|---|---|
| 10^42 | 154 | 1,381,524 | 5.3 s | 82 |
| 10^46 | 167 | 4,384,824 | 13.4 s | 45 |
| 10^50 | 181 | 21,583,617 | 5.8 min | 634 |
| 10^52 | 187 | 147,908,729 | 6.0 min | 2,032 |
| 10^54 | 194 | 252,765,353 | 6.2 min | — |

No solution.

- **10^50.** One node takes 318 s of the 351 s wall time: x = 2^30·m, where a = 2^31 − 1, and
  the primes p from about 2.1·10^9 to 4.3·10^9 are all possible smallest primes of m. Most
  of the run had one core busy. Splitting such a wheel into pieces other threads can take
  would cut it.
- **Versions.** 10^42 was run before the cheap tests, 10^46 and 10^50 after them. 10^52
  ran with the forced square test (2,321 forced tests). At 22:15, before that phase,
  `sle-mac6` on the M5 was replaced (by rename) with the new build. The old file is
  `sle-mac6.v6`.
- **10^52.** The k = 30 wheel took 339 s of the 357 s. 139 other nodes of 1–35 s ran
  alongside it, most of them at prefixes M = 2^18·p² with p just above 2^19 − 1 = 524,287.
  The k = 33 wheel the forced test removes did not appear.
- **10^54.** It ran as three queue jobs:
  - the k = 2 slice on the M5: 373 s, 252,664,260 nodes and 6,167 forced tests. The
    k = 30 wheel took 356 s of that.
  - the other 193 slices on atom2, in about 1 s.

**So a(5) > 10^54, if it exists:** with k = 1..16 (σ(x)/x < 9 for x ≤ 10^54, by Robin's
unconditional bound), the odd slices of k = 3 and these slices cover every x ≤ 10^54, and
none has σ(x) ≡ 5 (mod x).
A second check, written separately from `check54.py`
(`runs/maxale/a5_1e54/verify54_indep.py`, 2026-12-03), agrees:
- each of the 68 outputs has exactly its job's slices, 3,046 in all, each with no solution;
- every Q is S-smooth;
- for each k = 1..16, the slices cover every x ≤ 10^54 exactly once.

The 22:10 build does not change `-X`: the forced test is off in exact mode, and on all
1,711 odd slices at 10^44 it has the same node counts as `sle_odd_v1`.

This rests on Max's algorithm, run by our own implementation. Our independent searches
(`a5 kdfs`, `a5 sqdfs`) reach 10^32.

**How far it can go (2026-12-02, 21:00).**

- **Mode for the odd slices.** The jumps remove only 0.01% of the nodes there, so `-X` is
  fastest: 10^48 in 100 s on the M5, against 112 s for `sle_odd_v1.c` and 118 s in default
  mode.
- **Machine speeds.** The same odd slices (same node counts) took:
  - atom2: 13.9 s to 10^46 and 94.0 s to 10^48;
  - the Studio: 20.0 s to 10^46, with `sle-studio` built there against the Sage env.

  So a Spark does about as much as the M5 (0.98 and 1.07 times), and the Studio about
  0.68 times.
- **Growth.** The odd node count grew 4.5×, 5.8×, 6.7× and 7.9× per two decades from 10^42
  to 10^50, so the odd part of each bound takes:
  - if the factor stays near 8: about 1.7, 13, 107 and 850 M5-hours to 10^52, 10^54, 10^56
    and 10^58;
  - if it keeps rising by about 1.2 per step: about 1.9, 20, 250 and 3,500.

  All four machines together are about 3.8 M5s.

  Measured since: from 10^50 to 10^52 the odd node count grew 8.84×, and the largest slice
  (Q = 3⁶·5²) 9.3×. The odd part took 2.09 h on the M5 (37.5 M5-core-hours, 3.5 µs per
  node). So the factor is still rising, and the second row is the one to expect: about
  21 M5-hours of odd work to 10^54.

  Measured at 10^54: 9.61×, and 20.7 M5-hours of odd work, as predicted. The factor rose
  by 1.28, 0.95, 1.19, 0.93 and 0.77 per step. At about 10.4×, 10^56 would take about
  215 M5-hours of odd work. On the M5, atom2 and the Studio (2.9 M5s on the 10^54 run)
  that is about 3 days; with atom1 as well, about 2.3 days.
- **The other slices** are small, except for single nodes that walk a long prime wheel.
  For σ(x) = 2x + 5:
  - A node x = 2^k·m, with a = 2^(k+1) − 1, survives only if −5 is a square mod a. That
    holds for k = 10, 13, 18, 21, 22, 30, 37 and 45, among 10 ≤ k ≤ 45.
  - Its wheel starts near U = 2^k·a^4 and walks the primes in (a, 2a]. So k = 30 costs
    320 s from 10^46.4 on, and k = 37 about 9 hours of one core from 10^56.9 on.
  - In default mode the cheap square test cannot reject k = 25 or k = 33, where a has a
    composite cofactor above 10^6, so their wheels run for nothing: 13 s at 10^50, and
    roughly 25–40 min at 10^52.
  - Fixed 2026-12-02 22:10 (`sle.c` md5 bed65436…): where that test is undecided and
    a ≥ (b − a)·2^20, so that the wheel starts past about 10^6, `sle` factors the leftover
    cofactor (up to 128 bits) and does the exact test, as `-X` does. This happens at very
    few nodes ("forced" in STAT). It is undecided at 15 million of the 21.6 million nodes
    of the 10^50 run, so it is never done at every node.
  - Checks of the change, in default mode:
    - `val1` and `val2` on the Studio: the same solutions as Sage (130 and 1,430), and
      the same node counts as the previous default mode on all 997 slices.
    - rest_1e50 (Studio): 181 slices, no solution, 20,342,295 nodes against 21,583,617,
      with 12 forced tests. The slow nodes for k = 25 and both 3^16 nodes (13.9 s and
      1.4 s on the M5) are gone. Left are the real k = 21, 22 and 30 wheels: 439 s for
      k = 30, most of the 472 s wall time.

**The 10^54 run (from 2026-12-02 22:23).** Three machines share a queue
(`maxale/c/sleworker.sh`, `runs/maxale/a5_1e54/`).

- **Why split.** The slices of 3⁶·5² and 3⁶·5⁶ alone hold 69% of the odd work, too much
  for one machine. So they are split by the powers of the next prime: (Q, S) becomes the
  pieces (Q·p^e, S·p), e ≥ 0, where p is the smallest prime not dividing S. The pieces
  cover the same x.
- **How the work spreads.** It stays in a few exponents:
  - by 7: e = 1, 4 and 6 (3⁶·5²·7: 47%, ·7⁴: 46%, ·7⁶: 7%);
  - by 11: 11⁴ and 11⁶;
  - by 13: 13⁴ alone takes 85–89%.
- **The job list** (`maxale/c/gen54.py`) splits:
  - by 7: the seven odd slices above 2% at 10^50;
  - by 11: four of the resulting pieces;
  - by 13: three more.

  That gives 2,852 odd pieces in 65 jobs, run with `-X`, plus the 194 other slices in
  three default-mode jobs. The largest pieces hold about 12%, 11%, 9% and 6%. The queue
  hands out the largest first, so they finish long before the rest.
- **Check of the split.** For σ(x) = 2x + c, odd x ≤ 10^14 and c ≤ 300, one slice per c
  and the same range split by 3, 5, 7, 11 and 13 (S up to 30030, 381,600 slices) give the
  identical 93 solutions, in both exact and default mode.
- **Result (2026-12-03 05:45).** All 68 jobs finished at 05:44:39, 7 h 21 min after the
  start. There was no solution and no failure.
  - `maxale/c/check54.py` checks the outputs:
    - every job's output has exactly its job's slices, 3,046 in all, with one STAT line
      each;
    - undoing the splits gives back exactly the 2,176 slices of `genk3.py 5 54` and the
      194 of `genrest.py 5 54`.
  - Machines, node for node on the odd jobs:

    | machine | odd jobs | nodes | busy | per node |
    |---|---|---|---|---|
    | atom2 (20 threads) | 25 | 1.378·10^11 | 7.32 h | 0.191 µs, 1.05 × M5 |
    | the Studio (24 threads) | 24 | 1.156·10^11 | 7.27 h | 0.226 µs, 0.89 × M5 |
    | the M5 (18 threads, from 23:09) | 16 | 1.160·10^11 | 6.49 h | 0.201 µs |

    atom2 also ran d_0001 and d_0002, and the M5 ran d_0000. On these large slices with all
    threads, the Studio did better than the 0.68 measured on the 10^46 slices.
  - The relay on the Studio fed the M5 its 17 jobs and copied all 34 output files to
    atom2. All workers stopped by themselves ("queue empty").

**The 10^56 run (from 2026-12-03 07:26).** The user approved it at 07:20: about 3 days on
atom2, the Studio and the M5. It uses the same queue setup as 10^54: `~/maxale/q/a5_1e56`
on atom2, and `runs/maxale/a5_1e56/` here.

- **The job list** (`maxale/c/gen56.py 56 runs/maxale/a5_1e54/q/done QDIR`) has the same
  splits as 10^54. Each piece's cost is its node count at 10^54.
  - 59 jobs: 2,974 odd pieces from 2,270 slices, plus the 201 other slices.
  - 2,852 pieces have a 10^54 count; the 122 that are new at 10^56 count as 0.
  - The largest pieces hold 14.0%, 14.0%, 12.7%, 6.4%, 5.8% and 5.8%.
- **Not split further.** Splitting the three largest pieces by 17 was measured at 10^48
  (`runs/maxale/a5_1e54/split/split17_1e48.out`). These are 3⁶·5²·7·11⁶·13⁴,
  3⁶·5²·7⁴·11⁶·13⁴ and 3⁶·5⁶·7·11⁶·13⁴, with S = 30030.
  - 17² holds about 90% of each, so the largest job would shrink by only about 10%.
  - The node counts of the 17-pieces add up exactly to the unsplit ones.
- **Checks before the start.**
  - The job files merge back to exactly the 2,270 slices of `genk3.py 5 56` and the 201
    of `genrest.py 5 56`.
  - A smoke test of 7 slices at 10^56 ran cleanly on the M5 in both modes.
  - `sle`'s fixed-size limits all stop with an error rather than give a wrong result: 64
    completions per node, a 256-prime wheel window, and trial division of gcd(a, c).
- **64-bit wheel primes.** A note from 12-02 put `sle`'s limit near 10^56, because
  U^(1/3) passes 2^62 at U ≈ 9.8·10^55. Checked for this run:
  - `-X` (all the odd jobs) has no cutoff. A wheel prime past 2^64 would stop `sle` with
    "prime overflow", which shows up as a failed job.
  - Default mode (only the three d_ jobs) gives up a wheel when a jump target reaches
    2^62. A child past that point has a cofactor m ≥ p·r > 2^124 (m ≥ p²·r² at odd-σ
    nodes). Cofactors m = p^k are found by Case I and m = p² by the square branch. So a
    solution could be lost only at a node with M < U/2^124 ≈ 2^62.03 and
    a/(b − a) ≥ 2^62, that is, a near-k-perfect M with kM − σ(M) of about 16 or less.
  - In the d_ jobs:
    - odd-σ nodes (k even, or x even) need m ≥ p²·r² > 2^248;
    - for k = 1, b < a, so there are no jumps;
    - for k ≥ 5 and odd x, every odd M ≤ 4.7·10^18 has σ(M)/M < 3.6, so a/(b − a) < 3.
  - So the 64-bit limits cannot drop a solution silently at 10^56.
- **Workers** (the same binaries as for 10^54):
  - atom2 from 07:26:40 (x_0000);
  - the Studio from 07:26:50 (x_0001);
  - the M5 from 07:27:18 (x_0002, with d_0000 waiting), fed by the relay on the Studio
    (`~/sle/relay56`).
- **Expected.** If the odd node count grows about 10.4×, the odd work is about 215
  M5-hours. At 2.94 M5s that is about 73 h, so the run ends around 2026-12-06 08:30. At
  10× it would end around 05:45, at 11× around 12:45.
  - The three largest jobs take about 27–34 h each.
  - The k = 30 wheel is still the only long one in the other slices. k = 37 starts only
    near 10^56.9.

## Scripts

- `compare_stats.py A B`: compare two outputs.
- `merge_stats.py`: merge runs over disjoint ranges or disjoint K.
- `check_bfile.py STATS BFILE BOUND`: check a b-file against a complete search.
- `make_bfile.py OUT NMAX STATS:BOUND...`: write the b-file from complete searches.
- `bfworker.sh`: brute-force worker; claims 5·10^11-number chunks with `mkdir`.
- `bf_collect.py N OUT CHUNKS...`: check the chunks tile [1, N] exactly, then merge them.
- `final_compare.py N BRUTE LPF`: brute force vs `lpf`. Least x for every n, count
  and hash for non-family n, and family counts from π(x) via `primecount`.
- `k3work.sh`, `k3chain.sh`: run the parts of the split a(5) odd-case search.
- `k3_collect.py N NPART [--units U] FILES...`: check that every part is present once and
  finished, and that the per-part unit counts fit one global unit list; add up the parts.
- `kdfs_narrow_test.sh "ARGS" CMAX`: for every c with solutions in a wide `kdfs` run, rerun
  with cmin = cmax = c and compare the row.
- `studio_queue{1,2,3,6}.sh`: the Studio's run queues (4 and 5 are in `maxale/`).
- `maxale/`: scripts for Max Alekseyev's tool, run from `~/maxale/fixed` on each machine
  (`bench.sage`, `validate.sage`, `smoke.sage`, `slice.sage`, `split.sage`,
  `splitcheck.sage`, `runjob.sh`, `sparkq.sh`, `slices.sh`, `settle5.sh`, `settle.sh`, `c5time.sh`,
  `after.sh`, `queue4.sh`, `queue5.sh`, `c5prof.sh`). Outputs are in `runs/maxale/`.
- `maxale/genq.py`, `qpop.sh`, `qworker.sh`, `qstat.sh`, `qtest.sh`: a job queue shared by
  the three machines. `genq.py c E DIR` writes the jobs for σ(x) = kx + c, k = 1..16,
  x ≤ 10^E, with k = 3 split into slices. The queue lives on atom2 (`~/maxale/q/NAME`);
  `qworker.sh NAME W NCPU` on any machine takes one job at a time from it, runs it on NCPU
  cores and copies the output back. `scripts/q42watch.sh` reports on the a(5) run to 10^42.
- `maxale/c/gen54.py E SPLITDIR QDIR`, `sleworker.sh`, `m5relay.sh`: the same kind of queue
  for `sle`:
  - `gen54.py` writes the a(5) jobs to 10^E, largest first, splitting the big odd slices.
  - `sleworker.sh hub QNAME W NT SLE` takes jobs from atom2's queue. Jobs named `x_*` run
    with `-X`.
  - `sleworker.sh local ...` runs a local queue on the M5, which cannot reach atom2.
  - `m5relay.sh QNAME [DIR]` runs on a machine that reaches both (the Studio). It keeps
    one job waiting in the M5's local queue and copies the M5's outputs to atom2.
  - `check54.py QDIR GENDIR [E]` checks a finished run. Every job's output must have
    exactly its slices and no SOL, and the pieces must merge back to `genk3.py` and
    `genrest.py`.
  - `gen56.py E PREVDONE QDIR` makes the same job list as `gen54.py`, with costs taken
    from an earlier run's outputs.
  - `qwatch.sh QNAME NJOBS "YYYY-MM-DD HH:MM" [once]` watches a queue from the laptop
    every 10 minutes. It exits on a solution, a failed job, completion, a stall, an
    unreachable machine, or the given time. A stall is a claimed job that is neither
    running nor waiting, a stopped `sle`, or an idle machine while jobs are queued.
  - `qdrain.sh QNAME "YYYY-MM-DD HH:MM" [once]` follows a queue while it drains for a
    pause. A file `STOP` in `~/sle/qrun/QNAME` makes a machine's worker stop after its
    current job. It checks every 5 minutes and exits when a busy machine becomes free
    (for the M5, once its outputs are on atom2) or unreachable, on a solution or a failed
    job, or at the given time.

## Validation

| check | result |
|---|---|
| `bfsieve --selftest` vs trial division, [1, 2·10^5], [10^12, 10^12+2·10^4], [1.40729946990·10^14, +7000] | every σ(x) matches |
| `gsieve` vs `bfsieve`, [1, 10^9] and windows near 1.4·10^14 | identical, about 140 million solutions |
| brute force (`gsieve` + `bfsieve`, both Sparks) vs `lpf`, all x ≤ 140729946996736, n ≤ 1000 | 1000/1000 agree. Least x for every n; count and hash for non-family n; counts for families 1, 12, 56, 360, 992 equal the prime counts (n = 1: all 4,461,401,486,338 primes) |
| the same brute force, n = 0 (x divides σ(x)) | 31 numbers; the hash identifies them as the 31 multiperfect numbers ≤ 1.407·10^14 |
| brute-force pipeline on [1, 1.5·10^12] (3 chunks) | agrees with `lpf`, families via π(x) |
| `lpf` for a(898) on laptop (clang/M4), Studio (clang/M2 Ultra), Spark (gcc/Grace) | identical, 7,708,591,484 nodes |
| `lpf --stats` vs `bfsieve`, all x ≤ 10^8, n ≤ 1000 (count, least x, hash) | 1000/1000 agree, 7,184,075 solutions incl. families |
| `lpfw` vs `lpf`, N = 10^12 | 1000/1000 agree |
| `lpfw --prune2` vs `bfsieve --kmin 2`, 10^9 | agree except families 12/56/360/992, where lpfw by design records only the least member (equal) |
| `lpf` (unpruned, all K) vs `lpfw --band` + `bfsieve --filter-k 1` to 10^8, N = 2^60, n ≤ 10^4 | 10000/10000 agree, 504,854 non-family solutions |
| `lpfw --band` to 2·10^20 vs `lpf` to 2^60 | the same least x for every n with a(n) ≤ 2^60 |
| `lpfw --band` to 2.36·10^21 vs to 2·10^20, n ≤ 10^4 (`runs/studio/lpfw_band_a4258_n1e4.txt`) | the same least x for all 5129 non-family n with a solution ≤ 2·10^20 (1501 gain more solutions). New least x only for 4258, 5722, 5826, 6546 and 7018, equal to Max's tool's values, and for 7626. The same family residues (1, 12, 56, 360, 992, 2016) |
| `a5 sqsieve` and `a5 sqdfs` vs `bfsieve --sq`, 10^9, c ≤ 1000 | 1000/1000 agree |
| `a5 sqsieve` vs `a5 sqdfs`, 10^16 with c ≤ 10^6, and 10^20 and 10^24 with c ≤ 1000 | agree (at 10^24: 1000/1000, 252 solutions; `runs/studio/sq*_1e24_c1000.txt`) |
| `a5 kdfs --K 3` (all x) vs `bfsieve --filter-k 3`, 10^12, c ≤ 1000 | 1000/1000 agree, 382,390,154 solutions incl. families |
| `a5 kdfs --K 2 --odd` vs `bfsieve --filter-k 2 --odd`, 10^9 | 1000/1000 agree, 195 solutions |
| `a5 kdfs --K 2` (all x) vs `bfsieve --filter-k 2`, 10^9 | 1000/1000 agree, 11,667,935 solutions |
| `a5 kdfs` fast loop vs the previous `kdfs`: K = 2, 3, 4; odd and all x; c up to 10^6; N up to 10^24 (15 runs) | identical solutions in every run; identical node counts on laptop, Studio and Sparks |
| `a5 kdfs --part i/k` | parts add up to the unsplit run (nodes and solutions) |
| `a5 kdfs` with a zero-width window (cmin = cmax = c, as in the a(5) runs) vs the wide run, for every c with solutions: K = 2 odd to 10^14 (c ≤ 1000) and 10^16 (c ≤ 10^4), K = 3 to 10^11 (c ≤ 1000) | identical rows for all 945 values of c (3,018 solutions) |
| the 10^31 odd run, 24 parts on three hosts | the Studio and both Sparks each enumerate the same 21,849,217 units, and the per-part counts fit that one list, so the parts tile the search |
| the 10^32 odd run, 48 parts on three hosts | the same check: 24,502,142 units on all three hosts, and the per-part counts fit that one list |
| `lpf` vs OEIS b-file, n ≤ 1000 | 998/998 nonzero entries agree |
| extended b-file, n ≤ 3341 | σ(x) mod x = n for every nonzero value (Python, Pollard rho). For n = 2518..3341, `scripts/extend_bfile.py` also checks each value against the band run to 2.36·10^21 and against `lpf` to 2^60 where the value is at most 2^60 |

## Paused (2026-12-05, 11:47 PST)

- a(5) to 10^56 is paused. Queue `~/maxale/q/a5_1e56` on atom2, 59 jobs, from 2026-12-03
  07:26 (see "The 10^56 run" above). Nothing runs on atom2, the Studio or the M5.
  - At 11:47 a file `~/sle/qrun/a5_1e56/STOP` went onto atom2, the Studio and the M5, so no
    worker takes a new job. `sle` keeps no checkpoint: a job stopped early runs again from
    the start.
  - At 11:49:25 the original session paused atom2's worker and x_0010 with SIGSTOP
    (`kill -STOP -435059`; process group 435059 holds the worker and `sle-linux7`), and at
    11:54:05 it killed them (`kill -KILL -435059`) for a reboot of atom2, both at the user's
    request. x_0010's 1 h 23 min were lost. At 11:55 x_0010 went back in the queue, under
    the queue's lock.
  - At 11:53, on the user's "Stop them now", the Studio's x_0011 (46 min in) and the M5's
    x_0005 (6 h 25 min in) were stopped. Each worker was stopped first, so no failure was
    recorded, and then its `sle`, by PID. Both jobs went back to atom2's queue in job order,
    and their lines left `claimed` (the earlier copy is `claimed.before_pause_20261205`).
  - State at 11:55: 11 jobs done, x_0008 waiting in the M5's local queue (claimed by the
    M5), and 47 queued (x_0005, x_0010, x_0011, x_0012, …), with no solution and no
    failure. Every other claimed job has its output in `done/`. The relay on the Studio
    still runs; it is idle while x_0008 waits, and it does not reach atom2 then.
  - Left: 48 odd jobs, 39% of the odd nodes at 10^54. On the three machines that is about
    27 to 31 hours.
  - Done so far, none with a solution:

    | job | machine | nodes | × 10^54 | wall time |
    |---|---|---|---|---|
    | x_0000 | atom2 | 590,667,033,580 | 11.41 | 31.7 h |
    | x_0001 | Studio | 603,632,259,703 | 11.68 | 37.6 h |
    | x_0002 | M5 | 581,950,329,275 | 12.36 | 33.7 h |
    | x_0003 | atom2 | 271,383,222,031 | 11.39 | 14.5 h |
    | x_0004 | M5 | 206,267,699,808 | 9.59 | 12.2 h |
    | x_0006 | Studio | 118,776,519,542 | 10.22 | 7.3 h |
    | x_0007 | Studio | 109,294,660,881 | 9.98 | 6.9 h |
    | x_0009 | atom2 | 90,446,180,091 | 10.49 | 4.8 h |

    Together they grew 11.33× from 10^54; the smaller ones grew less (10.0× to 10.5×). Per
    node at 10^56, atom2 takes 0.193 µs, the M5 0.210 µs and the Studio 0.223 µs. The three
    d_ jobs (k = 3 even x; k = 1 and 4..16) are done too.
  - To resume:
    1. Remove the STOP files: `rm ~/sle/qrun/a5_1e56/STOP` on atom2, the Studio and the M5.
    2. Start the workers again:
       - atom2: `nohup ~/sle/sleworker.sh hub a5_1e56 atom2 20 ~/sle/sle-linux7 > /dev/null 2>&1 &`
       - the Studio: `nohup caffeinate -i ~/sle/sleworker.sh hub a5_1e56 studio 24 ~/sle/sle-studio7 > /dev/null 2>&1 &`
       - the M5: `nohup caffeinate -i ~/sle/sleworker.sh local a5_1e56 m5 18 ~/sle/sle-mac7 > /dev/null 2>&1 &`
         (it starts with x_0008, already in its local queue)
    3. If the relay is not running on the Studio (after a reboot), start it again:
       `nohup caffeinate -i ~/sle/m5relay.sh a5_1e56 ~/sle/relay56 > /dev/null 2>&1 &`.
       Its state in `~/sle/relay56` survives a reboot.
    4. Watch again from the laptop: `maxale/c/qwatch.sh a5_1e56 59 "YYYY-MM-DD HH:MM"`.
  - Workers: atom2 (`sle-linux7`, 20 threads), the Studio (`sle-studio7`, 24 threads),
    and the M5 (`sle-mac7`, 18 threads, local queue `~/sle/q/a5_1e56`). The M5 is fed by
    `m5relay.sh` on the Studio (`~/sle/relay56`).
- The A374270 pieces on both Sparks are still paused (`ppcu_resume.md`). atom2 is on
  a(5) until the 10^56 run ends.
- atom1 (the original session's runs, `runs/maxale/sle_open/`): a(3342) to 10^28 ended on
  12-05 at 00:20 with no solution. 10^24 sizing runs for 9922, 8326 and 5466 followed, then
  the full runs that settled a(9922) and a(8326) (table above). From 10:36 on 12-05 it ran
  5466 to its bound 2.54·10^30 (`q8`, about 8 to 11 days). The 706 cheap slices finished at
  11:26 with one solution, x = U, so a(5466) < U would need an odd x with σ(x) = 2x + 5466.
  The run was paused at 11:49:21 and killed at 11:53:52 (rc 143), at the user's request.
  Its 706 finished slices are saved, with x = U the only solution; the odd k = 2 slice has
  to run again from the start.

## Build

    make                      # bin/bfsieve bin/lpf bin/lpfw bin/a5 (clang or gcc)
    make -C cuda              # cuda/gsieve on a Spark (nvcc, sm_121)

## Reproduce the headline results

    bin/lpf --N 140729946996736 --nmax 1000 > lpf_898.txt      # a(898), whole b-file
    scripts/check_bfile.py lpf_898.txt oeis/b076495.txt 140729946996736
    bin/a5 sqdfs --N 1e32 --cmin 5 --cmax 5                     # x = m^2, 2m^2
    bin/a5 kdfs  --N 1e28 --K 3 --odd --cmin 5 --cmax 5         # odd x, sigma = 3x+5
    bin/a5 kdfs  --N 1e31 --K 3 --odd --cmin 5 --cmax 5 --top 1e16 --blk 8 --plimit 1e9 \
                 --part I/24 > k3odd_1e31_pIof24.txt 2> k3odd_1e31_pIof24.err   # I = 0..23
    scripts/k3_collect.py 1e31 24 --units 21849217 k3odd_1e31_p*of24.txt
    bin/a5 kdfs  --N 1e32 --K 3 --odd --cmin 5 --cmax 5 --top 1e16 --blk 8 --plimit 1e9 \
                 --part I/48 > k3odd_1e32_pIof48.txt 2> k3odd_1e32_pIof48.err   # I = 0..47
    scripts/k3_collect.py 1e32 48 --units 24502142 k3odd_1e32_p*of48.txt
    bin/lpf  --N 1152921504606846976 --nmax 10000 > lpf_2p60.txt
    bin/bfsieve --hi 1e8 --nmax 10000 --filter-k 1 > k1.txt
    bin/lpfw --N 2e20 --nmax 10000 --band > band_2e20.txt       # a(1510)
    scripts/merge_stats.py all_2e20.txt band_2e20.txt k1.txt
    scripts/make_bfile.py b.txt 10000 all_2e20.txt:2e20 lpf_2p60.txt:1152921504606846976

Brute force on a Spark, one 5·10^11 chunk at a time (the workers claim chunks, so
several can share a range):

    scripts/bfworker.sh gpu LO HI 500000000000          # cuda/gsieve
    scripts/bfworker.sh cpu LO HI 500000000000 18       # bfsieve, 18 threads
    scripts/bf_collect.py 140729946996736 merged.txt runs/bf/out/*.txt
    scripts/final_compare.py 140729946996736 merged.txt lpf_898.txt
