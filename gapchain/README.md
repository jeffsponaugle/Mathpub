# gapchain

Searches for **chains of consecutive primes whose gaps grow by two at each
step**, 2, 4, 6, 8, ... ([OEIS A016045](https://oeis.org/A016045)), and for
the mirror image, gaps that shrink by two down to 2
([OEIS A263049](https://oeis.org/A263049)). Two programs do the searching:
`gapsieve`, a sieve for the chain pattern that runs on CPUs and on Apple
(Metal) and NVIDIA (CUDA) GPUs, and `gapchain_ps`, an exact enumeration of
the primes that serves as an independent cross-check.

In September 2026 these searches found five new terms, all now in the OEIS:

| Sequence | Term | Value | The chain |
| --- | --- | --- | --- |
| A016045 | a(15) | 1,397,398,433,200,922,807 | 16 primes, gaps 2, 4, ..., 30 |
| A016045 | a(16) | 254,345,176,718,302,423,991 | 17 primes, gaps 2, 4, ..., 32 |
| A016045 | a(17) | 307,223,174,679,659,356,577 | 18 primes, gaps 2, 4, ..., 34 |
| A263049 | a(15) | 253,253,149,671,986,953 | 16 primes, gaps 30, 28, ..., 2 |
| A263049 | a(16) | 134,491,669,675,212,201,371 | 17 primes, gaps 32, 30, ..., 2 |

They also gave three new terms each to two related sequences, A349121 and
A090870. [*Solutions found*](#solutions-found) has the details, and
[SEARCH_LOG.md](SEARCH_LOG.md) has the complete record of the searches:
every range, which machine searched it, when, and with what command.

**Contents:** [The problem](#the-problem) ·
[The technique](#the-technique) · [Solutions found](#solutions-found) ·
[Building](#building) · [Usage](#usage) · [Output](#output) ·
[Checkpointing](#checkpointing) · [Performance notes](#performance-notes) ·
[Files](#files)

## The problem

### Chains of consecutive primes

A prime `p` heads a chain of length `L` when the next `L-1` primes — with no
primes skipped in between — sit at exactly these offsets:

```
p, p+2, p+6, p+12, p+20, p+30, ...
        the m-th prime after p is at p + m(m+1)
```

Equivalently, the gap between the m-th and (m+1)-th member of the chain is
`2m`. The smallest interesting example is a chain of five:

```
347, 349, 353, 359, 367
   +2   +4   +6   +8
```

The mirror image is a **decreasing** chain, with gaps 2(L-1), ..., 6, 4, 2.
Its members are `p + m(2L-1-m)`. The example in A263049 is 1979, 1987, 1993,
1997, 1999, with gaps 8, 6, 4, 2.

"Consecutive" is what makes this hard: it isn't enough for `p`, `p+2`,
`p+6`, ... to be prime. Every number between them must be composite too, or
the real gaps between consecutive primes are different.

### The two sequences

[**A016045**](https://oeis.org/A016045) records the *first* prime that heads
each chain length:

> a(n) is the smallest prime prime(k) such that the gaps between the primes
> prime(k), prime(k+1), prime(k+2), ..., prime(k+n) are 2, 4, 6, ... 2n.

[**A263049**](https://oeis.org/A263049) is the mirrored problem:

> a(n) = smallest prime prime(k) such that the gaps between the primes
> prime(k), prime(k+1), prime(k+2), ..., prime(k+n) are 2n, 2n-2, ... 6, 4, 2.

Mind the indexing difference. OEIS counts **gaps**; these programs count
**primes**. A chain of `L` primes has `L-1` gaps, so:

```
gapchain --length  L  =  n + 1
OEIS index         n  =  L - 1
```

| OEIS n | `--length` |                          A016045 a(n) |                          A263049 a(n) |
| -----: | ---------: | ------------------------------------: | ------------------------------------: |
|      1 |          2 |                                     3 |                                     3 |
|      2 |          3 |                                     5 |                                     7 |
|      3 |          4 |                                    17 |                                    31 |
|      4 |          5 |                                   347 |                                 1,979 |
|      5 |          6 |                                13,901 |                                41,203 |
|      6 |          7 |                               128,981 |                               752,251 |
|      7 |          8 |                               128,981 |                             5,647,457 |
|      8 |          9 |                           113,575,727 |                            32,465,047 |
|      9 |         10 |                         2,426,256,797 |                           245,333,233 |
|     10 |         11 |                       137,168,442,221 |                           245,333,213 |
|     11 |         12 |                     4,656,625,081,181 |                        27,797,667,517 |
|     12 |         13 |                   101,951,758,179,851 |                   196,559,847,120,517 |
|     13 |         14 |                   484,511,389,338,941 |                 3,040,284,075,731,561 |
|     14 |         15 |               221,860,944,705,726,407 |               253,253,149,671,986,983 |
|     15 |         16 |   **1,397,398,433,200,922,807** (new) |     **253,253,149,671,986,953** (new) |
|     16 |         17 | **254,345,176,718,302,423,991** (new) | **134,491,669,675,212,201,371** (new) |
|     17 |         18 | **307,223,174,679,659,356,577** (new) |                             not known |

A016045 is due to Robert G. Wilson v, corrected and extended by Jud
McCranie, with `a(11)`–`a(14)` contributed by Dmitry Petukhov and
`a(15)`–`a(17)`, from these searches, by Jeff Sponaugle. The entry cites
Steven Kahan, "2-4-6-8...Prime Gaps That Appreciate", *Journal of Recreational
Mathematics* **25**(1), 44–46, 1993. A263049 is due to Vasily Danilov, with
a(12)–a(14) from Dmitry Petukhov, and a(15) and a(16), from these searches,
from Jeff Sponaugle. Until September 2026 both entries listed terms only
through a(14).

### How the two sequences behave

- **A016045 never decreases.** A chain with gaps 2, ..., 2n also has gaps
  2, ..., 2(n-1), so a(n) ≤ a(n+1). They are equal exactly when the chain
  for a(n) continues with a gap of 2n+2, as for a(6) = a(7) = 128,981, whose
  chain has eight primes. So a search for a(n+1) can start at a(n).
- **A263049 can decrease.** A decreasing chain always ends in a gap of 2, so
  a longer chain contains the shorter pattern as its **tail**, starting at
  its second prime, and a chain can only grow at its **front**. That gives
  a(n) ≥ a(n-1) − 2n, with equality exactly when the prime before a(n-1) is
  a(n-1) − 2n. It happens twice in the known terms: a(10) = a(9) − 20 and
  a(15) = a(14) − 30. The 11-prime chain from 245,333,213, for example, has
  the 10-prime pattern starting at its second prime, 245,333,233, which is
  a(9). The term is the start of the exact (n+1)-prime pattern,
  which may be the tail of a longer chain; `gapsieve --first --gaps dec` ranks
  by exactly that, and says when the pattern ends a longer chain.

### Related sequences

- [A349121](https://oeis.org/A349121): the smallest prime followed by
  **exactly** n gaps 2, 4, ..., 2n, so the chain must stop there. It equals
  A016045(n) unless the chain for A016045(n) continues: at n = 6 it is
  665,111.
- [A090870](https://oeis.org/A090870): where A016045(n) falls among the
  primes, primePi(A016045(n)).
- The "initial primes" families list *every* start of a chain of a given
  length, not just the first: A022004, A078847, A190814, A190817, A190819,
  A190838 and A281448 for 3 to 9 primes with gaps 2, 4, 6, ..., and A022005,
  A078855, A289907, A286891, A290161, A290162 and A290264 for the decreasing
  patterns. A016045(n) and A263049(n) are their first terms.

### Why it takes so much computing

Long chains are rare. Of all the primes below A016045's a(17), about
3.07×10²⁰, only one heads a chain of 17 or more primes with gaps 2, 4, 6, ...:
a(16)'s, which has exactly 17. a(17)'s own chain is the first with 18, and the
first with 19 is somewhere above it. Finding a candidate is only half the job:
a chain is a term only once **every possible start below it** has been
searched, which for A016045's a(17) meant all 3.07×10²⁰ numbers below it. At
the speeds measured here:

| Searching everything below 3.07×10²⁰ with | Rate | Time |
| --- | --- | --- |
| `gapchain_ps`, enumerating every prime (it stops at 1.8×10¹⁹) | ~26 billion numbers/s | ~370 years |
| `gapsieve` on a 14-core laptop CPU | ~115 trillion/s (above 2⁶⁴) | ~1 month |
| `gapsieve` on one Mac Studio GPU | ~1,280 trillion/s | ~3 days |
| `gapsieve` on the whole 13-machine fleet | ~6,500 trillion/s | ~13 hours |

(Rates are in numbers searched per second, written T/s for trillions; the
actual searches ran over about four days as the tools and the fleet grew.)

## The technique

The search never looks at most numbers at all. It sieves for the chain
**pattern**, tests the few survivors with fast probable-prime tests, and
proves every chain it reports exactly. On a GPU, the sieve and the tests run
on the GPU and the CPU proves the results. Big searches are split into pieces
across many machines, and every result is checked independently.
[README_SIEVE.md](README_SIEVE.md) has the full design, the optimization
history and the measurements; this section summarizes it.

### Two programs

- **`gapchain_ps`** enumerates every prime with
  [primesieve](https://github.com/kimwalisch/primesieve) and slides a window
  of `L + 8` consecutive primes across the stream, testing at each position
  whether the forward gaps are 2, 4, 6, .... A prime inside a chain fails its
  very first test (its next gap is already 4 or more), so every chain is
  reported exactly once, from its head, and no backward context is needed.
  That makes the range splittable into independent segments, so it is easy to
  thread and cheap to checkpoint. It is simple and exact, but it pays to look
  at every prime: about 26 billion integers per second near 2×10¹⁷.
- **`gapsieve`** never enumerates primes. It sieves for the pattern directly
  in four stages, each more expensive and each seeing far fewer candidates
  than the one before. It ran at about 145 **trillion** integers per second on
  the same machine's CPU, about 5,000 times faster, in about 17 MB of memory,
  and about ten times that on a GPU.

Both programs have the same command line and the same output, and both have
been verified to produce byte-identical output on every range tested, from
`3..10⁶` through windows at 2.2×10¹⁷, for increasing and decreasing chains
alike. `gapsieve` reproduces every known term of both sequences.

### Stage 1: the wheel

A chain head `p` needs `p + m(m+1)` prime for `m = 0 .. L-1`. Small primes
rule out most residues of `p`: modulo 3 the offsets 0, 2, 6, ... cover the
residues {0, 2}, so unless `p ≡ 2 (mod 3)` one of the first three members is
divisible by 3. Each small prime adds its own constraint. For chains of 16 or
17 primes, combining 2, 3, 5, 7, 11, 13, 17 and 19 by the Chinese Remainder
Theorem leaves a wheel of modulus **9,699,690 = 19#** with only **12,960**
admissible residue classes: 0.134% of all integers. Candidates are addressed
by class, so the other 99.87% cost nothing. The wheel adapts to `--length`,
growing while the class count stays under 24,000.

### Stage 2: the pattern pre-sieve

The range is cut into **segments** of 2¹⁷ wheel turns, about 1.27×10¹²
integers. In a segment each admissible class is an arithmetic progression,
held as a 2¹⁷-bit map. A prime `q` kills the same set of positions in every
class, up to a rotation, so each prime becomes one fixed bit pattern, read at
a per-class offset and ANDed in a whole 64-bit word at a time; several primes
combine into one pattern by the Chinese Remainder Theorem. The 38 primes from
23 to 199 fit in 12 patterns, and because a pattern costs the same however
many bits it clears, the sieve checks **every member** of the chain, not
just the first few. After it, about 13 candidates survive out of each
131,072 for 16-prime chains, one per 7.3 million integers.

### Stage 3: screening

Each survivor's members are tested one at a time, across all of a class's
survivors at once, with a base-2 strong probable-prime test in Montgomery
arithmetic, dropping a candidate at its first composite member. Four
independent tests run interleaved to keep the multipliers busy. Below 2⁶⁴ the
arithmetic is one 64-bit word; above, two words. A "composite" verdict from a
strong test is a proof; a "probably prime" verdict only decides where the
work goes.

### Stage 4: exact verification

A candidate that passes the screen is checked exactly:

- **No interlopers.** Every odd number strictly between consecutive members
  must be composite, or the gaps between consecutive primes differ.
- **Full length.** The walk continues past `L`, up to 80 more primes, so the
  reported length is the true length.
- **Certified primes.** Every member is re-proved prime with a deterministic
  Miller-Rabin test: the 12 smallest prime bases, which is correct for all
  n < 3.18×10²³ (used below 2⁶⁴), and the 13 smallest (2 to 41), which
  Sorenson and Webster proved correct for all n below
  ψ₁₃ = 3,317,044,064,679,887,385,961,981. That makes ψ₁₃ the search's
  ceiling.

The sieve never kills a real chain: it clears a candidate only when a sieve
prime divides one of its members, and every member is larger than every sieve
prime, so that member is a genuine composite. (Below the sieve depth, where a
member could *equal* a sieve prime, a direct scan over a small prime sieve
covers the strip.) `--presieve` and `--depth` only move work between stages
whose rejections are exact, so they never change results. Everything printed
is certified by the deterministic test.

### Finding the smallest chain: `--first`

To compute a term, `--first` asks for the smallest qualifying chain. Threads
work on different segments at once, and segments are handed out in ascending
order, so when a segment produces a hit, every unclaimed segment is above it.
In-flight segments above the hit are abandoned, and in-flight segments below
it are allowed to finish, since one of them could still hold a smaller chain.
The run ends when nothing left could beat the current best, so the reported
prime is the true minimum. The checkpoint records the hit, and its count of
finished segments covers everything below it. *Finding only the first chain*
under [Usage](#usage) has the details.

### On the GPU

`gapsieve` runs the same search on Apple GPUs through Metal (`--gpu` in the
macOS build) and on NVIDIA GPUs through CUDA (`make CUDA=1`). The GPU works on
**units** of up to 16 segments at once:

1. one kernel computes each segment's starting residues for every sieve
   prime;
2. the sieve kernel builds the class bitmaps from the same bit patterns as the
   CPU, in two phases: a few pattern groups are applied densely, the
   surviving words are compacted with a prefix sum, and the remaining groups
   are applied to those words only;
3. the candidates are tested with base-2 strong tests in rounds, one member
   per round for the first few, then the rest together, in 96-bit Montgomery
   arithmetic (three 32-bit limbs, valid for n < 2⁹⁴);
4. the survivors go back to the CPU, which verifies them exactly as in
   stage 4.

The CPU threads keep searching segments of their own beside the GPU. Units
run in order, so checkpoints and `--first` work exactly as on the CPU. The
GPU builds ran about ten times faster than the CPU alone:

| Machine | GPU | `gapsieve --gpu` |
| --- | --- | --- |
| MacBook Pro, M4 Max | Metal | ~1,270 T/s |
| Mac Studio, M2 Ultra | Metal | ~1,280 T/s |
| MacBook Pro, M1 Max | Metal | ~440 T/s once warm |
| DGX Spark (atom1, atom2) | CUDA, GB10 | ~1,360–1,450 T/s |
| Xeon servers, for comparison | none (CPU only) | 100–190 T/s |

Each GPU build was validated before use: the base-2 test against the CPU's on
18.9 million numbers, including strong pseudoprimes and the limb boundaries,
and whole runs of the regression ranges compared with the CPU build's output,
all identical. [README_SIEVE.md](README_SIEVE.md) has the GPU design and its
tuning (*On the GPU (macOS)* and *On NVIDIA GPUs (CUDA)*).

### Searching across many machines

At its largest the search ran on 13 machines: a Mac Studio, three Apple
Silicon MacBook Pros, two NVIDIA DGX Sparks, five Xeon Linux servers, a
Windows laptop under WSL2, and a 2016 Intel MacBook Pro. The method:

- **Pieces sized to finish together.** A range is divided by each machine's
  measured speed and the time it frees up, with the fastest machine at the
  bottom, so the proven bound rises fastest and a find near the bottom is
  confirmed soonest.
- **Split points.** A piece can be cut short at a segment boundary: a small
  watcher script stops a run once its checkpoint covers every start below
  the split, and another machine searches from the split up. Queues run
  pieces one after another on a machine.
- **Confirmation.** A find becomes a term only when every start below it has
  been searched. The coverage is proven from the checkpoints: each piece must
  start at or below where the one before it reached. A find stops only the
  work above it, never the work below it.
- **Checking a new machine.** Every machine runs a fingerprint test before it
  joins (see [*Checking a new machine*](#checking-a-new-machine) under
  Building).
- **Keeping machines working.** Long runs on laptops need mains power and a
  sleep assertion held across a whole chain of runs (on a Mac,
  `caffeinate -s`), not just during each run. On machines people use,
  `nice -n 19` and two free cores keep the machine responsive.

[SEARCH_LOG.md](SEARCH_LOG.md) has the full record, with the lessons where
they were learned.

### Independent checks

Every result was checked by at least one method independent of the code that
found it:

- **`verify_chain.py`** re-tests every number from a chain's first prime to
  its last, in Python, with 13-base Miller-Rabin and separately with
  Baillie-PSW, and checks whether the chain extends.
- **`gapchain_ps`**, enumerating the real primes, reproduced the a(15)
  chains and serves as the reference for `gapsieve`'s output.
- **`tail_check.py`** covered the last million starts below 2⁶⁴, which an
  earlier 64-bit build of `gapsieve` couldn't reach.
- The segment holding A016045's a(16) was searched again by `gapsieve` on the
  CPU alone, a separate code path from the GPU's that found it, with the same
  answer.
- A090870's new terms were computed with primecount by two different
  algorithms, which agree.

## Solutions found

Two new terms were found on 2026-09-23 and three more on 2026-09-27; the
sections below show each chain and how it was found and checked.

| Sequence | Term | Value | Found | Confirmed |
| -------- | ---- | ----- | ----- | --------- |
| A016045 | a(15) | 1397398433200922807 | 2026-09-23 | 2026-09-23, by a second, independent search |
| A263049 | a(15) | 253253149671986953 | 2026-09-23 | at once, from a(14) |
| A263049 | a(16) | 134491669675212201371 | 2026-09-27 00:49 | 2026-09-27 09:47 |
| A016045 | a(17) | 307223174679659356577 | 2026-09-27 14:39 | 2026-09-27 17:08 |
| A016045 | a(16) | 254345176718302423991 | 2026-09-27 16:54 | 2026-09-27 16:54 |

A016045's a(17) was found first: when atom1 found its 18-prime chain, it
was the candidate for both a(16) and a(17), until the laptop found a smaller
17-prime chain while the range below was being confirmed.
### A016045 a(15) = 1397398433200922807

Sixteen consecutive primes with gaps 2, 4, 6, ..., 30:

```
1397398433200922807 1397398433200922809 1397398433200922813 1397398433200922819
1397398433200922827 1397398433200922837 1397398433200922849 1397398433200922863
1397398433200922879 1397398433200922897 1397398433200922917 1397398433200922939
1397398433200922963 1397398433200922989 1397398433200923017 1397398433200923047
```

The next prime is 1397398433200923107, 60 further on rather than 32, so the
chain is exactly 16 primes long and a(16) is a different, larger chain. a(15)
is about 6.3 times a(14), far below the roughly 8×10¹⁸ that the sequence's
earlier growth suggested.

**How it was found.** The search was a single `--first` run from a(14):

```bash
./gapsieve -l 16 -s 221860944705726407 -e 1.8e19 --first -c a15.ck -r --log a15.log
```

Starting at a(14) is enough because the sequence is non-decreasing. The run
began on a 14-core Apple Silicon laptop. After about 0.1% of the range it moved
through its checkpoint to house1, a 32-thread x86-64 Linux machine, built with
GCC and `-march=native` and running at about 112 T/s. The hit came after 6.61%
of the range up to 1.8×10¹⁹; house1's final session took 2h49m.

**How it was checked.**

- **The chain.** primesieve 12.14's exact sieve lists these sixteen numbers as
  consecutive primes with the gaps above. A separate Python Miller-Rabin
  (deterministic below 3.3×10²⁴) finds exactly these sixteen primes between
  a(15) and a(15) + 240, and none in between. `gapchain_ps`, enumerating the
  real primes with primesieve, reports the same chain.
- **Minimality.** The whole range from a(14) up to the candidate was searched
  again on the Apple Silicon laptop, which differs from house1 in CPU
  architecture, compiler (clang) and build. It took 2h09m of search time, and
  the only chain found was this one. Nothing below a(14) can qualify, because
  the sequence is non-decreasing.

### A016045 a(16) = 254345176718302423991

Seventeen consecutive primes with gaps 2, 4, 6, ..., 32:

```
254345176718302423991 254345176718302423993 254345176718302423997
254345176718302424003 254345176718302424011 254345176718302424021
254345176718302424033 254345176718302424047 254345176718302424063
254345176718302424081 254345176718302424101 254345176718302424123
254345176718302424147 254345176718302424173 254345176718302424201
254345176718302424231 254345176718302424263
```

The next prime is 254345176718302424299, 36 further on rather than 34, so the
chain is exactly 17 primes long and a(17) is a different, larger chain. a(16)
is about 182 times a(15).

**How it was found.** The laptop found it at 16:54 on 2026-09-27, 18 minutes
into its part of the last open range below the 18-prime chain (next section),
on its GPU plus 12 CPU threads (a16w80):

```bash
./gapsieve -l 17 -s 252971263259530362880 -e 255239263259530362880 --first -c a16w80.ck -r --log a16w80.log --gpu
```

**How it was checked.**

- **The chain.** `gapsieve` proves each member prime with Miller-Rabin on the
  13 smallest prime bases, which is exact below 3.3×10²⁴, and checks that
  every number between the members is composite. `verify_chain.py`, an
  independent Python check, tested all 273 numbers from the head to the last
  member with the same Miller-Rabin and separately with Baillie-PSW. Both
  found exactly these seventeen primes, and the next prime 36 past the chain.
- **Minimality.** Every start below 2×10²⁰ had already been searched with no
  chain. From 2×10²⁰ to the find, four runs cover every start, each checked
  against its checkpoint: the Studio's a16w18 (2×10²⁰ to its split), atom1's
  a16w66 (from there to 2.329×10²⁰), the laptop's a16w19 (to
  252971263259530362880, where it stopped at 15:38) and the laptop's a16w80.
  In `--first` mode a run finishes every segment below the one holding its
  chain before it stops. a16w80's checkpoint shows 1,080,692 segments done,
  and the chain is in segment 1,080,666. A CPU-only rerun of that segment and
  the ten before it, through a separate code path from the GPU kernels,
  reports the same chain first.

### A016045 a(17) = 307223174679659356577

Eighteen consecutive primes with gaps 2, 4, 6, ..., 34:

```
307223174679659356577 307223174679659356579 307223174679659356583
307223174679659356589 307223174679659356597 307223174679659356607
307223174679659356619 307223174679659356633 307223174679659356649
307223174679659356667 307223174679659356687 307223174679659356709
307223174679659356733 307223174679659356759 307223174679659356787
307223174679659356817 307223174679659356849 307223174679659356883
```

All eighteen are the chain a(17) asks for (gaps 2 to 34). Its first seventeen
are a 17-prime chain too, so when it was found it was the candidate for both
a(16) and a(17). At 16:54 the laptop found the smaller 17-prime chain above,
which is a(16). This one remains a(17)'s candidate: only an 18-prime chain
below it could replace it.

**How it was found.** atom1, one of the two DGX Sparks, found it at 14:39 on
2026-09-27 with the new CUDA build, 83 minutes into its first piece, 3×10²⁰
to 3.594×10²⁰ (a16w40):

```bash
./gapsieve -l 17 -s 3e20 -e 3.594e20 --first -c a16w40.ck -r --log a16w40.log --gpu -t 0
```

**How it was checked.** `gapsieve` proves each member prime with Miller-Rabin
on the 13 smallest prime bases, which is exact below 3.3×10²⁴, and checks
that every number between the members is composite. An independent Python
check tested all 579 numbers from the prime before the head to six primes
past the chain, with the same Miller-Rabin and separately with Baillie-PSW;
both found exactly these primes. The gap after the chain is 30, not 36, so
it has exactly 18 primes. The prime before the head is 24 below it, but an
increasing chain can only grow at its end.

**Why it is the smallest.** Every start below 2×10²⁰ had been searched, and
atom1 searched from 3×10²⁰ up to the chain. All of 2×10²⁰ to 3×10²⁰ was then
searched in 27 pieces on thirteen machines, the last finishing at 17:08 on
2026-09-27. Their checkpoints show that each piece starts at or below where
the one before it reached, so no start was skipped. The only chain in that
range is a(16)'s, and it has exactly 17 primes. Every 18-prime chain begins
with a 17-prime one, so no 18-prime chain starts below this one: it is a(17),
confirmed at 17:08.

### A263049 a(15) = 253253149671986953

Sixteen consecutive primes with gaps 30, 28, 26, ..., 2:

```
253253149671986953 253253149671986983 253253149671987011 253253149671987037
253253149671987061 253253149671987083 253253149671987103 253253149671987121
253253149671987137 253253149671987151 253253149671987163 253253149671987173
253253149671987181 253253149671987187 253253149671987191 253253149671987193
```

**How it was found.** The new decreasing-gap search was being validated by
re-deriving the known a(14) from scratch on the laptop:

```bash
./gapsieve -l 15 -s 3040284075731531 -e 2.6e17 --first --gaps dec
```

In 32.5 minutes at about 128 T/s it returned exactly a(14) =
253253149671986983. It also reported that this 15-prime pattern is the tail of
a 16-prime chain starting 30 lower. The known a(14) chain had been part of a
longer one all along.

**Why it is the smallest.** A 16-prime decreasing chain contains a 15-prime
pattern starting at its second prime, 30 above its head. So
a(15) ≥ a(14) − 30, which is exactly where this chain starts. No further search
is needed.

**How it was checked.** primesieve's exact sieve, the Python Miller-Rabin,
`gapchain_ps` and `gapsieve` all agree. The prime before the head is
253253149671986951, only 2 below, so the chain cannot extend further back, and
a(16) is a different chain.

### A263049 a(16) = 134491669675212201371

Seventeen consecutive primes with gaps 32, 30, 28, ..., 2:

```
134491669675212201371 134491669675212201403 134491669675212201433
134491669675212201461 134491669675212201487 134491669675212201511
134491669675212201533 134491669675212201553 134491669675212201571
134491669675212201587 134491669675212201601 134491669675212201613
134491669675212201623 134491669675212201631 134491669675212201637
134491669675212201641 134491669675212201643
```

**How it was found.** The laptop's GPU found it at 00:49 on 2026-09-27, in
its piece of the search from 1.07×10²⁰ to 1.85×10²⁰ (d16w14), after 35.25%
of the piece:

```bash
nice -n 19 ./gapsieve -l 17 -s 1.07e20 -e 1.85e20 --first --gaps dec -c d16w14.ck -r --log d16w14.log --gpu
```

**How it was checked.** `gapsieve` proves each member prime with Miller-Rabin
on the 13 smallest prime bases, which is exact below 3.3×10²⁴, and checks
that every number between the members is composite. An independent Python
check (`verify_chain.py`) tested all 273 numbers from the head to the last
member, with the same Miller-Rabin and separately with Baillie-PSW. Both
found exactly these 17 primes. The prime before the head is
134491669675212201361, 10 below it, so the chain cannot extend further back.

**Why it is the smallest.** Every chain start below it has been searched,
with no other chain found:
- below 2⁶⁴, on the Studio and the laptop (see
  [*The a(16) searches*](SEARCH_LOG.md#the-a16-searches) in SEARCH_LOG.md),
  with the last million checked in Python;
- 2⁶⁴ to 6.6×10¹⁹, in pieces on nine machines, finished at 18:59 on
  2026-09-26;
- 6.6×10¹⁹ to 1.07×10²⁰, by the M1 Max, the Studio and the laptop, finished at
  09:47 on 2026-09-27, when this became a(16);
- 1.07×10²⁰ up to the chain, by the laptop run that found it, which searched
  every segment below the chain's before stopping.

The pieces meet at their boundaries, each checked against its checkpoint.
### The searches

| Search | Every start searched | Result |
| --- | --- | --- |
| A016045 a(15) | from a(14) = 2.2186×10¹⁷ up to the chain, twice | a(15) = 1.3974×10¹⁸ |
| A016045 a(16) and a(17) | from a(15) up to 3.0722×10²⁰ | a(16) = 2.5435×10²⁰, a(17) = 3.0722×10²⁰ |
| A263049 a(15) | none needed: a(15) ≥ a(14) − 30 | a(15) = a(14) − 30 |
| A263049 a(16) | from a(15) − 32 up to 1.3449×10²⁰ | a(16) = 1.3449×10²⁰ |
| Both, at 2⁶⁴ | the last million starts below 2⁶⁴, in Python | no chain |

The ranges were searched in pieces on up to 13 machines.
[SEARCH_LOG.md](SEARCH_LOG.md) lists every piece, machine, time and command.
### In the OEIS

All five terms are in the OEIS, with new terms for two related sequences,
comments, programs and a correction. Jeff Sponaugle submitted them all, and
the OEIS editors approved them. Revision numbers and dates are from the
entries' histories ([A016045](https://oeis.org/history?seq=A016045),
[A263049](https://oeis.org/history?seq=A263049),
[A349121](https://oeis.org/history?seq=A349121),
[A090870](https://oeis.org/history?seq=A090870)), in US Eastern time.

| Entry | Change | Submitted | Approved |
| --- | --- | --- | --- |
| A016045 | a(15) | revision 32, 2026-09-24 | revision 39, 2026-09-24 |
| A263049 | a(15) | revision 37, 2026-09-24 | revision 39, 2026-09-24 |
| A263049 | a(16), a comment on the gaps around its chain, and the keyword `hard` | revision 40, 2026-09-27 | revision 50, 2026-09-28 |
| A016045 | a(16) and a(17) | revision 40, 2026-09-27 | revision 43, 2026-09-27 |
| A349121 | a(15)-a(17), the "exactly n gaps" terms, equal to A016045's because those chains stop | revision 48, 2026-10-04 | revision 51, 2026-10-06 |
| A090870 | a(15)-a(17) = primePi(A016045(n)): 34287539062666038, 5533761473972926789, 6656852126755763340 | revision 16, 2026-10-04 | revision 19, 2026-10-05 |
| A349121 | a fix to its PARI program, which computed A016045's terms instead | revision 52, 2026-10-10 | revision 57, 2026-10-10 |
| A016045 | a comment (a(n) ≤ a(n+1), with equality when the chain continues) and a Python program | revision 44, 2026-10-10 | revision 47, 2026-10-10 |
| A263049 | a comment (a(n) ≥ a(n-1) − 2n) and a Python program | revision 51, 2026-10-10 | revision 54, 2026-10-10 |

Along the way, Michel Marcus renamed A016045 and A263049 to write prime(k)
for the kth prime instead of p(k). A263049's old b-file, which covered only
a(1) to a(14), was removed, so both entries' b-files are now generated from
their data. The A263049 comment gives the gap before a(16) as 10 and the gap
after its chain as 48; Miller-Rabin and Baillie-PSW, as in
`verify_chain.py`, agree on both. A090870's terms were computed with
primecount, by Gourdon's algorithm and again by Deleglise-Rivat, which agree.

What remains is drafted, ready to paste, in [submission.md](submission.md):
two more comments and wider cross-references for A016045 and A263049, a
clearer name for A349121, two new sequences (10 consecutive primes with gaps
2, 4, ..., 18, and the mirror image), and cross-references from the related
entries back to these two.
### Search status

As of 2026-10-12.

- **A016045** is done through a(17). The next term, a(18), needs a chain of
  19 primes. It is larger than a(17), whose chain has exactly 18 primes, and
  nothing above a(17) has been searched end to end.
- **A263049** is done through a(16). a(17) needs a decreasing chain of 18
  primes, and it is larger than a(16): such a chain would contain a 17-prime
  pattern starting 34 above its first prime, which rules out every start up
  to a(16) itself.
- **No search is running.** The WSL laptop and the Intel Mac were taken out of
  the fleet on 2026-09-27, so 11 machines remain, at about 6,450 T/s
  together. Searching A016045 from a(17) up to 10²¹ would take them about 30
  hours, and each further 10²¹ about 43 hours.
## Building

```bash
make              # both programs
make gapsieve     # just the sieve, which needs nothing else
make clean
```

On a Mac, `make` builds `gapsieve` with the GPU search (`--gpu`). It compiles
`gapsieve_gpu.m`, which includes `gapsieve.c`, links Apple's Metal framework,
and embeds the kernels from `gapsieve.metal` with `xxd`, so the binary stands
alone. `make GPU=0` builds the CPU-only version. Linux builds are unchanged.

The Makefile finds primesieve (needed only by `gapchain_ps`) through
`pkg-config`, then Homebrew, then the compiler's default paths. It also
compiles for the CPU doing the build (`-march=native`, or `-mcpu=native` where
a compiler only knows that spelling). On a 32-thread x86 Linux machine that
doubled `gapsieve`'s speed, from 55 to 112 T/s, because compilers otherwise
target a generic x86-64 without AVX. On Apple Silicon it makes no difference.

A binary built this way may not run on an older CPU, so run `make` on each
machine rather than copying binaries around. `make NATIVE=` builds a portable
binary. After changing flags, run `make clean` first, since make only notices
source changes. The manual commands below build the portable way; add
`-march=native` to match the Makefile.

`gapsieve` has no dependencies:

```bash
cc -O3 -pthread gapsieve.c -o gapsieve
```

With the GPU search, on a Mac:

```bash
xxd -i gapsieve.metal > gapsieve_metal.h
```

```bash
cc -O3 -fobjc-arc -pthread -o gapsieve gapsieve_gpu.m -framework Metal -framework Foundation
```

For `gapchain_ps`, the only dependency is
[primesieve](https://github.com/kimwalisch/primesieve)
(tested against 12.14). If `pkg-config` can see it, one line works on both
platforms:

```bash
cc -O3 -pthread gapchain_ps.c $(pkg-config --cflags --libs primesieve) -lm -o gapchain_ps
```

### macOS

```bash
brew install primesieve
```

Homebrew on Apple Silicon installs under `/opt/homebrew`, on Intel under
`/usr/local`. Apple's `cc` does not search either by default, so pass the
paths explicitly if you are not using `pkg-config`:

```bash
cc -O3 -pthread -I/opt/homebrew/include gapchain_ps.c \
   -L/opt/homebrew/lib -lprimesieve -o gapchain_ps
```

If your editor reports `primesieve.h file not found` while the command line
build succeeds, it is clangd missing the include path. Drop a
`compile_flags.txt` next to the source containing `-I/opt/homebrew/include`.

### Linux

Install the development package:

```bash
sudo apt install libprimesieve-dev      # Debian, Ubuntu
sudo dnf install primesieve-devel       # Fedora, RHEL
sudo pacman -S primesieve               # Arch
```

Then the headers and library are on the default search path:

```bash
cc -O3 -pthread gapchain_ps.c -lprimesieve -lm -o gapchain_ps
```

If your distribution's package is old, or you want to tune the build for your
CPU, compile primesieve from source and point at it:

```bash
cc -O3 -pthread -I/path/to/primesieve/include gapchain_ps.c \
   -L/path/to/primesieve/lib -lprimesieve -lstdc++ -lm -o gapchain_ps
```

`-lstdc++` is only needed when linking primesieve statically — it is a C++
library behind a C API.

### Linux with an NVIDIA GPU (CUDA)

On a Linux machine with an NVIDIA GPU and the CUDA toolkit, `make CUDA=1`
builds `gapsieve` with the CUDA GPU search (`--gpu`), the same search the Macs
run on Metal. It was written for the DGX Spark (GB10, compute capability
12.1, CUDA 13). The Makefile compiles for the GPU in the machine doing the
build (`-arch=native`, which needs CUDA 11.5 or later). To build for another
GPU, set `CUDA_ARCH`, for example `make CUDA=1 CUDA_ARCH=-arch=sm_87` for a
Jetson Orin.

```bash
make CUDA=1 gapsieve
```

By hand:

```bash
cc -O3 -mcpu=native -pthread -c -o gapsieve_cuda_host.o gapsieve_cuda_host.c
nvcc -O3 -arch=sm_121 -o gapsieve gapsieve_cuda.cu gapsieve_cuda_host.o -lpthread
```

Check a new GPU with the fingerprint command (below), run with `--gpu -t 0`.

### Checking a new machine

Every machine is checked before it joins a search. This run lists all 234
chains of length 7 in a window above 2⁶⁴, and the digest of its output must be
`71fe408bdec8f5c6` (on Linux, use `sha256sum`):

```bash
./gapsieve -l 7 -g both -s 2e20 -e 200000000200000000000 -q | LC_ALL=C sort | shasum -a 256 | cut -c1-16
```

Run it once on the CPU, and on a GPU build once more with `--gpu -t 0`. A Mac
without Apple's command-line tools can still run `gapsieve`: build it on
another Mac for that one's architecture and macOS version, copy the binary
over, and check it with this command. For a 2016 Intel MacBook Pro on
macOS 12:

```bash
cc -O3 -arch x86_64 -march=skylake -mmacosx-version-min=12.0 -pthread -o gapsieve gapsieve.c
```
## Usage

```
gapsieve -l LEN -e END [options]
gapchain_ps -l LEN -e END [options]
```

The two programs take the same flags, except the four marked `gapsieve`
only. Every parameter is a flag; nothing is positional, and flags may appear in any
order. Each has a short and a long form.

### Required

| Flag | Meaning |
| ---- | ------- |
| `-l N`, `--length N` | Chain length: the minimum number of **primes** in a run before it is reported. Must be 2–1000. This is `n+1` in A016045 terms. |
| `-e N`, `--end N`    | Highest prime to consider as a chain head, inclusive. `gapsieve` also takes `max`; see below. |

### Optional

| Flag | Meaning |
| ---- | ------- |
| `-s N`, `--start N`      | Lowest prime to consider as a chain head. Default 3; values below 3 are clamped to 3. |
| `-t N`, `--threads N`    | Worker threads, up to 4,096. Default: number of online CPUs. |
| `-g W`, `--gaps W`       | Which chains: `inc` (2, 4, 6, ...; A016045; the default), `dec` (..., 6, 4, 2; A263049) or `both`. `both` does two searches in one pass and takes as long as two separate runs. |
| `-f`, `--first`          | Report only the smallest qualifying chain (for `both`, one of each shape), then stop. See below. `gapchain_ps` supports this for `inc` only. |
| `-c F`, `--checkpoint F` | Checkpoint to `F` periodically and on SIGINT/SIGTERM. |
| `-i S`, `--interval S`   | Checkpoint interval in seconds, 0 to 10,000,000. Default 60. `0` writes only on exit. |
| `-r`, `--resume`         | Resume from `F`. Required if `F` already exists. |
| `-d N`, `--depth N`      | `gapsieve` only: the largest sieve prime (default 199). Tuning only: results are identical at any value. |
| `-p N`, `--presieve N`   | `gapsieve` only: primes up to `N` are sieved against every member of the chain through bit patterns (default 199). Tuning only. |
| `--log FILE`             | `gapsieve` only: also append every message, timestamped, to `FILE`, with a status line once a minute. The long searches all used it. |
| `--gpu`                  | `gapsieve` only, in a GPU build: also search on the GPU (Metal in the macOS build, CUDA with `make CUDA=1`), about nine to twelve times as fast as the CPU alone. `-t` then sets the CPU threads beside it: all cores but two by default, `0` for the GPU alone. See [README_SIEVE.md](README_SIEVE.md#on-the-gpu-macos). |
| `-q`, `--quiet`          | Suppress progress output. |
| `-h`, `--help`           | Print usage. |

`--start` and `--end` bound the chain **head**, not its members. A chain headed
at or just below `--end` is still reported in full even though its later primes
lie past it, so splitting a search into adjacent ranges neither loses a chain
nor cuts one in half.

`--length` is a floor, not an exact match: asking for 9 also reports every
chain of 10, 11, and longer. It is *not* a runtime lever — scanning speed is
effectively identical for 8 or 800, because almost every prime fails the test
on its first gap either way. What it really controls is how much output you
get, and the range width is what controls how long the search takes.

#### Number formats for `--start` and `--end`

Both accept, in any mix:

| Form                  | Example               | Value |
| --------------------- | --------------------- | ----- |
| plain digits          | `113575727`           | 113,575,727 |
| digit separators      | `1_000_000`, `1,000,000` | 1,000,000 |
| scientific / e notation | `1e14`, `2.5e15`, `3.0e15` | 10¹⁴, 2.5×10¹⁵, 3×10¹⁵ |
| magnitude suffix      | `500K`, `20M`, `3G` or `3B`, `300T`, `2P` | 10³, 10⁶, 10⁹, 10¹², 10¹⁵ |

`gapsieve` converts every form exactly, rounding a fraction to the nearest
integer, so `1e20` is exactly 10²⁰ and `2.5e15` exactly 2.5×10¹⁵.
`gapchain_ps` converts digit-only strings exactly, so a literal value above 2⁵³
such as `12345678901234567` survives intact, but its other forms go through
floating point and are rounded to the nearest integer. That's fine for round
magnitudes like `1e14`; use plain digits there when you need an exact odd
starting point. Neither program accepts hexadecimal, and `--length`,
`--threads` and `--interval` must be whole numbers: `-l 16x` is an error,
not 16.

`gapchain_ps` accepts values up to 1.844 × 10¹⁹. `gapsieve` accepts numbers
of any size and searches as high as its proven primality test allows, just
below ψ₁₃ ≈ 3.317 × 10²⁴. `--end max` asks for exactly that: `gapsieve`
lowers any end above the limit to the last start whose chain it can check
(ψ₁₃ − 9,507 at `-l 17`, ψ₁₃ − 273 for `--gaps dec` alone) and says so.

### Finding only the first chain: `--first`

`--first` answers "what is the **smallest** prime heading a chain of at least
this length?" — the A016045 question — and stops as soon as that is settled
rather than scanning to `--end`.

```bash
./gapchain_ps -l 11 -e 2e11 --first
```

```
11: 137168442221 137168442223 137168442227 ... 137168442331

first chain of length >= 11 is at 137168442221, after searching 68.58% of the range in 00:00:07
```

Only the winning chain is printed to stdout — not every chain encountered
along the way — so the output is the answer and nothing else.

**Stopping correctly is the subtle part.** Threads work on different segments
at once, so the first hit *found* is very often not the first hit *in the
range*: a thread scanning segment 7 can report while segments 3 and 5 are
still being scanned. Stopping there would return the wrong prime.

Because segments are handed out in ascending order, the moment any segment `b`
produces a hit the search can conclude:

- every **unclaimed** segment is above `b`, so no new segment is started;
- every **in-flight segment above `b`** is irrelevant and is abandoned
  immediately, mid-scan;
- every **in-flight segment below `b`** is allowed to run to completion,
  because it may still hold an earlier chain.

Whenever one of those earlier segments does produce a better hit, it replaces
the candidate and the same rules apply again from the new, lower segment. The
run ends when no thread is left that could beat the current best, so the
reported prime is the true minimum, not merely the first one noticed. You can
watch this happen — each improvement is announced on stderr:

```
candidate: 40079796917 (length 7, segment 2); finishing earlier segments
candidate: 40066317017 (length 8, segment 1); finishing earlier segments
candidate: 40055475827 (length 7, segment 0)
```

That trace also shows that length does not break ties: the length-8 chain in
segment 1 loses to a length-7 chain in segment 0, because `--first` ranks by
position, and both satisfy the `-l 7` floor.

A worker also stops scanning its own segment at its first hit, since it scans
in increasing order and anything further on is larger.

If the range holds no qualifying chain, `--first` says so and exits 0 — a
complete search that found nothing is a legitimate result, not an error.

`--first` combines with checkpointing, and the mode is recorded in the
checkpoint so a `--first` run cannot be resumed as a counting run or vice
versa. Note that a `--first` checkpoint carries no histogram: only segments
that were scanned to the end count toward the frontier, and the segment
holding the winner was deliberately cut short.

### Exit codes

| Code | Meaning |
| ---- | ------- |
| 0    | Search finished, even if a signal arrived after it had. Under `--first` this covers both "found it" and "no such chain in the range" — check stdout, which is empty in the latter case. |
| 1    | Fatal error, with a message saying which: an unreadable or mismatched checkpoint, out of memory, a GPU that cannot be used, a failed write of the chains to stdout, or an internal primesieve error (`gapchain_ps`). Also a search that stopped short of its range without being asked to, which only a failure explains. |
| 2    | Bad command line. |
| 130  | Stopped by SIGINT or SIGTERM before the search finished; a checkpoint was written if `-c` was given. |

### Computing the small terms

`--first` computes a single term directly — it is exactly the "smallest prime
such that..." question the sequence asks. For `a(8)`, which needs a chain of
`8 + 1 = 9` primes:

```bash
./gapchain_ps --length 9 --end 2e8 --first
```

```
 9: 113575727 113575729 113575733 113575739 113575747 113575757 113575769 113575783 113575799
```

To get the whole head of the sequence from one pass, sort the output first:
threads emit chains out of order, and a chain reported at length 8 is also the
answer for length 7, so each chain has to fill in every shorter length it
covers.

```bash
./gapchain_ps -l 2 -e 3e9 2>/dev/null | sort -k2 -n |
  awk '{for (L = 2; L <= $1 + 0; L++) if (!(L in a)) {a[L] = $2; print L, $2}}' |
  sort -n
```

```
2 3
3 5
4 17
5 347
6 13901
7 128981
8 128981
9 113575727
10 2426256797
```

`gapsieve --first --gaps dec` reproduces every known term of A263049, a(1)
through a(14), and `gapsieve --first` every known term of A016045. To confirm
a hit, rerun a small window around it with the same `--gaps`. Details are in
[README_SIEVE.md](README_SIEVE.md).
## Output

Chains go to **stdout**, one per line: the length, then the primes.

```
 9: 113575727 113575729 113575733 113575739 113575747 113575757 113575769 113575783 113575799
```

With `--gaps dec` or `both`, every line starts with its shape. The increasing
format above stays unchanged when only `inc` is searched:

```
inc 11: 137168442221 137168442223 137168442227 ... 137168442331
dec 11: 245333213 245333233 245333251 245333267 ... 245333323
```

A decreasing chain is printed whole, from its first prime, including the
primes before the pattern if it extends backwards.

A trailing `+` means the chain filled the entire `--length + 8` window, so its
true length may be greater than the number shown. To resolve one, rerun that
neighbourhood with a larger `--length` — the window grows with it.

Under `--first`, stdout carries exactly one such line: the winning chain.

Progress, the header, and the final statistics go to **stderr**, so
`> chains.txt` captures exactly the chains and nothing else.

### Progress and ETA

When stderr is a terminal, a single line repaints four times a second:

```
  3.14%  at 1.00941e+14  15.65G/s  eta 00:30:56  elapsed 00:01:00  64 chains
```

The fields are percent of the range completed, the position the completed
prefix has reached, numbers scanned per second, estimated time remaining,
elapsed time, and chains found so far. The rate and ETA are measured from the
start of *this* run, so after a resume they describe the remaining work, not
the whole range.

When stderr is redirected to a file, the same line is written once a minute
with a newline instead — useful for a `nohup`'d multi-day run. `-q` silences
both.

### Final statistics

Printed on normal completion and on Ctrl-C:

```
completed 100.00% of 3..200000000000 (11921/11921 segments), 00:00:09 elapsed
chains by length:
       7            6551   87.69%
       8             823   11.02%
       9              80    1.07%
      10              15    0.20%
      11               2    0.03%
   total            7471
```

Only non-empty lengths are listed. The highest possible bucket is
`--length + 8`, and if it is non-empty it is labelled with a `+` to match
the per-chain marker — those chains filled the window and may be longer. The
run above found nothing that long, so its buckets stop at 11.

## Checkpointing

Long searches are meant to be interruptible. Add `--checkpoint FILE`:

```bash
./gapchain_ps -l 16 -s 2.2e17 -e 5e17 --checkpoint run.ck > chains.txt
```

The file is rewritten every 60 seconds (`--interval` to change), and once more
on exit — whether that exit is normal completion or Ctrl-C.

To resume, repeat the *same* search and add `--resume`:

```bash
./gapchain_ps -l 16 -s 2.2e17 -e 5e17 --checkpoint run.ck --resume >> chains.txt
```

Note the `>>`. The program never touches your output file, so append unless
you want to discard the chains found before the interruption.

### How it works, and what it guarantees

The range is cut into fixed-size segments handed to threads in order. The
segment size is chosen at startup — 2²⁴ integers for low searches, growing
with √`end` up to 2³² for high ones, because each segment pays an O(√`end`)
iterator setup that must be amortized (at 2.2×10¹⁷, 2²⁴ segments spend 80% of
their time on setup). The chosen size is recorded in the checkpoint, and
resume adopts whatever the file says, so checkpoints written by older builds
still work. A checkpoint stores the number of *leading* segments that are
completely finished, plus the chain histogram for exactly those segments.
Segments that finish out of order wait to be counted until the frontier
reaches them, so the file always describes a consistent prefix of the range,
never a patchwork.

Ordering is deliberate: the frontier is sampled first, then stdout is flushed,
then the file is written to `FILE.tmp`, fsynced, and renamed into place. So
every chain the checkpoint claims to have found has already been written out,
and a crash mid-write cannot corrupt an existing checkpoint. "Written out"
means handed to the operating system: the checkpoint itself is fsynced, but
stdout is only flushed. A crash or kill of the program loses nothing the
checkpoint counts, but an operating-system crash or power failure could lose
the last chain lines the system hadn't yet written to disk, while the
checkpoint says their segments are done.

The guarantee on resume is **no gaps, but possibly duplicates**. Work between
the last checkpoint and the interruption is redone, so those chains are
printed a second time. Sort and `uniq` if you need exact counts from a
resumed output file:

```bash
sort -u chains.txt | wc -l
```

A clean Ctrl-C redoes very little. Each CPU thread abandons the segment it
is on, the GPU finishes its units in flight, and the final checkpoint records
everything finished below the lowest abandoned segment. Segments that finished
beyond it are searched again on resume, so their chains are printed twice.
With CPU threads alone that's rare, since they work through the segments
almost in step. With `--gpu` and CPU threads it is normal, because the GPU runs
far ahead of the CPU threads: stopped after 3 seconds, a test run at `-l 8`
printed 565 of its 2,258 chains twice. `--first` runs print nothing per
segment, so there it only means a fraction of a second of repeated work.
`SIGKILL`, a crash or a power loss repeats up to the last `-i` seconds of
work. A hard kill can also leave one
truncated line at the end of the output file, from a partially flushed buffer;
the chain in it is re-emitted in full on resume.

If writing the chains to stdout fails (a full disk, say), the program stops
at once with exit status 1, before it writes another checkpoint, so a
checkpoint never counts segments whose chains were lost. Running out of
memory, or a GPU unit that keeps failing, is handled the same careful way:
the first stops the run with a message and leaves the last checkpoint as it
was, and the second hands the unit's segments to the CPU. No failure marks a
segment as searched without searching it, and a run that ends short of its
range for any reason other than a signal exits 1 and says so.

### Interrupting

The first Ctrl-C asks the workers to stop at their next segment boundary,
which takes under a second per thread. It then writes the checkpoint and
prints statistics. A second Ctrl-C exits immediately, leaving the previous
checkpoint intact.

### Safety rails

- If `FILE` exists and you did not pass `--resume`, the program refuses to
  start rather than overwrite a long run's progress.
- If `FILE` describes a different `--length`, range, or `--first` setting,
  resuming is a fatal error and both searches are printed for comparison.
- Resuming a finished checkpoint reprints its statistics and exits 0.
- The thread count is *not* part of the checkpoint; resuming with a different
  number of threads is fine.

### Checkpoint file format

Plain text, safe to read and to hand-edit if you know what you are doing:

```
gapchain_ps-checkpoint 1
k 9
lo 100000000000000
hi 130000000000000
segsize 16777216
nseg 1788140
first 0
done 6104
found 4
len 9 3
len 10 1
len 11 0
...
```

`k` is `--length`, `lo`/`hi` are the range, `segsize` is the segment size this
run was cut into (resume adopts it from the file), and `first` records whether
the run used `--first`. `done` is the completed-segment frontier, so progress
in absolute terms is `lo + done × segsize`. Lowering `done` by hand
re-searches from further back, which is a legitimate way to recover from a
truncated output file — the histogram will then over-count, but the chains
will be complete.

## Performance notes

Throughput depends strongly on how high you are searching, because sieving
itself slows down as the primes grow. Measured on Apple Silicon (14 threads
unless noted):

| Around   | gapchain_ps                 | gapsieve (l=16) |
| -------- | --------------------------- | --------------- |
| 10¹²     | ~33 billion/s (8 threads) |               |
| 10¹⁴     | ~16 billion/s             |               |
| 2.2×10¹⁷ | ~26 billion/s, 2.8 GB     | ~145 trillion/s, 17 MB |
| 8×10¹⁸   | ~9 billion/s, 5.3 GB      | ~145 trillion/s, 17 MB |

The 2.2×10¹⁷ figure depends on the adaptive segment sizing described above;
with the old fixed 2²⁴ segments the same machine managed only ~1.4 billion/s
there. Memory grows with √`end` because each thread's iterator holds the
sieving primes up to √`end`.

At the 10¹⁴ rate a 10¹⁵-wide window takes roughly 18 hours. Plan long runs
from a short measured sample near the range you actually care about rather
than from a figure taken lower down — and for the same reason, expect the ETA
to drift upward across a very wide range, since it extrapolates from the rate
observed so far.

Scaling with cores is close to linear. The only shared state is a mutex around
stdout, and it does not become a bottleneck even when chains are common: a run
printing 80,000 chains took the same wall time as one printing none over the
same range.

Memory is negligible — a window of `--length + 8` primes plus one
primesieve iterator per thread.
## Files

Every source file starts with a comment describing its role and design, and
every function has a comment block listing its inputs, outputs, side effects
and failure modes.

| File | |
| ---- | --- |
| `gapsieve.c` | The constellation sieve: the search itself, on the CPU, with checkpoints and output. Use this for real searches. |
| `gapsieve_gpu.m`, `gapsieve.metal` | The Mac GPU search (`--gpu`): the host side, which includes `gapsieve.c`, and the Metal kernels. |
| `gapsieve_metal.h` | Generated by `make` from `gapsieve.metal`: the kernels' source as a C array, so the binary stands alone. Don't edit it. |
| `gapsieve_cuda_host.c`, `gapsieve_cuda.cu`, `gapsieve_cuda.h` | The CUDA GPU search (`--gpu`, `make CUDA=1`): the host side, which includes `gapsieve.c`; the CUDA kernels; and the interface between them. |
| `gapchain_ps.c` | The enumeration search, built on primesieve; the independent cross-check. |
| `verify_chain.py` | An independent check of a chain, with decreasing gaps by default or increasing gaps with `inc`: every number from its head to its last member, by Miller-Rabin and by Baillie-PSW. `python3 verify_chain.py 134491669675212201371 17`, `python3 verify_chain.py 254345176718302423991 17 inc` |
| `tail_check.py` | The check of the last million starts below 2⁶⁴, for the a(16) > 2⁶⁴ bounds. Needs the `primesieve` command. |
| `Makefile` | `make` builds both binaries; `make clean` removes them. See [Building](#building). |
| `README.md` | This file: the problem, the technique, the results, and how to build and run the programs. |
| `README_SIEVE.md` | `gapsieve` in depth: the pipeline, correctness, the optimization history, the GPU versions, and measurements. |
| `SEARCH_LOG.md` | The full record of the searches: every range, machine, time, command and lesson. |
| `submission.md` | Every OEIS submission from these searches: the ones already approved, and ready-to-paste text for the rest, with the data and checks behind each. |
| `gapsieve`, `gapchain_ps` | The compiled binaries. |
| `*.ck`, `*.log`, `*.out` | Checkpoints, logs and output of this laptop's own runs during the searches. For example, `a16w80.*` is the run that found A016045's a(16). |
| `*.sh` | Helper scripts this laptop ran during the searches: queues that start one piece after another, and a watcher that stops a run at a split point. SEARCH_LOG.md describes them. |
