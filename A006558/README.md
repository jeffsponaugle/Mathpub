# A006558(11): the first run of 11 consecutive integers with the same number of divisors

**Result: a(11) = 17707503256664346.** The eleven integers 17707503256664346 through
17707503256664356 each have exactly 24 divisors, and no run of 11 or more consecutive
integers with equal divisor counts starts earlier.

This was established on Oct 12 2026 by an exhaustive search of every possible starting
point in [a(10), 17707503256664346], about 1.5×10¹⁶ of them, on two Macs using CPU and GPU
(Metal) code. The whole search was done twice, and the two passes agree on every block.

OEIS updates for A006558, A019273 and A115158 were submitted the same day and are awaiting
review. The suggested texts and a review of the submitted drafts are in
[submissions.md](submissions.md).

---

## 1. The problem

[A006558](https://oeis.org/A006558)(n) is the start of the first run of n consecutive
integers that all have the same number of divisors d(·).

| n | a(n) | found by |
|---|---|---|
| 1–7 | 1, 2, 33, 242, 11605, 28374, 171893 | early computations (see Guy, *Unsolved Problems* B18; in 2002 McCranie noted that the value 40311 given there and by Wells is incorrect) |
| 8 | 1043710445721 | Jud McCranie, 2002 |
| 9 | 2197379769820 | Wasserman (conjectured), McCranie (confirmed), 2006 |
| 10 | 2642166652554075 | Jud McCranie, 2018 |
| **11** | **17707503256664346** | **this project, 2026** (equal to Wasserman's 2008 upper bound) |
| 12 | ≤ 3842083249515874843 | upper bound, van der Sanden 2022 |

Before this work only the upper bound a(11) ≤ 17707503256664346 was known. To prove it is
the value, every starting point from a(10) up to the bound has to be ruled out. Starts
below a(10) can be skipped: any run of 11 contains a run of 10 starting at the same place,
so a(11) ≥ a(10).

Checking 1.5×10¹⁶ starting points by computing d(n) for every integer is far too slow:
factoring numbers near 10¹⁶ costs microseconds each, so that would take decades on one machine.

---

## 2. The technique

### 2.1 The key observation

Any 8 or more consecutive integers include some m ≡ 4 (mod 8). For that m the exponent of
2 is exactly 2, so d(m) = 3·d(m/4), and the shared divisor count D of the run is a multiple
of 3. This is the comment "a(n) is divisible by 3 for n > 7" in
[A115158](https://oeis.org/A115158).

Since d(n) = ∏(eᵢ + 1) over the prime factorization n = ∏ pᵢ^eᵢ, 3 divides d(n) exactly when
some exponent eᵢ ≡ 2 (mod 3). Call such numbers *3-good*. Then:

> every member of a run of K ≥ 8 consecutive integers with equal divisor counts is 3-good.

Only about 27% of integers are 3-good, and they almost never form 11 in a row. A run of 11
needs each of its 11 members covered by a square of a different prime (apart from 2 and 3),
which happens for only about 3×10⁻¹¹ of starting points.

### 2.2 The algorithm

1. **Sieve.** Bit-sieve a superset of the 3-good numbers. Bit n is set if any of these holds:

   | prime | condition | exactness |
   |---|---|---|
   | p = 2, 3 | v_p(n) ≡ 2 (mod 3) | exact |
   | p = 5, 7 | v_p(n) = 2 or v_p(n) ≥ 5 | superset |
   | p ≥ 11 | p² divides n | superset |

   Every 3-good number is marked, so the filter can never miss a run. The supersets only add
   about 0.5% spurious marks.
2. **Detect.** Find every window of K consecutive set bits (a *candidate*). This uses
   run-length doubling on 64-bit (CPU) or 32-bit (GPU) words: runs of 2, 4 and 8 are
   computed with funnel shifts, and K = 8 + 4x + 2y + z is assembled from them. That costs
   about 10 operations per word.
3. **Verify.** Compute d() of each candidate's members by trial division to 4100, then
   deterministic Miller-Rabin and Pollard-Brent rho in Montgomery arithmetic. Most
   candidates fail at the first or second member. Real runs are reported with their full
   length and D.

The search ran with K = 8, which costs the same as K = 11 because sieving dominates. That
way it also produced a complete census of every run of length 8 or more in the range, for
every divisor count.

### 2.3 Making the sieve fast

Every condition is a residue class n ≡ r (mod m), handled according to its size:

| class | CPU (`a006558.c`) | GPU (`gpu/`) |
|---|---|---|
| exact classes for p = 2, 3, 5, 7 | periodic word tables ORed in per word | same tables (32-bit words) |
| p² for 11 ≤ p ≤ 127 | stepped per 2²¹-integer segment | all 256 threads of a tile share the marks |
| p² for 127 < p ≤ 2039 | stepped per segment | one thread per class, inside the tile |
| p² for 2039 < p ≤ 32768 | stepped per segment | `markA` appends hits to per-tile buckets |
| p² for p > 32768, up to √hi ≈ 1.33×10⁸ (7.5 M primes) | hits generated once per 2³⁶ unit and bucket-sorted by segment | `markA`, as above |
| higher powers (2ᵉ, 3ᵉ, 5⁵, 7⁵) | direct or per-unit, by modulus | in-tile or `markA`, by modulus |

The GPU keeps each 2¹⁷-integer tile's bitmap (16 KB) in on-chip threadgroup memory.
Profiling showed that an earlier version, which scattered the large-prime marks straight into
a 512 MB DRAM bitmap, spent 60% of its time on that traffic. Replacing it with small
per-tile hit lists doubled throughput.

Work is split into units of 2³⁶ integers, numbered the same way by both programs:
`base0 = LO & ~(2³⁶ − 1)`. A unit is the granule of scheduling, checkpointing and sharing.
Each worker appends finished unit numbers to its own *done* file, and skips units listed in
its own or other workers' done files.

### 2.4 Running it on several machines

Four workers ran at once: the CPU and GPU of an M4 Max (local) and of an M5 Pro (remote).
Each pair of workers that shares a region starts at opposite ends and works toward the
other, so at most the blocks in flight when they meet get done twice. A sync loop copied
the done files between the Macs every 10 seconds. Copies are atomic (temp file plus `mv`),
and readers accept only complete, newline-terminated lines, so a half-copied file can never
make a worker skip the wrong block.

### 2.5 How the result was verified

| check | result |
|---|---|
| divisor counts vs PARI/GP: 90,576 numbers (random near 10¹⁶; p², p³, p⁴, p²q, p²q², pq, pqr) | 0 mismatches |
| CPU sieve bits vs the mark set computed by factorization: 52 M bits near 1.77×10¹⁶ with many segment and unit boundaries, plus a 2³⁶ unit boundary and the region near a(10) | 0 mismatches |
| GPU sieve bits vs factorization: first and last 64 tiles of a chunk (16.8 M bits, including the lookahead into the next chunk) | 0 mismatches |
| soundness: every n with 3 \| d(n) is marked | never failed |
| run detection vs a naive scan, K = 8..15, random dense bitmaps | identical |
| re-finding known terms from scratch on CPU and GPU: a(8) (25,688 candidates on both), a(9) (7,900 on both), the a(10) run, the 11-run at 17707503256664346 | all found, counts identical |
| CPU vs GPU candidate counts on every test range | identical |
| PARI/GP re-check of all 16,828 reported maximal runs (every member has d = D; both neighbours differ) | 0 failures |
| pass 2: all 219,231 units searched again, 74.7% on the other machine | identical 16,828 runs |

---

## 3. Results

### 3.1 a(11)

```
17707503256664345 = 5 * 3541500651332869                    d = 4
17707503256664346 = 2 * 3^2 * 8231651 * 119508247          d = 24   <- a(11)
17707503256664347 = 7 * 19^2 * 53269 * 131545969           d = 24
17707503256664348 = 2^2 * 433 * 22639 * 451598201          d = 24
17707503256664349 = 3 * 47^2 * 6803 * 392771429            d = 24
17707503256664350 = 2 * 5^2 * 67 * 5285821867661           d = 24
17707503256664351 = 13^2 * 199 * 686891 * 766531           d = 24
17707503256664352 = 2^5 * 3 * 184453158923587              d = 24
17707503256664353 = 11^2 * 193 * 282683 * 2682347          d = 24
17707503256664354 = 2 * 7^2 * 2053 * 88012084141           d = 24
17707503256664355 = 3^2 * 5 * 17 * 23147063080607          d = 24
17707503256664356 = 2^2 * 48733 * 69011 * 1316303          d = 24
17707503256664357 = 29 * 41 * 14892769770113               d = 8
```

Each member has a prime squared, or 2⁵, as the key observation requires. Consequences for
related sequences:
- A019273(11) = 17707503256664356, the end of the run.
- A115158(11) = 24, the divisor count.

### 3.2 Census of runs of length ≥ 8 starting in [a(10), a(11)]

Both passes found exactly these maximal runs:

| length | D = 12 | D = 24 | D = 48 | total |
|---|---|---|---|---|
| 8 | 73 | 15,082 | 914 | 16,069 |
| 9 | 0 | 713 | 29 | 742 |
| 10 | 0 | 16 | 0 | 16 |
| 11 | 0 | 1 | 0 | 1 |

No other divisor count occurs. The 16 runs of exactly 10 consecutive integers all have 24
divisors. No 10-run starts below a(10), so this list is complete below 1.77×10¹⁶:

```
2642166652554075   3385071180586843   4149124463955223   4536750226229148
6319788046138143   6826324348146972   7080343080186075   7830729393301017
9835159051323483   9921078873237724  10651023828594522  11697692471578524
12407565429275420  14425799994304281  15907956438291420  16760500631017819
```

These numbers are not yet in the OEIS. With a(11) and a(11) + 1 they would form a new
sequence, "numbers k such that k through k+9 all have the same number of divisors". The
existing family stops at runs of 7 ([A049053](https://oeis.org/A049053)); a draft is in
submissions.md, section 5.

For [A292580](https://oeis.org/A292580), the first run of exactly k integers with 2n
divisors, the census confirms T(12,11) = 17707503256664346. It also shows that every
T(n, k) with k ≥ 10 is above 1.77×10¹⁶, except T(12,10) = a(10) and T(12,11).

### 3.3 Timeline (Oct 12 2026, Pacific time)

| time | event |
|---|---|
| 08:44 | pass 1 starts on the M4 Max CPU |
| 09:04 | M4 Max GPU joins (top-down) after validation |
| 09:24 | M5 Pro CPU and GPU join; work split at unit 85,301 |
| 09:41 | M5 drops off the network (see incident) |
| 10:08 | M5 rebooted and restarted in light mode |
| 11:14 | pass 1 complete: a(11) = 17707503256664346 |
| 11:15 | pass 2 starts, machines swapped |
| 12:55 | pass 2 complete, identical results |

**Incident: the M5 dropped off the network.** At 18 CPU threads plus the GPU at full duty,
the M5 Pro stopped answering on the network, not even ARP. It kept computing until it was
rebooted.

Its files were checked before any of that work was used:
- The result lines matched the independently written stdout copies exactly.
- The done logs ended within 2 (GPU) and 16 (CPU) blocks of the last result line.

As a margin, the last 200 completions of each worker were recomputed anyway. The pre-reboot
files are kept in `runs/a11/m5_prereboot/`.

After the reboot the M5 ran in "light mode" (8 threads, GPU at about a third), later at 16
threads with a full GPU without problems.

### 3.4 Throughput

| machine | device | integers / s |
|---|---|---|
| M4 Max (10P + 4E cores) | CPU, 14 threads | 2.4×10¹¹ alone; 1.3–2.4×10¹¹ alongside the GPU |
| M4 Max | 32-core GPU | 1.0–1.3×10¹² |
| M5 Pro (6 + 12 cores) | CPU, 16–18 threads | 2.3–3.4×10¹¹ |
| M5 Pro | 20-core GPU | 9.2×10¹¹ (3.1×10¹¹ in light mode) |
| all four | | about 2.5×10¹² |

Pass 1 took about 2.5 hours and pass 2 about 1.7 hours. The CPU alone would have needed
about 17 hours per pass.

---

## 4. Reproducing

Build (macOS on Apple Silicon; the GPU program compiles `gpu/sieve.metal` at run time and
expects it next to the binary):

```bash
clang -O3 -mcpu=native -Wall -Wextra -o a006558 a006558.c -lpthread -lm
```

```bash
cd gpu && clang -O3 -mcpu=native -fobjc-arc -framework Foundation -framework Metal a006558_gpu.m -o a006558_gpu
```

Validation, each a few seconds to a few minutes:

```bash
./a006558 testdetect && ./a006558 test 17707503256000000 && ./gpu/a006558_gpu test 17707503256664346
```

```bash
A006558_CHECK=1 ./a006558 11 17707503220000000 17707503270000000 14 23
```

```bash
./a006558 8 1 1100000000000 14 34 && ./gpu/a006558_gpu 8 1 1100000000000
```

Both of the last two must print `RUN start=1043710445721 len=8 D=24` and `cands=25688`.

A full search on one machine needs fresh done and run files, with the CPU working upward
and the GPU downward until they meet. Re-run the same two commands to resume:

```bash
./a006558 8 2642166652554075 17707503256664347 14 36 done_cpu.txt runs_cpu.txt done_gpu.txt
```

```bash
./gpu/a006558_gpu 8 2642166652554075 17707503256664347 36 done_gpu.txt runs_gpu.txt done_cpu.txt desc
```

The `run_*.sh` scripts are the exact launch commands used in this project. They encode the
two-Mac split ranges and write to `runs/a11/` or `runs/a11_pass2/`, which are already
complete, so running them again does nothing.

Results and checks:

```bash
python3 summarize.py && python3 verify_runs.py && python3 compare_passes.py
```

- `summarize.py`: coverage of the four pass-1 done files, the census, and runs of length ≥ 10.
- `verify_runs.py`: re-checks every reported run with PARI/GP.
- `compare_passes.py`: pass-2 coverage and a block-by-block comparison of the run lists.

### Command-line reference

```
a006558      K lo hi [threads] [unitbits] [donefile] [outfile] [extdone,...|-] [ufrom:uto|-]
a006558_gpu  K lo hi [unitbits] [donefile] [outfile] [extdone,...|-] [asc|desc] [ufrom:uto|-]
```

Output is one line per reported window start: `RUN start=S len=L D=D`, with
`(extends left)` appended when S − 1 also has D divisors.

Environment variables:

| variable | effect |
|---|---|
| `A6_EXT_INTERVAL` | seconds between re-reads of other workers' done files |
| `A006558_CHECK=1` | CPU: compare every sieve bit with factorization (slow) |
| `A6_NB` | GPU: chunks per command buffer |
| `A6_GPU_DUTY` | GPU: fraction of time busy, to keep a shared machine responsive |
| `A6_PROF=1` | GPU: per-kernel timing |

Every function in the four sources carries a comment block covering inputs, outputs,
method, preconditions and failure modes.

---

## 5. Files

| file | purpose |
|---|---|
| `a006558.c` | CPU search: sieve, run detection, factorization, threads, checkpoints, self-tests |
| `numdiv.h` | divisor-count library used by the GPU host |
| `gpu/a006558_gpu.m` | GPU host: tables, Metal setup, batch pipeline, verification, checkpoints, bit-exact test |
| `gpu/sieve.metal` | GPU kernels `initA`, `markA`, `tileB`, `clearC`, `dumpB` |
| `run_a11*.sh`, `run_p2_*.sh` | worker launch scripts for pass 1 and pass 2 (ranges, directions, done-file lists) |
| `sync_remote.sh`, `sync_p2.sh`, `sync_p2b.py` | done-file exchange with the second Mac |
| `pass2_assign.py` | pass-2 assignment: each unit goes to the other machine than in pass 1 |
| `watch_a11.py`, `watch_p2.py` | watchers that exit (and so notify) on completion or trouble |
| `summarize.py`, `verify_runs.py`, `compare_passes.py` | coverage, census, PARI re-check, pass comparison |
| `submissions.md` | OEIS texts, and the status and review of the submitted drafts |
| `runs/a11/` | pass-1 logs: `done*.txt` (finished units), `runs*.txt` (RUN lines), `progress*.log`; `src/` holds the exact sources the runs used |
| `runs/a11_pass2/` | pass-2 logs, plus `exclude_*.txt` (the swapped assignment) |

The comments added afterwards did not change any code. With comments removed, the sources
are identical to the versions the searches ran:
- `a006558.c`, `numdiv.h` and `sieve.metal` match the copies in `runs/a11/src/`.
- `gpu/a006558_gpu.m` matches `runs/a11/src/a006558_gpu_light.m`, the version the M5 used
  from 10:08 on.
- The local GPU used `runs/a11/src/a006558_gpu.m` in both passes. It differs only in lacking
  the `A6_NB` and `A6_GPU_DUTY` throttle options, whose defaults reproduce its behavior.

The commented CPU and GPU host programs also compile to the same machine code as before.

---

## 6. Limitations and failure modes

**Limits:**
- Inputs must be below 2⁶² (Montgomery arithmetic), and √hi below 2³² (32-bit prime
  tables). That is fine up to about 10¹⁸ and beyond.
- K must be 8–15. The filter needs K ≥ 8; the detection code handles up to 15.

**CPU program:**
- Its trial-division table must contain every prime below 4100. `main()` guarantees that
  unless the sieved range ends below about 1.7×10⁷. A tiny test there could miscount
  divisors.
- A donefile or outfile argument of `-` creates a file literally named `-`. Only the extdone
  and range arguments treat `-` as none.

**GPU program:**
- It aborts, before recording the unit, on: a GPU error, a tile-bucket overflow (never
  observed; about 8 hits per bucket against a capacity of 64), or a candidate-buffer
  overflow.
- It does not check for a missing Metal device.
- Fixed limits: 1024 tile classes and 64 cooperative classes. Current use is 314 and 28.

**Operational:**
- Progress lines and ETAs are per worker and ignore other workers' progress.
- On a laptop, 18 CPU threads plus the full GPU made the M5 drop off the network; 16 threads
  was fine.
- On the M4 Max, this tool's shell already runs at nice 5. Adding `nice -n 10` made macOS
  treat the CPU worker as background work and starve it, so launch local CPU workers without
  extra nice.

---

## 7. Possible next steps

- **a(12)** (bound 3.84×10¹⁸) is about 250 times the work: roughly 18 days of both Macs at the
  current speed. The GPU code would first need the very large prime squares bucketed by
  super-chunk, since 96 M classes would otherwise be scanned for every chunk.
- **Complete run-of-8 and run-of-9 lists below 1.77×10¹⁶.** Searching [a(8), a(10)] adds
  2.6×10¹⁵ starting points, about 20 minutes on both Macs. Together with the existing census
  this would support new OEIS sequences "k through k+7" and "k through k+8".

---

## References

- OEIS: [A006558](https://oeis.org/A006558), [A019273](https://oeis.org/A019273),
  [A115158](https://oeis.org/A115158), [A292580](https://oeis.org/A292580) (with
  Hugo van der Sanden's a-file of known values and bounds), [A119479](https://oeis.org/A119479),
  [A049053](https://oeis.org/A049053).
- V. A. Letsko, *Some new results on consecutive equidivisible integers*,
  [arXiv:1510.07081](https://arxiv.org/abs/1510.07081), 2015.
- V.-T. Spătaru, *Runs of consecutive integers having the same number of divisors*,
  [arXiv:2301.04464](https://arxiv.org/abs/2301.04464), 2023.
- R. K. Guy, *Unsolved Problems in Number Theory*, section B18.
