# A174862 search

[OEIS A174862](https://oeis.org/A174862): a(n) = the smallest prime p such that S(p), the sum of q² over all primes q ≤ p, is divisible by 10ⁿ.

The search ran 2026-10-12 to 2026-10-14 and extended the sequence from a(12) to a(15). It was stopped after a(15), with every prime below 3.326 × 10¹⁶ scanned.

| n | a(n) | S(a(n)) mod 10¹⁸ |
|---|---|---|
| 13 | 372023681252023 | 476700000000000000 |
| 14 | 372023681252023 | (same prime) |
| 15 | 31808252495639657 | 597000000000000000 |

a(16) > 3.326 × 10¹⁶. The OEIS edit draft, with the full verification notes, is in [submission.md](submission.md).

## Theory of operation

### The computation
Walk the primes in increasing order, keep the running sum S mod 10¹⁸, and record every prime whose S has at least 11 trailing decimal zeros (a "hit"). Then a(n) is the first hit with ≥ n zeros, provided every prime below it was scanned. Keeping S mod 10¹⁸ answers every n ≤ 18.

Heuristically, if S mod 10ⁿ behaves randomly, about 10ⁿ primes are needed. That puts a(15) near the 10¹⁵-th prime (about 4 × 10¹⁶) and a(16) near 4 × 10¹⁷. The observed hit counts matched this closely: below a(15) there were 8620 hits with v ≥ 11 against about 8600 expected.

### Making a sequential prefix sum parallel
A prefix sum is inherently sequential. The line is therefore cut into **ranges** of 5 × 10¹³, and the sum is chained across them:

S_k = S_BASE + Σ_{j<k} D_j,  where D_k is range k's own sum of p².

Each range needs two things:
- **its sum D_k**, which can be computed by anyone, anytime, out of order (a "P1" job);
- **a scan of its primes against S_k**, which needs all earlier D's (a "P2" job, or a single-pass "F" job that produces D_k too).

The coordinator keeps CPUs busy pre-computing D's far ahead and GPUs scanning at the frontier, where S_k is known.

### Scanners (same CLI, state file and output; driven by the coordinator)
- **CPU** ([a174862.cpp](a174862.cpp)): primesieve enumerates the primes. A block is processed as chunks of 10¹⁰ in two parallel passes: chunk sums, then a serial prefix over them, then a rescan testing every prefix. Sums are exact in 192 bits within a chunk. A 2-adic pre-filter keeps per-prime cost low: the low 18 bits of the accumulator are exact because 2¹⁸ divides 10¹⁸.
- **GPU, Metal** ([gpu/a174862_gpu.mm](gpu/a174862_gpu.mm) host, [gpu/sieve_v3.metal](gpu/sieve_v3.metal) kernels):
  - **Sieve.** A wheel-30 segmented sieve with 8 residue-class bit arrays. Small and medium primes are crossed off with threadgroup atomics in 32 KB blocks; large primes use device atomics.
  - **Single pass.** A parallel prefix scan over each round of about 10⁹ numbers makes one pass enough.
  - **Cheap arithmetic.** Per-thread sums use popcounts and small exact integers, so mod-10¹⁸ multiplications run only once per threadgroup and for rare candidates.
  - **Speed.** About 1.5–2 × 10¹¹ numbers/s on an M4 Max.
  - The kernel file's header has the detailed theory.
- **GPU, CUDA** ([cuda/a174862_cuda.cu](cuda/a174862_cuda.cu)): a port for the DGX Sparks (GB10). It is bit-exact against the CPU scanner, and it independently reproduced the a(15) range: all 22 hits and the exact range sum.
  - It was tuned on 2026-10-14 from 3.0 × 10¹⁰ to 2.05 × 10¹¹ numbers/s at 10¹⁵ (1.42 × 10¹¹ at 10¹⁶), on par with an M4 Max.
  - The main fixes were a barrier between the small- and medium-prime sieve phases, 64 KB blocks, 16-byte copies, and one class-ordered large-prime launch.
  - It was not used in the search itself, which had already finished.

### Coordinator and helpers
- [coord.py](coord.py): schedules P1/P2/F jobs on all workers over ssh, or through a pull agent. It chains the sums and cross-checks every range that was summed twice. A disagreement resets the range; a second one halts it. It persists state in coord_state.json, and supports graceful drain, per-worker pause, and injection of recovered sums. The docstring has the full design.
- [laptop_agent.py](laptop_agent.py): lets a machine the coordinator can't ssh into pull GPU jobs instead. It has a battery guard for the M4 Max laptop.
- [import_csums.py](import_csums.py): recovers the result of an orphaned P1 job from its chunk-sum file.
- [status.py](status.py): reports the contiguous scanned frontier and a(n).

### Independent verification
- [verify_lucy.cpp](verify_lucy.cpp) / [verify_lucy_par.cpp](verify_lucy_par.cpp) compute S(N) mod 10¹⁸ directly with a Lucy_Hedgehog-style recursion in O(N^¾). They never enumerate primes, so they are a fully independent check of the scanners' chained sums.
- [lucy_checkpoints.txt](lucy_checkpoints.txt) holds Lucy values at range boundaries: 10¹³, 3.176 × 10¹⁶ and 3.326 × 10¹⁶ (the end of the search). All three match the chained sums exactly. That proves every one of the 665 range sums, including the ones a GPU computed only once in a single pass. `status.py` re-checks them on every run.
- In addition, 539 ranges were summed twice (P1 vs P2) with no disagreement.
- Each new term was also confirmed by a CPU-only rescan of the stretch containing it. For a(13) that was the entire interval [2, p].
- See submission.md for the full verification record.

### Safeguards
- **Coordinator cross-checks:** a range-sum disagreement resets the range for a fresh double computation. A second disagreement halts the range, and nothing is scanned beyond it.
- **CPU pass-2 self-check:** pass 2 checks each chunk against its pass-1 or cached sum, so it also cross-checks GPU-made caches.
- **GPU overflow detection:** the GPU scanners fail loudly if the candidate queue overflows. This only happens with a small record_min.
- **Corrupt state files:** all scanners refuse a corrupt state file instead of restarting from 0.

### Limits
- **n ≤ 18:** S is kept mod 10¹⁸, so trailing zeros are counted up to 18.
- **GPU scanners:**
  - the scanned range must start above √stop and at or above 10⁹;
  - sieving primes are 32-bit, so stop must be below about 1.8 × 10¹⁹.
- **CPU scanner:** fine up to about 10¹⁹.
- **Lucy verifiers:** at N = 10¹⁸ they need about 16 GB (serial) or 32 GB (parallel).
- **Coordinator:** configured for [10¹³, 10¹⁷). a(16) is expected near 4 × 10¹⁷, so going further needs a larger STOP.

## Machines used

| Machine | Role |
|---|---|
| Mac Studio M2 Ultra (studio, `jeffsponauglejbs@10.1.10.6`) | coordinator host; CPU + GPU worker |
| MacBook Pro M5 Pro (`jbs@10.1.1.212`) | CPU + GPU worker |
| MacBook Pro M4 Max (this laptop) | coordinator at first; later GPU only, through the pull agent (charger limit) |
| DGX Spark atom1 / atom2 (`jbs@10.1.30.36/.37`) | final CPU rescan, Lucy checks and checkpoints; CUDA port tests |

The live state, logs and hit lists are on the studio in `~/A174862`: coord_state.json, coord.log, hits_all.txt, hits_initial.txt.

## Building

```bash
clang++ -O3 -mcpu=native -std=c++17 -I/opt/homebrew/include a174862.cpp -L/opt/homebrew/lib -lprimesieve -o a174862
```

```bash
cd gpu && clang++ -O2 -std=c++17 -fobjc-arc -I/opt/homebrew/include a174862_gpu.mm -L/opt/homebrew/lib -lprimesieve -framework Metal -framework Foundation -o a174862_gpu
```

```bash
nvcc -O3 -arch=native -std=c++17 -o a174862_gpu cuda/a174862_cuda.cu -lprimesieve
```

```bash
g++ -O3 -fopenmp -std=c++17 -o verify_lucy_par verify_lucy_par.cpp
```

The Metal binary loads `sieve_v3.metal` from its own directory at startup, so keep the two together. On the studio, add `-Wl,-rpath,/opt/homebrew/lib`. On the M5 Pro, use the static `ps/libprimesieve.a`.

## Running

Every scanner takes `<state_file> <stop> <chunk> <block> <threads> <record_min>`. Examples:

```bash
echo "0 0" > s.st && ./a174862 s.st 100000000 1000000 100000000 8 1
```

That prints every prime with v ≥ 1 below 10⁸, from which a(1)–a(7) can be read off.

```bash
echo "10000000000000 0" > s.st && CSUMS=cs.txt ./gpu/a174862_gpu s.st 10100000000000 10000000000 100000000000 0 0
```

That writes the chunk sums of [10¹³, 1.01 × 10¹³) to cs.txt.

To resume the distributed search, on the studio:

```bash
cd ~/A174862 && rm -f coord.drain && nohup python3 coord.py > coord.out 2>&1 &
```

To add this laptop's GPU as well:

```bash
nohup python3 laptop_agent.py > laptop_agent.out 2>&1 &
```

To stop gracefully, run `touch ~/A174862/coord.drain` on the studio.

To check progress:

```bash
ssh jeffsponauglejbs@10.1.10.6 'cd ~/A174862 && python3 status.py'
```
