# A055553 — counting Carmichael numbers below 10^n

Goal: extend [OEIS A055553](https://oeis.org/A055553) (number of Carmichael numbers
below 10^n) past the last known term a(24) = 308279939 (Shallue & Webster, 2025–26),
i.e. compute **a(25)**.

## Result

**a(25) = 774716397** — there are 774,716,397 Carmichael numbers below 10^25.

| prime factors | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| below 10^25 | 2835289 | 838642 | 5322963 | 34464465 | 126040433 | 234824215 | 226570060 | 112558606 | 27933830 | 3186530 | 139763 | 1599 | 2 |

Run: 11 Nov 2026 05:19 UTC to 16 Nov 2026 09:38 UTC (124.3 h) on two DGX Sparks and one machine with
two RTX A5500, 3974 blocks. Evidence, all in `results/`:

* `tally25.txt`, `tally25.err` — the independent verifier re-proved all 774,716,397 numbers (complete
  factorisation + Korselt): 0 failures, 0 duplicates. `compare25.txt`: the rows for 10^3 … 10^24 of the
  same table equal the published counts, including the split by number of prime factors.
* `check24final.log` — the numbers below 10^24 found by the run are *exactly* the 308,279,939 numbers of
  the published Shallue–Webster table (set comparison, not just the count).
* `coordinator_status.json` — 132 of 132 blocks recomputed on a second machine gave identical results.
* `subcounts25.txt` — the counts per 10^23 fall off smoothly through the last decade (no dip towards
  10^25); the two numbers with 15 prime factors start with 6553130926752006031481761 = A006931(15).

What is **not** covered by any external reference: completeness between 10^24 and 10^25 (466,436,458
numbers). It rests on the same run reproducing everything below 10^24 exactly and on the audits; an
independent recomputation is the proper confirmation before the value is submitted to the OEIS.
The numbers themselves are on mathx in `~/carm25/prod/run25/state/results/` (13 GB, 3974 files; sha256 of
their concatenation in name order: `14bb56fd768dc68a5ddf999c5b795d79168ba74bc785647a25f7a2073e5d9392`).

Everything here was written from scratch for this project. The search is exhaustive and
every number that is reported is *proven* Carmichael (complete factorisation + Korselt's
criterion); the GPU is only used as a filter that never discards a Carmichael number.

## Layout

| path | what |
| --- | --- |
| `src/carm.c` | the engine (tree search, CPU kernels, unit mode, sampling mode) |
| `src/kernels.h` | inner kernels, same source for CPU and CUDA |
| `src/gpu_backend.cu` | CUDA backend: one service thread per GPU |
| `ref/carm_ref.c` | slow, plain reference implementation of the same algorithm |
| `tools/tally.c` | independent verifier: re-proves every result from scratch, tabulates |
| `tools/coord.py`, `tools/worker.py` | coordinator / worker loop for a multi-machine run |
| `tools/unitcheck.c` | early completeness check of a partial run against a complete list for a smaller bound |
| `tools/throughput.py` | per-machine throughput from the engine logs (to compare configurations) |
| `tools/subcounts.c` | C(k·10^(e-1)/sub) from the result blocks: how the numbers are spread inside the top decade |
| `results/` | final table, verification logs and checks of the 10^25 run |
| `model/costmodel4.c` | Monte-Carlo cost model (validated against the engine's counters) |
| `gpu/*.cu` | early stand-alone kernel benchmarks |

## Algorithm in one page

A Carmichael number n = p1 < p2 < ... < pd (d >= 3) is built from its smallest primes.
A *node* is a preproduct P = p1...pk with L = lambda(P) and A = floor((B-1)/P).
Every Carmichael n = P·R < B has **R ≡ P⁻¹ (mod L), R ≤ A** — an arithmetic progression
with N ≈ A/L terms. Let Kq = number of primes in (pk, √A].

* √A ≤ pk: R must be a single prime r, and then r−1 | P−1 (divisor search).
* N ≤ c·Kq (few candidates): **scan** the progression — base-2 Fermat test mod R as a
  filter (GPU), survivors are factored and checked with Korselt (CPU).
* otherwise **expand**: for every prime q in (pk, √A] decide whether the child P·q has
  any candidate at all. This "q-loop" is the bulk of the work (GPU):
  * *narrow* primes (q > A/L): the only candidate is b = rs/q mod L, obtained for 16
    primes at a time by Montgomery batch inversion; test b·q ≤ A, then q−1 | P·b−1.
  * *wide* primes (q < A/L): a = P⁻¹ mod (q−1) via batch inversion of q−1 modulo P,
    then the short list a, a+(q−1), ... is tested against the condition mod L
    (or the linear congruence is solved when the list is long).
* tiny P (P < X0 ≈ B/2^64): children q ≤ ∛A by plain 128-bit CRT, and the two-prime
  completions by the classical D–Δ method (Pinch; Shallue–Webster).

The cross-over c and the kernel split only affect speed, never the result.

## Validation

* `carm_ref` (reference) and `carm` agree with the published table for 10^9 … 10^16
  under several different strategy mixes (forcing the D–Δ path, different c, …).
* `carm -check` runs the reference kernel next to the fast kernels on every frame and
  aborts on any difference; passed on CPU up to 10^15, on GPU (A5500 and GB10) at 10^16,
  and on sampled real 10^25 jobs.
* Full GPU runs reproduce a(n) **and the split by number of prime factors** for
  n = 16, 17, 18, 19, 20.
* Unit mode + coordinator + `tally -verify` reproduce a(16) with every number
  independently re-proven.

## Building

```
cd src && make carm                      # CPU only (any platform)
make carm_gpu                            # Linux + CUDA
make carm_gpu NVFLAGS="-O3 -arch=sm_86"  # mathx (driver older than the toolkit's PTX)
cc -O2 -o ../tools/tally ../tools/tally.c -lpthread
```

## Running

Single machine, direct:

```
./carm -e 15 -t 12                # CPU
./carm_gpu -e 19 -t 64 -gpu       # GPU(s)
./carm -e 14 -t 12 -check         # self-check against the reference kernel
```

Distributed (this is how a 10^25 run would be done):

```
./carm -e 25 -genunits units25.bin -nunits 300000         # once; copy the file to every machine
python3 tools/coord.py --units units25.bin --dir state25 --port 8025 --nblocks 3000   # on one machine
python3 tools/worker.py --coord http://HOST:8025 --exe ./carm_gpu --units units25.bin -e 25 -t 64 --gpu   # on each machine
curl -s http://HOST:8025/status                           # progress
tools/tally -verify -t 64 state25/results/block_*.bin     # final table + independent proof
```

Workers and the coordinator can be stopped and restarted at any time; an unfinished block
is handed out again after its time-to-live. Create a file named `STOP` in a worker's
directory to make it exit after the current block.

## Runbook for the 10^25 run

State lives on **mathx** (10.1.30.41) in `~/carm25/prod/run25/`: `state/journal.txt` (one line per finished
block), `state/results/block_*.bin` (the numbers found), `coord.log`. Each machine has
`~/carm25/prod/run25/worker.log` and `work/engine.log`.

```
# progress (fraction of estimated work, numbers found so far, per-host totals)
ssh jbs@10.1.30.41 'curl -s http://127.0.0.1:8025/status'

# pause one machine after its current block / stop it immediately
ssh jbs@HOST 'touch ~/carm25/prod/run25/STOP'
ssh jbs@HOST 'touch ~/carm25/prod/run25/STOP; pkill -x carm_gpu'

# resume a machine (mathx uses 127.0.0.1 and 64 threads, the Sparks 10.1.30.41 and 40)
ssh jbs@HOST 'cd ~/carm25/prod && tools/start_worker.sh run25 http://10.1.30.41:8025 25 40'

# mathx runs TWO workers that share its two GPUs: the second one fills the GPU time the first leaves idle
# (block start-up, CPU-bound stretches, sequential tails); measured +18% blocks/h on mathx.  It uses
# work2/, worker2.log, and stops on STOP (whole machine) or STOP2 (only the second worker).
# The Sparks have too little memory for a second engine process.
ssh jbs@10.1.30.41 'cd ~/carm25/prod && tools/start_worker.sh run25 http://127.0.0.1:8025 25 64 && TAG=2 tools/start_worker.sh run25 http://127.0.0.1:8025 25 64'

# restart the coordinator after a reboot of mathx (it replays the journal)
ssh jbs@10.1.30.41 'cd ~/carm25/prod && tools/start_coord.sh run25 4000'

# completeness check at any time (about 2 minutes): every Carmichael number below 10^21 (complete list
# from the 10^21 rehearsal) is mapped to the unit that has to find it; the finished blocks must contain
# exactly those numbers.  Must end with "PARTIAL RUN: OK so far" (or "COMPLETE RUN: OK").
ssh jbs@10.1.30.41 'cd ~/carm25/prod/run25 && nice ../tools/unitcheck -units units.bin -blocks state/blocks.json -results state/results -e 21 -t 8 ~/carm25/r21/state/results/block_*.bin'

# the same check against the published table of all 308,279,939 Carmichael numbers below 10^24
# (Shallue & Webster, https://blue.butler.edu/~jewebste/new_table.txt, 18.4 GB text "n p1 ... pk";
# only if that file has been downloaded to ~/carm25/ref24/)
ssh jbs@10.1.30.41 'cd ~/carm25/prod/run25 && nice ../tools/unitcheck -units units.bin -blocks state/blocks.json -results state/results -e 24 -t 8 -reftxt ~/carm25/ref24/new_table.txt'

# throughput of a machine per hour, in nominal GPU-seconds per wall second (mathx: add work2/engine.log)
ssh jbs@HOST 'cd ~/carm25/prod/run25 && python3 ../tools/throughput.py work/engine.log'

# when every block is done: final table, independent proof of every number, comparison with the literature
ssh jbs@10.1.30.41 'cd ~/carm25/prod/run25 && ../tools/tally -verify -dups -t 60 state/results/block_*.bin > tally25.txt && python3 ../tools/compare.py tally25.txt'
```

Nothing is lost by stopping: a block that was in progress is handed out again (after 24 h, or at once
if the coordinator is restarted). The rows for 10^3 ... 10^24 of the final table must reproduce the
published values (`tools/known_A055553.txt`); the row for 10^25 is the new term.
