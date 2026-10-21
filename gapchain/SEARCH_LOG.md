# gapchain search log

The detailed record of the searches behind the results in
[README.md](README.md): every range of every search, which machine searched
it, when, and with the exact command, in the order the work was done, along
with the lessons learned running a fleet of up to 13 machines. README.md
describes the problem, the technique and the results; this file is the
history.

Ranges are ranges of chain *starts*. Times are US Pacific, rates are in
trillions of numbers searched per second (T/s), and names like a16w19 or
d16w14 are the checkpoint names of the pieces (a16 for A016045's a(16)
search, d16 for A263049's). The watcher and queue scripts named here lived
on the machines that ran them; this laptop's are in this directory.

**Contents:** [The a(16) searches](#the-a16-searches), up to 2⁶⁴ ·
*Continuing above 2⁶⁴*, from 1.8×10¹⁹ to the finds ·
[Status when the searches ended](#status-when-the-searches-ended)

## The a(16) searches

Both next terms need chains of 17 primes. Neither search found one starting
anywhere below 2⁶⁴, so both a(16) terms are above 2⁶⁴ ≈ 1.8447×10¹⁹. Both
searches then continued above 2⁶⁴ (below), and by the evening of 2026-09-26
**A016045's a(16) was above 10²⁰ and A263049's above 6.6×10¹⁹**. At 00:49 the
next morning the laptop found A263049's a(16), at 134,491,669,675,212,201,371,
confirmed at 09:47 once every start below it had been searched (see
[README.md](README.md#solutions-found)). At 16:54 that day the laptop found
A016045's a(16), at 254,345,176,718,302,423,991, confirmed the same minute,
since every start below it had already been searched. [*Status when the
searches ended*](#status-when-the-searches-ended), below, has the final
bounds. The search up to 2⁶⁴ was done in pieces:

| Term | Chain starts searched | Machine | Time |
| ---- | --------------------- | ------- | ---- |
| A263049 a(16) | a(15) − 32 to 1.8×10¹⁹ | Mac Studio, 24 threads, ~205 T/s | 24h04m, finished 2026-09-24 13:55 |
| | 1.8×10¹⁹ to 1.844×10¹⁹ | Mac Studio | 36m |
| | 1.844×10¹⁹ to 2⁶⁴ − 273 | the 14-core Apple Silicon laptop | 44s, 2026-09-25 08:17 |
| | the last million below 2⁶⁴ | a separate Python check (below) | seconds |
| A016045 a(16) | a(15) to 1.35×10¹⁹ | the laptop, ~164 T/s | 26h16m, finished 2026-09-25 00:38 |
| | 1.35×10¹⁹ to 1.844×10¹⁹ | Mac Studio | 6h42m |
| | 1.844×10¹⁹ to 2⁶⁴ − 9,507 | the laptop | 43s, 2026-09-25 08:16 |
| | the last million below 2⁶⁴ | the Python check | seconds |

Running past its share, the laptop also re-searched Studio's A016045 part from
1.35×10¹⁹ to 1.732×10¹⁹, and found nothing there either.

The commands, in table order:

```bash
./gapsieve -l 17 -s 253253149671986921 -e 1.8e19 --first --gaps dec -c d16.ck -r --log d16.log
```

```bash
./gapsieve -l 17 -s 18000000000000000000 -e 1.844e19 --first --gaps dec -c d16b.ck -r --log d16.log
```

```bash
./gapsieve -l 17 -s 18440000000000000000 -e 18446744073709551343 --first --gaps dec -c d16top.ck -r --log d16top.log
```

```bash
./gapsieve -l 17 -s 1397398433200922807 -e 1.8e19 --first -c a16.ck -r --log a16.log
```

```bash
./gapsieve -l 17 -s 1.35e19 -e 1.844e19 --first -c a16hi.ck -r --log a16hi.log
```

```bash
./gapsieve -l 17 -s 18440000000000000000 -e 18446744073709542109 --first -c a16top.ck -r --log a16top.log
```

**Reaching 2⁶⁴.** `gapsieve` used to stop at 1.844×10¹⁹. For the last
stretch it was extended to search as high as 64-bit arithmetic allows, which
is where the two ends in the last commands above come from (they were given
as `-e max` to that 64-bit build). Every number it checked for a chain start
had to stay below 2⁶⁴, so it stopped 273 short for decreasing chains and
9,507 short for increasing ones, which it follows up to 80 primes past the 17
to report their full length. That build was checked in the last 10⁹ below 2⁶⁴ against a
brute force over primesieve's exact list of primes. All 311 chains of length
5 of both shapes and all 2,038 increasing chains of length 4 matched, and a
decreasing-only run matched right up to 2⁶⁴ − 21. Below the old ceiling it
gives exactly the same output as before.

The starts it cannot reach, whose chains would cross 2⁶⁴, were covered by a
short Python program, [`tail_check.py`](tail_check.py). It lists every prime
from 2⁶⁴ − 1,001,000 to 2⁶⁴ + 1,000 with a Miller–Rabin test that is
deterministic far past 2⁶⁴. It agrees with primesieve on all 22,495 of those
primes below 2⁶⁴, and it finds the known largest 64-bit prime, 2⁶⁴ − 59.
Among starts in the last million below 2⁶⁴, the longest increasing chain has 3
primes, and the longest start of the 17-prime decreasing pattern has 4. To
rerun it, which takes a few seconds and needs the `primesieve` command:

```bash
python3 tail_check.py
```

A search that covers a range without a hit shows that the term exceeds the
bound, not that it doesn't exist.

## Continuing above 2⁶⁴

`gapsieve` now works with 128-bit numbers, up to 3.3×10²⁴, so both searches
can continue. Numbers above 2⁶⁴ cost more to test: at `-l 17` the laptop
runs about 115 T/s there instead of 160 ([README_SIEVE.md](README_SIEVE.md)
has the details and the checks behind the 128-bit version). Starting each
search at 1.8446744×10¹⁹ overlaps the finished range by 7×10¹⁰, which costs
under a second:

```bash
./gapsieve -l 17 -s 1.8446744e19 -e 1e20 --first -c a16w.ck -r --log a16w.log
```

```bash
./gapsieve -l 17 -s 1.8446744e19 -e 1e20 --first --gaps dec -c d16w.ck -r --log d16w.log
```

For a rough idea of the odds, take the chain counts measured at 1.2×10¹⁹
(length 12 was the longest with any) and extend them to length 17. That puts
each a(16) below 10²⁰ with about a 25% chance, below 2×10²⁰ with 45%, below
5×10²⁰ with 75% and below 10²¹ with 90%. Treat those as good to within a
factor of 2–3 in range.

**Checking a new machine.** Every machine is checked before it joins. This
run lists all 234 chains of length 7 in a window above 2⁶⁴, and the digest of
its output must be `71fe408bdec8f5c6` (on Linux, use `sha256sum`):

```bash
./gapsieve -l 7 -g both -s 2e20 -e 200000000200000000000 -q | LC_ALL=C sort | shasum -a 256 | cut -c1-16
```

The A016045 search above 2⁶⁴ runs in pieces, one per machine. On
2026-09-26, once the Mac Studio searched on its GPU at about 1,280 T/s, the
pieces were rebalanced so that all of them finish together, at about 19:40
that evening instead of about 03:00 the next morning. They did: every start
below 10²⁰ had been searched by 19:39, with no chain found. A watcher on each of
mathb, matha and mathd (`split_a16w1.sh`, `split_a16w2.sh`, `split_a16w5.sh`)
stops its run at a split point, a segment boundary. The Studio searches the
rest of each piece after its own, in turn (`studio_queue.sh`).

| Range | Machine | Status |
| ----- | ------- | ------ |
| 1.8446744×10¹⁹ to 3.99614×10¹⁹ | the laptop for the first 1.18%, then mathb (2 × 24-core Xeon Platinum 8268, 96 threads, ~194 T/s) | started 2026-09-25 12:10 as 1.8446744×10¹⁹ to 4.5×10¹⁹; moved to mathb at 13:14. Its watcher stopped it there at 19:38, as planned |
| 4.5×10¹⁹ to 5.53934×10¹⁹ | matha (2 × 12-core Xeon Platinum 8158, 48 threads, ~101 T/s) | started 2026-09-25 15:05 as 4.5×10¹⁹ to 6.5×10¹⁹. Its watcher stopped it at 55,393,432,389,038,899,200 (8,175,065 segments) at 19:36, as planned; the first split was at 5.75×10¹⁹ |
| 5.75×10¹⁹ to 6.06276×10¹⁹ | mathd (~186 T/s) | started 2026-09-26 14:56 as 5.75×10¹⁹ to 6.5×10¹⁹, by `queue.sh` when mathd's first range finished. Its watcher stopped it at 60,627,646,902,545,285,120 (2,460,084 segments) at 19:39, as planned |
| 6.5×10¹⁹ to 8.45×10¹⁹ | Mac Studio (M2 Ultra) | started 2026-09-25 12:15 as 6.5×10¹⁹ to 10²⁰ on the CPU (~142 T/s); a watcher stops it once it passes 8.45×10¹⁹. Paused 2026-09-26 11:34 at 34.09% to test and tune the GPU search; resumed 15:17 on the GPU (`--gpu`, ~914 T/s) with a new watcher (`handoff2.sh`), and restarted 15:56 at 40.14% with the faster GPU build (~1,280 T/s). Passed 8.45×10¹⁹ at 17:08 |
| 8.45×10¹⁹ to 10²⁰ | mathd (2 × 24-core Xeon Platinum 8168, 96 threads) | started 2026-09-25 15:23; **finished 2026-09-26 14:55, no chain** |
| 3.99614×10¹⁹ to 4.5×10¹⁹ | Mac Studio (a16w6) | finished 2026-09-26, no chain |
| 5.53934×10¹⁹ to 5.75×10¹⁹ | Mac Studio (a16w7) | finished 2026-09-26, no chain |
| 6.06276×10¹⁹ to 6.5×10¹⁹ | Mac Studio (a16w8) | finished 2026-09-26 19:37, no chain |

```bash
./gapsieve -l 17 -s 1.8446744e19 -e 4.5e19 --first -c a16w1.ck -r --log a16w1.log
```

```bash
./gapsieve -l 17 -s 4.5e19 -e 6.5e19 --first -c a16w2.ck -r --log a16w2.log
```

```bash
./gapsieve -l 17 -s 5.75e19 -e 6.5e19 --first -c a16w5.ck -r --log a16w5.log
```

```bash
./gapsieve -l 17 -s 6.5e19 -e 1e20 --first -c a16w3.ck -r --log a16w3.log --gpu
```

```bash
./gapsieve -l 17 -s 8.45e19 -e 1e20 --first -c a16w4.ck -r --log a16w4.log
```

The Studio's queued pieces, run one after another:

```bash
./gapsieve -l 17 -s 39961410245763891200 -e 4.5e19 --first -c a16w6.ck -r --log a16w6.log --gpu
```

```bash
./gapsieve -l 17 -s 55393432389038899200 -e 5.75e19 --first -c a16w7.ck -r --log a16w7.log --gpu
```

```bash
./gapsieve -l 17 -s 60627646902545285120 -e 6.5e19 --first -c a16w8.ck -r --log a16w8.log --gpu
```

**Above 10²⁰.** When each machine's work to 10²⁰ ends, it starts a piece of
10²⁰ to 2×10²⁰ (`next_a16w1.sh`, `next_a16w2.sh`, `next_a16w5.sh` and
`next_studio.sh`). The pieces are sized to each machine's speed, so that all
should finish at about 11:00 on 2026-09-27. The fastest machine takes the
lowest range, so the proven bound rises fastest, and a chain found there is
confirmed soonest.

| Range | Machine | Status |
| ----- | ------- | ------ |
| 10²⁰ to 1.73×10²⁰ | Mac Studio, GPU (a16w9) | started 2026-09-26 19:37 |
| 1.73×10²⁰ to 1.84×10²⁰ | mathb (a16w10) | started 2026-09-26 19:38 |
| 1.84×10²⁰ to 1.945×10²⁰ | mathd (a16w11) | started 2026-09-26 19:39 |
| 1.945×10²⁰ to 2×10²⁰ | matha (a16w12) | started 2026-09-26 19:36 |

```bash
./gapsieve -l 17 -s 1e20 -e 1.73e20 --first -c a16w9.ck -r --log a16w9.log --gpu
```

```bash
./gapsieve -l 17 -s 1.73e20 -e 1.84e20 --first -c a16w10.ck -r --log a16w10.log
```

```bash
./gapsieve -l 17 -s 1.84e20 -e 1.945e20 --first -c a16w11.ck -r --log a16w11.log
```

```bash
./gapsieve -l 17 -s 1.945e20 -e 2e20 --first -c a16w12.ck -r --log a16w12.log
```

**2×10²⁰ to 3×10²⁰, with the whole fleet.** When A263049's machines were
freed on 2026-09-27, A016045 was re-planned around all eleven. First, the
Studio resumes its piece a16w9 after its help with A263049 (`studio_help.sh`),
and a watcher (`split_a16w9.sh`) stops it at 166,246,697,682,959,073,280
(52,107,046 segments). The laptop searches the rest of that piece (a16w17)
once the range below A263049's find is done (`laptop_queue3.sh`). Then 2×10²⁰
to 3×10²⁰ is divided among all eleven by speed and by when each is free, the
fastest at the bottom, all to finish at about 18:20 on 2026-09-27. (The
earlier four-machine plan for this range, with pieces a16w13 to a16w16,
never started.) The scripts are `next3_studio.sh`, `laptop_queue3.sh`,
`next3_m1max.sh`, `next3_a16w10.sh`, `next3_a16w11.sh`, `next3_a16w12.sh`, and
`switch_to_a16.sh` for the five machines that moved over at once.

| Range | Machine | Status |
| ----- | ------- | ------ |
| 1.66247×10²⁰ to 1.73×10²⁰ | the laptop, GPU (a16w17) | started 2026-09-27 09:46; finished 11:14, no chain |
| 2×10²⁰ to 2.329×10²⁰ | Mac Studio, GPU (a16w18) | started 2026-09-27 11:17, when a16w9 reached its split |
| 2.329×10²⁰ to 2.656×10²⁰ | the laptop, GPU (a16w19) | started 2026-09-27 11:14 |
| 2.656×10²⁰ to 2.791×10²⁰ | the M1 Max, GPU (a16w20) | started 2026-09-27 09:47 |
| 2.791×10²⁰ to 2.838×10²⁰ | mathb (a16w21) | queued, after a16w10 |
| 2.838×10²⁰ to 2.882×10²⁰ | mathd (a16w22) | queued, after a16w11 |
| 2.882×10²⁰ to 2.92×10²⁰ | mathc (a16w23) | started 2026-09-27 07:57 |
| 2.92×10²⁰ to 2.948×10²⁰ | matha (a16w24) | started 2026-09-27 10:46 |
| 2.948×10²⁰ to 2.969×10²⁰ | the M1 Pro (a16w25) | started 2026-09-27 07:57 |
| 2.969×10²⁰ to 2.981×10²⁰ | the WSL laptop (a16w26) | started 2026-09-27 07:57. Its power adapter came unplugged and it hibernated on battery, from about 10:55 to 11:20 and again from 12:05 to 12:48; the run carried on each time it woke |
| 2.981×10²⁰ to 2.9925×10²⁰ | math4 (a16w27) | started 2026-09-27 07:57 |
| 2.9925×10²⁰ to 3×10²⁰ | the Intel Mac (a16w28) | started 2026-09-27 07:59 |

```bash
nice -n 19 ./gapsieve -l 17 -s 166246697682959073280 -e 1.73e20 --first -c a16w17.ck -r --log a16w17.log --gpu
```

```bash
./gapsieve -l 17 -s 2e20 -e 2.329e20 --first -c a16w18.ck -r --log a16w18.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 2.329e20 -e 2.656e20 --first -c a16w19.ck -r --log a16w19.log --gpu
```

```bash
./gapsieve -l 17 -s 2.656e20 -e 2.791e20 --first -c a16w20.ck -r --log a16w20.log --gpu
```

```bash
./gapsieve -l 17 -s 2.791e20 -e 2.838e20 --first -c a16w21.ck -r --log a16w21.log
```

```bash
./gapsieve -l 17 -s 2.838e20 -e 2.882e20 --first -c a16w22.ck -r --log a16w22.log
```

```bash
./gapsieve -l 17 -s 2.882e20 -e 2.92e20 --first -c a16w23.ck -r --log a16w23.log
```

```bash
./gapsieve -l 17 -s 2.92e20 -e 2.948e20 --first -c a16w24.ck -r --log a16w24.log
```

```bash
nice -n 19 ./gapsieve -l 17 -s 2.948e20 -e 2.969e20 --first -c a16w25.ck -r --log a16w25.log -t 8
```

```bash
./gapsieve -l 17 -s 2.969e20 -e 2.981e20 --first -c a16w26.ck -r --log a16w26.log
```

```bash
./gapsieve -l 17 -s 2.981e20 -e 2.9925e20 --first -c a16w27.ck -r --log a16w27.log
```

```bash
./gapsieve -l 17 -s 2.9925e20 -e 3e20 --first -c a16w28.ck -r --log a16w28.log
```

**3×10²⁰ to 5×10²⁰, and 5×10²⁰ to 7×10²⁰, with thirteen machines.** On
2026-09-27 at 13:16 two DGX Sparks joined: atom1 and atom2, each with an
NVIDIA GB10 running the CUDA build (`make CUDA=1`; see
[README_SIEVE.md](README_SIEVE.md)) at about 1,400 T/s. So 3×10²⁰ to 5×10²⁰
(planned at 11:25 for eleven machines, to finish at 09:25 on 2026-09-28) was
re-planned for thirteen. The Sparks start at once, at the bottom, and the
other eleven start their pieces as their pieces of the range below finish,
between about 18:10 and 19:45. All should finish at about 00:45 on
2026-09-28. Each machine then goes straight on to a piece of 5×10²⁰ to
7×10²⁰, split by speed, all to finish at about 09:20. One script per machine
(`queue5_*.sh`) runs its pieces in turn. It starts nothing after a piece that
didn't finish cleanly or reported a candidate chain. On a Mac the whole queue
runs under `caffeinate`.

| Range | Machine | Status |
| ----- | ------- | ------ |
| 3×10²⁰ to 3.594×10²⁰ | atom1, DGX Spark, GPU (a16w40) | started 2026-09-27 13:16; **found an 18-prime chain at 307,223,174,679,659,356,577 at 14:39**, after 12.16% of the piece |
| 3.594×10²⁰ to 4.15×10²⁰ | atom2, DGX Spark, GPU (a16w41) | started 2026-09-27 13:16; stopped at 14:50, at 13.94%, above the find |
| 4.15×10²⁰ to 4.443×10²⁰ | Mac Studio, GPU (a16w42) | queued, after a16w18 |
| 4.443×10²⁰ to 4.733×10²⁰ | the laptop, GPU (a16w43) | queued, after a16w19 |
| 4.733×10²⁰ to 4.835×10²⁰ | the M1 Max, GPU (a16w44) | queued, after a16w20 |
| 4.835×10²⁰ to 4.88×10²⁰ | mathb (a16w45) | queued, after a16w21 |
| 4.88×10²⁰ to 4.922×10²⁰ | mathd (a16w46) | queued, after a16w22 |
| 4.922×10²⁰ to 4.947×10²⁰ | mathc (a16w47) | queued, after a16w23 |
| 4.947×10²⁰ to 4.97×10²⁰ | matha (a16w48) | queued, after a16w24 |
| 4.97×10²⁰ to 4.983×10²⁰ | the M1 Pro (a16w49) | queued, after a16w25 |
| 4.983×10²⁰ to 4.989×10²⁰ | the WSL laptop (a16w50) | queued, after a16w26 |
| 4.989×10²⁰ to 4.996×10²⁰ | math4 (a16w51) | queued, after a16w27 |
| 4.996×10²⁰ to 5×10²⁰ | the Intel Mac (a16w52) | queued, after a16w28 |

| Range | Machine | Status |
| ----- | ------- | ------ |
| 5×10²⁰ to 5.442×10²⁰ | atom1, DGX Spark, GPU (a16w53) | queued, after a16w40 |
| 5.442×10²⁰ to 5.856×10²⁰ | atom2, DGX Spark, GPU (a16w54) | queued, after a16w41 |
| 5.856×10²⁰ to 6.252×10²⁰ | Mac Studio, GPU (a16w55) | queued, after a16w42 |
| 6.252×10²⁰ to 6.643×10²⁰ | the laptop, GPU (a16w56) | queued, after a16w43 |
| 6.643×10²⁰ to 6.779×10²⁰ | the M1 Max, GPU (a16w57) | queued, after a16w44 |
| 6.779×10²⁰ to 6.839×10²⁰ | mathb (a16w58) | queued, after a16w45 |
| 6.839×10²⁰ to 6.895×10²⁰ | mathd (a16w59) | queued, after a16w46 |
| 6.895×10²⁰ to 6.927×10²⁰ | mathc (a16w60) | queued, after a16w47 |
| 6.927×10²⁰ to 6.958×10²⁰ | matha (a16w61) | queued, after a16w48 |
| 6.958×10²⁰ to 6.975×10²⁰ | the M1 Pro (a16w62) | queued, after a16w49 |
| 6.975×10²⁰ to 6.985×10²⁰ | the WSL laptop (a16w63) | queued, after a16w50 |
| 6.985×10²⁰ to 6.994×10²⁰ | math4 (a16w64) | queued, after a16w51 |
| 6.994×10²⁰ to 7×10²⁰ | the Intel Mac (a16w65) | queued, after a16w52 |

```bash
./gapsieve -l 17 -s 3e20 -e 3.594e20 --first -c a16w40.ck -r --log a16w40.log --gpu -t 0
```

```bash
./gapsieve -l 17 -s 5e20 -e 5.442e20 --first -c a16w53.ck -r --log a16w53.log --gpu -t 0
```

```bash
./gapsieve -l 17 -s 3.594e20 -e 4.15e20 --first -c a16w41.ck -r --log a16w41.log --gpu -t 0
```

```bash
./gapsieve -l 17 -s 5.442e20 -e 5.856e20 --first -c a16w54.ck -r --log a16w54.log --gpu -t 0
```

```bash
./gapsieve -l 17 -s 4.15e20 -e 4.443e20 --first -c a16w42.ck -r --log a16w42.log --gpu
```

```bash
./gapsieve -l 17 -s 5.856e20 -e 6.252e20 --first -c a16w55.ck -r --log a16w55.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 4.443e20 -e 4.733e20 --first -c a16w43.ck -r --log a16w43.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 6.252e20 -e 6.643e20 --first -c a16w56.ck -r --log a16w56.log --gpu
```

```bash
./gapsieve -l 17 -s 4.733e20 -e 4.835e20 --first -c a16w44.ck -r --log a16w44.log --gpu
```

```bash
./gapsieve -l 17 -s 6.643e20 -e 6.779e20 --first -c a16w57.ck -r --log a16w57.log --gpu
```

```bash
./gapsieve -l 17 -s 4.835e20 -e 4.88e20 --first -c a16w45.ck -r --log a16w45.log
```

```bash
./gapsieve -l 17 -s 6.779e20 -e 6.839e20 --first -c a16w58.ck -r --log a16w58.log
```

```bash
./gapsieve -l 17 -s 4.88e20 -e 4.922e20 --first -c a16w46.ck -r --log a16w46.log
```

```bash
./gapsieve -l 17 -s 6.839e20 -e 6.895e20 --first -c a16w59.ck -r --log a16w59.log
```

```bash
./gapsieve -l 17 -s 4.922e20 -e 4.947e20 --first -c a16w47.ck -r --log a16w47.log
```

```bash
./gapsieve -l 17 -s 6.895e20 -e 6.927e20 --first -c a16w60.ck -r --log a16w60.log
```

```bash
./gapsieve -l 17 -s 4.947e20 -e 4.97e20 --first -c a16w48.ck -r --log a16w48.log
```

```bash
./gapsieve -l 17 -s 6.927e20 -e 6.958e20 --first -c a16w61.ck -r --log a16w61.log
```

```bash
nice -n 19 ./gapsieve -l 17 -s 4.97e20 -e 4.983e20 --first -c a16w49.ck -r --log a16w49.log -t 8
```

```bash
nice -n 19 ./gapsieve -l 17 -s 6.958e20 -e 6.975e20 --first -c a16w62.ck -r --log a16w62.log -t 8
```

```bash
./gapsieve -l 17 -s 4.983e20 -e 4.989e20 --first -c a16w50.ck -r --log a16w50.log
```

```bash
./gapsieve -l 17 -s 6.975e20 -e 6.985e20 --first -c a16w63.ck -r --log a16w63.log
```

```bash
./gapsieve -l 17 -s 4.989e20 -e 4.996e20 --first -c a16w51.ck -r --log a16w51.log
```

```bash
./gapsieve -l 17 -s 6.985e20 -e 6.994e20 --first -c a16w64.ck -r --log a16w64.log
```

```bash
./gapsieve -l 17 -s 4.996e20 -e 5e20 --first -c a16w52.ck -r --log a16w52.log
```

```bash
./gapsieve -l 17 -s 6.994e20 -e 7e20 --first -c a16w65.ck -r --log a16w65.log
```

**After the find.** At 14:39 on 2026-09-27 atom1 found an 18-prime chain at
3.072×10²⁰ (see [*Solutions found*](README.md#solutions-found)). Nothing above it can change
a(16) or a(17), so at 14:50 every queued piece above it was stopped, along
with atom2's. The one range still open below the find, 2×10²⁰ to 3×10²⁰, was
then shared among all thirteen machines, to finish at about 16:50 instead of
19:45. A watcher on each of the eleven machines searching it
(`csplit_*.sh`) stops its run at a split point. The two Sparks search the
eleven tops above those points, one after another (`cqueue_atom1.sh`,
`cqueue_atom2.sh`), and stop at once if a top reports a chain, since that
one would be smaller.

| Range | Machine | Status |
| ----- | ------- | ------ |
| 225753294219027415040 to 232900000000000000000 | atom1, top of Studio's a16w18 (a16w66) | started 2026-09-27 14:52, one after another on its Spark |
| 258536912857616220160 to 265600000000000000000 | atom2, top of laptop's a16w19 (a16w67) | started 2026-09-27 14:52, one after another on its Spark |
| 276734927651240673280 to 279100000000000000000 | atom1, top of M1 Max's a16w20 (a16w68) | started 2026-09-27 14:52, one after another on its Spark |
| 282814879427290071040 to 283800000000000000000 | atom2, top of mathb's a16w21 (a16w69) | started 2026-09-27 14:52, one after another on its Spark |
| 287231052619728814080 to 288200000000000000000 | atom2, top of mathd's a16w22 (a16w70) | started 2026-09-27 14:52, one after another on its Spark |
| 291517862366314496000 to 292000000000000000000 | atom2, top of mathc's a16w23 (a16w71) | started 2026-09-27 14:52, one after another on its Spark |
| 294217455178150051840 to 294800000000000000000 | atom1, top of matha's a16w24 (a16w72) | started 2026-09-27 14:52, one after another on its Spark |
| 296597663014124257280 to 296900000000000000000 | atom1, top of M1 Pro's a16w25 (a16w73) | started 2026-09-27 14:52, one after another on its Spark |
| 297783853005522206720 to 298100000000000000000 | atom2, top of WSL's a16w26 (a16w74) | started 2026-09-27 14:52, one after another on its Spark |
| 299065474174207262720 to 299250000000000000000 | atom1, top of math4's a16w27 (a16w75) | started 2026-09-27 14:52, one after another on its Spark |
| 299882968349079306240 to 300000000000000000000 | atom2, top of Intel's a16w28 (a16w76) | started 2026-09-27 14:52, one after another on its Spark |

At 15:38 the laptop had to leave, so its run (a16w19) was stopped there,
searched to 252,971,263,259,530,362,880. The rest of its share, up to its split
point 258,536,912,857,616,220,160, was first divided among atom1, atom2 and
the Studio (a16w77, a16w78, a16w79), which moved the confirmation to about
17:15. The laptop came back at 16:36, before any of those three had started,
so they were never run. The same range was split four ways instead, sized so
that all four finish together at about 17:07. The laptop started its part at
once (`lrun_a16w80.sh`). The other three start theirs when their own
confirmation work ends (`lhelp2_*.sh`).

| Range | Machine | Starts |
| --- | --- | --- |
| 252971263259530362880 to 255239263259530362880 | laptop (a16w80) | 2026-09-27 16:36 |
| 255239263259530362880 to 256365263259530362880 | Studio (a16w81) | when a16w18 stops at its split, about 16:53 |
| 256365263259530362880 to 257486263259530362880 | atom2 (a16w82) | when its queue of tops ends, about 16:54 |
| 257486263259530362880 to 258536912857616220160 | atom1 (a16w83) | when its queue of tops ends, about 16:55 |

```bash
./gapsieve -l 17 -s 252971263259530362880 -e 255239263259530362880 --first -c a16w80.ck -r --log a16w80.log --gpu
```

```bash
./gapsieve -l 17 -s 255239263259530362880 -e 256365263259530362880 --first -c a16w81.ck -r --log a16w81.log --gpu
```

```bash
./gapsieve -l 17 -s 256365263259530362880 -e 257486263259530362880 --first -c a16w82.ck -r --log a16w82.log --gpu -t 0
```

```bash
./gapsieve -l 17 -s 257486263259530362880 -e 258536912857616220160 --first -c a16w83.ck -r --log a16w83.log --gpu -t 0
```

At 16:54 the laptop's part (a16w80) stopped at a 17-prime chain at
254,345,176,718,302,423,991, 60.58% of the way through. That is a(16); see
[*Solutions found*](README.md#solutions-found). a(17) still needs every start below its
candidate searched for 18-prime chains, so the laptop went on from just above
the find (a16w84, `lrun_a16w84.sh`), and the other three parts continue as
they were. They also run with `--first`, so if one stops at a 17-prime chain,
the rest of its part will be searched from just above that chain.

```bash
./gapsieve -l 17 -s 254345176718302423992 -e 255239263259530362880 --first -c a16w84.ck -r --log a16w84.log --gpu
```

None stopped early. All four finished between 17:06 and 17:08 with no chain,
which confirmed a(17).

The A263049 search above 2⁶⁴ started on one machine, with a first piece sized
to end when the A016045 machines free up. On 2026-09-26 the pieces were
rebalanced around the laptop's GPU in the same way, so that all of them finish
at about 18:50 that evening instead of about 04:40 the next morning. Every
start below 6.6×10¹⁹ had been searched by 18:59, with no chain found. Watchers
(`split_d16w1.sh`, `split_d16w2.sh`, `split_d16w5.sh`, `split_d16w6.sh`,
`split_d16w7.sh`) stop five of the runs at split points, and the laptop
searches the rest of each piece after its own (`laptop_queue.sh`).

| Range | Machine | Status |
| ----- | ------- | ------ |
| 1.8446744×10¹⁹ to 2.86376×10¹⁹ | mathc (2 × 12-core Xeon Platinum 8158, 48 threads, ~105 T/s) | started 2026-09-25 15:47 as 1.8446744×10¹⁹ to 3.1×10¹⁹. Its watcher stopped it there at 18:51, as planned |
| 3.1×10¹⁹ to 3.59575×10¹⁹ | a second MacBook (M1 Pro, 10 cores, ~58 T/s) | started 2026-09-25 19:03 as 3.1×10¹⁹ to 3.8×10¹⁹; restarted 21:31 at 7.59% with `nice -n 19` and 8 threads, after running flat out starved the Mac's own services and made it unusable. Its watcher stopped it there at 18:52, as planned |
| 3.8×10¹⁹ to 4.45×10¹⁹ | an M1 Max MacBook Pro (10 cores, 32-core GPU) | started 2026-09-25 20:11 on the CPU (~59 T/s); restarted 2026-09-26 16:23 at 66.41% on its GPU (`--gpu`, ~614 T/s); finished 17:23, no chain |
| 4.45×10¹⁹ to 5.75×10¹⁹ | the 14-core M4 Max laptop | started 2026-09-25 20:22 on the CPU (~118 T/s); paused 07:21 to 09:49 on 2026-09-26 while the laptop was in use, then resumed at 35.87% with `nice -n 19`. Paused 09:56 at 36.27% to develop the GPU search; resumed 15:17 on the GPU (`--gpu`, ~640 T/s), and restarted 15:56 at 47.08% with the faster GPU build (~1,280 T/s); finished 17:27, no chain |
| 5.75×10¹⁹ to 5.99374×10¹⁹ | math4 (2 × 4-core Xeon E5-2637 v3, 16 threads, ~31 T/s) | started 2026-09-25 20:45 as 5.75×10¹⁹ to 6.05×10¹⁹. Its watcher stopped it there at 18:51, as planned |
| 6.05×10¹⁹ to 6.30844×10¹⁹ | a Windows laptop under WSL2 (Core i7-1360P, 16 threads, ~32 T/s) | started 2026-09-25 21:08 as 6.05×10¹⁹ to 6.4×10¹⁹. Its watcher stopped it there at 18:59, as planned |
| 6.4×10¹⁹ to 6.55317×10¹⁹ | a 2016 Intel MacBook Pro (Core i7-6700HQ, 8 threads, ~20 T/s; binary cross-compiled for x86-64 macOS 12) | started 2026-09-25 21:17 as 6.4×10¹⁹ to 6.6×10¹⁹. Its watcher stopped it there at 18:50, as planned |
| 2.86376×10¹⁹ to 3.1×10¹⁹ | the laptop (d16w8) | finished 2026-09-26, no chain |
| 3.59575×10¹⁹ to 3.8×10¹⁹ | the laptop (d16w9) | finished 2026-09-26, no chain |
| 5.99374×10¹⁹ to 6.05×10¹⁹ | the laptop (d16w10) | finished 2026-09-26, no chain |
| 6.30844×10¹⁹ to 6.4×10¹⁹ | the laptop (d16w11) | finished 2026-09-26, no chain |
| 6.55317×10¹⁹ to 6.6×10¹⁹ | the laptop (d16w12) | finished 2026-09-26 18:49, no chain |

```bash
./gapsieve -l 17 -s 1.8446744e19 -e 3.1e19 --first --gaps dec -c d16w1.ck -r --log d16w1.log
```

```bash
nice -n 19 ./gapsieve -l 17 -s 3.1e19 -e 3.8e19 --first --gaps dec -c d16w2.ck -r --log d16w2.log -t 8
```

On a machine someone uses, or one running management and security software,
run gapsieve at the lowest priority and leave a couple of cores free, as on
the M1 Pro. At normal priority on every core it can starve the machine's own
services. On that Mac the backlog reached a load average of 350, the prompt
and SSH stopped responding, and it took about two minutes to drain once the
search stopped.

On 2026-09-27 the WSL laptop's power adapter came unplugged. It ran on its
battery until it hibernated, twice: from about 10:55 to 11:20, and from 12:05
to 12:48, until the adapter was reconnected. Its run was frozen in hibernation and
carried on when the laptop woke, losing only the time: a checkpoint was not
even needed. A laptop that searches overnight should be checked for mains
power, not just for its sleep settings.

On a Mac, keep it awake across a handoff. Each run holds off idle sleep with
`caffeinate -i`, but only while it runs. When the Intel Mac's watcher stopped
its run at 18:50:22, the next run's `caffeinate` started eight seconds later,
and by then the Mac, idle for hours, was already going to sleep. It slept for
an hour and a half. It woke briefly every 20 minutes or so for maintenance,
in a low-power state that limited its CPU to 40% speed, and so searched
almost nothing. Waking it (`caffeinate -u -t 2`) and holding a system-sleep
assertion for the life of the run (`caffeinate -s -w PID`) put it back to
full speed at 20:26. A chain of runs should hold one `caffeinate -s` across
all of them.

```bash
./gapsieve -l 17 -s 3.8e19 -e 4.45e19 --first --gaps dec -c d16w3.ck -r --log d16w3.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 4.45e19 -e 5.75e19 --first --gaps dec -c d16w4.ck -r --log d16w4.log --gpu
```

```bash
./gapsieve -l 17 -s 5.75e19 -e 6.05e19 --first --gaps dec -c d16w5.ck -r --log d16w5.log
```

```bash
./gapsieve -l 17 -s 6.05e19 -e 6.4e19 --first --gaps dec -c d16w6.ck -r --log d16w6.log
```

```bash
./gapsieve -l 17 -s 6.4e19 -e 6.6e19 --first --gaps dec -c d16w7.ck -r --log d16w7.log
```

The laptop's queued pieces, run one after another:

```bash
nice -n 19 ./gapsieve -l 17 -s 28637618584061050880 -e 3.1e19 --first --gaps dec -c d16w8.ck -r --log d16w8.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 35957542650153533440 -e 3.8e19 --first --gaps dec -c d16w9.ck -r --log d16w9.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 59937403886031994880 -e 6.05e19 --first --gaps dec -c d16w10.ck -r --log d16w10.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 63084449125441863680 -e 6.4e19 --first --gaps dec -c d16w11.ck -r --log d16w11.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 65531703868629975040 -e 6.6e19 --first --gaps dec -c d16w12.ck -r --log d16w12.log --gpu
```

**Above 6.6×10¹⁹.** As each machine's current work ends, it starts a piece of
6.6×10¹⁹ to 2×10²⁰ (`next_m1max.sh`, `next_laptop.sh` and `next_d16w1.sh`,
`next_d16w2.sh`, `next_d16w5.sh`, `next_d16w6.sh`, `next_d16w7.sh`). The
pieces are sized to each machine's speed and start time, so that all should
finish around noon on 2026-09-27. The M1 Max frees up first, so it takes the
lowest range. Once warm, though, the M1 Max ran at about 438 T/s instead of
614, and the Intel Mac lost 90 minutes asleep, which would have left their
pieces finishing hours after the rest. So that evening the laptop took on the
top of both, after its own piece (`laptop_queue2.sh`), and all three should
finish together at about 13:40 on 2026-09-27.

| Range | Machine | Status |
| ----- | ------- | ------ |
| 6.6×10¹⁹ to 9.81916×10¹⁹ | the M1 Max, GPU (d16w13) | started 2026-09-26 17:23 as 6.6×10¹⁹ to 1.07×10²⁰; about 438 T/s once warm, down from 614 as the MacBook heats up (2 CPU threads instead of 8 gave 428, so it went back to 8). Its watcher (`split2_d16w13.sh`) stopped it at 98,191,564,376,758,026,240, until the find; then (`split3_d16w13.sh`) at 92,036,734,533,827,297,280 (20,479,471 segments), so that the range below the find is finished sooner. Stopped there 09:47 on 2026-09-27, no chain: **a(16) confirmed** |
| 1.07×10²⁰ to 1.85×10²⁰ | the laptop, GPU (d16w14) | started 2026-09-26 18:49; **found a 17-prime chain at 134,491,669,675,212,201,371 at 00:49 on 2026-09-27**, after 35.25% of the piece |
| 1.85×10²⁰ to 1.914×10²⁰ | mathc (d16w15) | started 2026-09-26 18:51; stopped 2026-09-27 07:57 at 76.03%, above the find; mathc moved to A016045 |
| 1.914×10²⁰ to 1.949×10²⁰ | the M1 Pro (d16w16) | started 2026-09-26 18:52; stopped 2026-09-27 07:57 at 76.43%, above the find; the M1 Pro moved to A016045 |
| 1.949×10²⁰ to 1.9685×10²⁰ | the WSL laptop (d16w17) | started 2026-09-26 19:00; stopped 2026-09-27 07:57 at 78.81%, above the find; the WSL laptop moved to A016045 |
| 1.9685×10²⁰ to 1.9875×10²⁰ | math4 (d16w18) | started 2026-09-26 18:51; stopped 2026-09-27 07:57 at 75.21%, above the find; math4 moved to A016045 |
| 1.9875×10²⁰ to 1.99943×10²⁰ | the Intel Mac (d16w19) | started 2026-09-26 18:50 as 1.9875×10²⁰ to 2×10²⁰, but the Mac fell asleep seconds later (below) and ran only in brief maintenance wakes until 20:26. Stopped 2026-09-27 07:59 at 66.42%, above the find; the Intel Mac moved to A016045 |
| 9.20367×10¹⁹ to 9.81916×10¹⁹ | the Studio, GPU (d16w29) | started 2026-09-27 07:54, pausing the Studio's A016045 piece, to finish the range below the find sooner; finished 09:13, no chain |
| 9.81916×10¹⁹ to 1.07×10²⁰ | the laptop, GPU (d16w20) | started 2026-09-27 07:50. Its queue had stopped at the find, as designed, and was restarted by hand. Finished 09:46, no chain |
| 1.99943×10²⁰ to 2×10²⁰ | the laptop (d16w21) | not run: above the find |

```bash
./gapsieve -l 17 -s 6.6e19 -e 1.07e20 --first --gaps dec -c d16w13.ck -r --log d16w13.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 1.07e20 -e 1.85e20 --first --gaps dec -c d16w14.ck -r --log d16w14.log --gpu
```

```bash
./gapsieve -l 17 -s 1.85e20 -e 1.914e20 --first --gaps dec -c d16w15.ck -r --log d16w15.log
```

```bash
nice -n 19 ./gapsieve -l 17 -s 1.914e20 -e 1.949e20 --first --gaps dec -c d16w16.ck -r --log d16w16.log -t 8
```

```bash
./gapsieve -l 17 -s 1.949e20 -e 1.9685e20 --first --gaps dec -c d16w17.ck -r --log d16w17.log
```

```bash
./gapsieve -l 17 -s 1.9685e20 -e 1.9875e20 --first --gaps dec -c d16w18.ck -r --log d16w18.log
```

```bash
./gapsieve -l 17 -s 1.9875e20 -e 2e20 --first --gaps dec -c d16w19.ck -r --log d16w19.log
```

The laptop's queued pieces after d16w14:

```bash
nice -n 19 ./gapsieve -l 17 -s 98191564376758026240 -e 1.07e20 --first --gaps dec -c d16w20.ck -r --log d16w20.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 199943325641973104640 -e 2e20 --first --gaps dec -c d16w21.ck -r --log d16w21.log --gpu
```

**After the find.** A263049's search was to go on to 3×10²⁰, but at
00:49 on 2026-09-27 the laptop found a chain at 1.345×10²⁰, and nothing above
it can change a(16). So at 07:50 the search narrowed to the one range still
open below the find, 6.6×10¹⁹ to 1.07×10²⁰. Studio joined in (d16w29), and the
M1 Max's split moved down to 9.20367×10¹⁹, so that all of it should be
searched by about 09:50. It was, at 09:47, with no other chain: a(16) is
confirmed. The five machines searching above the find (mathc,
the M1 Pro, the WSL laptop, math4 and the Intel Mac) moved to A016045 at
07:57, with `switch_to_a16.sh`. The laptop and the M1 Max follow once the
range below the find is done.

The queue design caught the find as intended. The laptop's queue
(`laptop_queue2.sh`) started nothing after d16w14 reported a candidate. That
left the next piece down, d16w20, unstarted until it was restarted by hand
seven hours later. So a queue should stop only the work above a find, not
the work below it.

```bash
./gapsieve -l 17 -s 92036734533827297280 -e 98191564376758026240 --first --gaps dec -c d16w29.ck -r --log d16w29.log --gpu
```

```bash
nice -n 19 ./gapsieve -l 17 -s 98191564376758026240 -e 1.07e20 --first --gaps dec -c d16w20.ck -r --log d16w20.log --gpu
```

A Mac without Apple's command-line tools can still run gapsieve: build it on
another Mac for that one's architecture and macOS version, copy the binary
over, and check it with the fingerprint command. For a 2016 Intel MacBook Pro
on macOS 12:

```bash
cc -O3 -arch x86_64 -march=skylake -mmacosx-version-min=12.0 -pthread -o gapsieve gapsieve.c
```

## Status when the searches ended

As of 2026-09-28 08:55 PDT. [README.md](README.md#search-status) has the
current status.

**A263049**: done. **a(16) = 134,491,669,675,212,201,371**, confirmed at
09:47 on 2026-09-27.

**A016045**: done through a(17). **a(16) = 254,345,176,718,302,423,991**,
found by the laptop and confirmed at 16:54 on 2026-09-27. **a(17) =
307,223,174,679,659,356,577**, found by atom1 at 14:39 and confirmed at 17:08,
once every start below it had been searched. The next term, a(18), needs a
chain of 19 primes. No search for it is running.

**OEIS**: both entries now include all five new terms: A016045 through a(17)
(revision 43) and A263049 through a(16) (revision 50). See
[*In the OEIS*](README.md#in-the-oeis).

**The fleet.** The WSL laptop and the Intel Mac were taken out of the fleet at
17:15 on 2026-09-27, after their last pieces had finished. Future searches use
the other eleven machines.
