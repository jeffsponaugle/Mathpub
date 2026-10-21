# a287994 — searching Pi for OEIS A287994 and A290977

## The problem

[OEIS A287994](https://oeis.org/A287994) is **"Position of the first time an
n-digit number appears twice in a row after the decimal point of Pi"**, and
its companion [OEIS A290977](https://oeis.org/A290977) is **"First n-digit
number to appear twice in a row in the decimal expansion of Pi."** Both name
the same event: the first place where a block of n digits is immediately
repeated. A287994(n) is where that doubled block starts and A290977(n) is the
block itself, so one search answers both sequences.

    π = 3.14159265358979323846264(33)83279...

The 24th and 25th digits after the decimal point are both 3, so
A287994(1) = 24 and A290977(1) = 3. For n = 3 the first doubled block is
`209209`, starting at digit 326, so A287994(3) = 326 and A290977(3) = 209.

The positions are not monotonic. a(3) = 326 comes *before* a(2) = 413: as
the OEIS entries note, both `209209` (digit 326) and `305305` (digit 365)
appear before any 2-digit block is doubled.

Conventions used throughout (they match the OEIS entries):

- **Positions** are 1-based, counting the first digit after the decimal
  point as position 1. The leading `3` is never part of a block.
- **Leading zeros.** Strictly, a block such as `012012` is not an "n-digit
  number" doubled. The published programs do not exclude such blocks,
  though. The Mathematica and PARI programs compare the digits directly,
  and the Python program's test `s[0] != 0` compares a character with the
  integer 0, so it is always true. For n ≤ 9 (checked with this tool) the
  first doubled block has no leading zero, so the two readings agree. The
  tool tracks both and reports any n where they would differ.

**Why it takes so much computing.** For random digits, a given position
starts a doubled n-digit block with probability 10^−n, so a(n) is typically
about 1.1 × 10^n. Each new term needs ten times more digits than the last:
a(12) sits 1.7 × 10^12 digits in, and a(13) lies beyond the first 10^13.
To prove a position is the *first* occurrence, every earlier start must be
checked, so each new term means a complete, exact pass over a digit file of
10^13 bytes (10 TB) or more.

## The technique

### A run of n matches

Write d₁ d₂ d₃ … for the digits after the decimal point and fix n. A doubled
block starts at p exactly when d_i = d_{i+n} for each of the n positions
i = p, …, p+n−1. Call position i a *match* when d_i = d_{i+n}. Then
A287994(n) is the start of the first run of n consecutive matches.

This reformulation explains both the algorithm and the statistics. If the
digits are random (uniform and independent), the differences
d_{i+n} − d_i (mod 10) are themselves independent and uniform, so each
position is a match with probability 1/10, independently of all the others.
Finding a(n) is then the classic problem of waiting for n successes in a row
when each trial succeeds with probability 1/10. That gives:

- **Expected position:** E[a(n)] = (10^(n+1) − 10)/9 − n + 1 ≈ 1.11 × 10^n.
- **Spread:** roughly exponential, P(a(n) > x) ≈ e^(−0.9·x/10^n). An
  individual term can easily land at 0.3× or 2× its expected position.

The digits of π fit this model closely. The number of doubled blocks in the
first 10^9 digits matches the random-digit expectation of 10^(9−n):

| n | doubled n-blocks in the first 10^9 digits | expected |
|--:|--:|--:|
| 1 | 100,005,467 | 100,000,000 |
| 2 | 9,997,550 | 10,000,000 |
| 3 | 1,000,847 | 1,000,000 |
| 4 | 100,200 | 100,000 |
| 5 | 9,826 | 10,000 |
| 6 | 962 | 1,000 |
| 7 | 120 | 100 |
| 8 | 8 | 10 |
| 9 | 0 | 1 |

### Skip-on-mismatch scanning

The straightforward test compares the pairs from the left at every start
and stops at the first mismatch. Nine compares in ten fail, so that costs
about 1.11 compares per start, or 1.11 compares per digit for each length.
`a287994` instead checks a window from its right end: i = p+n−1, then
p+n−2, and so on. If the first mismatch it meets is at i, every start from
i−n+1 to i would need that same pair to match, so none of them can work,
and the scan jumps straight to i+1. A window check still costs about 1.11
compares, but now moves the scan about n − 0.11 positions. That is
**10/(9n−1) compares per digit**, about n times fewer: 0.11 per digit for
n = 10. Measured on 10^9 digits of π:

| n | compares per digit, measured | 10/(9n−1) |
|--:|--:|--:|
| 3 | 0.38456 | 0.38462 |
| 6 | 0.18868 | 0.18868 |
| 10 | 0.11236 | 0.11236 |
| 12 | 0.09347 | 0.09346 |

(For n = 1 and 2 the runs are too short for the approximation; n = 1 costs
exactly one compare per digit.)

After a match the scan steps forward by one position rather than jumping,
because the very next start can match too. This only matters while it is
still looking for a leading-zero-free block.

### Many lengths in one pass

The start positions are cut into chunks of 8,388,608. A worker takes a
chunk and scans it once for each length still open. The chunk is read from
disk once and rescanned from memory for the other lengths, so searching more
lengths costs CPU time but no extra I/O. A chunk skips any length whose best
candidate already lies before it, and a length drops out entirely once
confirmed. A run with `-l 1-12` reports a(1)–a(8) within seconds and spends
the rest of the pass on the lengths still open.

### Threads without losing exactness

An atomic counter hands chunks to the worker threads in increasing order.
Each worker records the first doubled block it finds in its chunk, and a
shared table keeps the minimum per length. The **frontier** is the start of
the first chunk not yet finished: every start before it has been checked for
every open length. A candidate is declared final, then printed and written to
the output file, only once it lies below the frontier. Results are therefore
exact no matter how the threads are scheduled, and each is reported the
moment it is proven rather than at the end of the run. Ctrl-C stops at the
next chunk boundary. Everything already reported stays exact, and the
program says how far the frontier got.

### Streaming a 10 TB file

- The pi file is **memory-mapped read-only**. Its size comes from `fstat`,
  and before the search starts only three small pieces are read: a 4-byte
  header, a few KB at the end (to trim a trailing newline), and the first
  64 MiB (to classify the file).
- A **pure-digit file** (y-cruncher or MIT text: `3.` followed by digits) is
  searched in place, with no copy. Each worker checks that every byte its
  chunk reads is a digit before comparing. A stray non-digit stops the run
  with its exact position; results already reported remain valid.
- The file is therefore read from disk **exactly once**, during the timed
  search, and the status line and ETA are live from the first second.
- Pages behind the frontier are handed back with `madvise(MADV_DONTNEED)` in
  256 MiB batches. On Linux that keeps the process's resident size bounded.
  On macOS the call is only a hint: measured, the resident size does not
  change, and the pages stay until the kernel reclaims them. They are clean
  file pages, so reclaiming them never needs swap. Either way a file far
  larger than RAM works; it only has to fit in the virtual address space.
- A file with junk in its first 64 MiB (line breaks, spaces) is **compacted
  into RAM** instead, one byte per digit (only as many digits as `-n`
  allows). That works only when the copy fits in RAM.

### Leading zeros

Every length is tracked under both readings: the first doubled block of any
kind, and the first whose block does not start with `0`. When they differ,
the result is a `LEADING ZERO` report giving both positions plus the term the
published convention would use, and the length stays open until a
leading-zero-free block is also confirmed.

### Verification

- `make test` reproduces a(1)–a(8) of both sequences (positions and values)
  on the first 2 × 10^8 digits of a 10^9-digit file.
- a(9) was found on a 10^10-digit file (2026-08-30). A single-threaded rerun
  gave the same result, and the raw bytes at that file offset read
  `...0016120594 669926997 669926997 5965270717...`.
- A line-wrapped copy of the digits (`fold -w 60`) gives identical results
  through the compaction path. A non-digit planted 8 × 10^7 digits in is
  reported at its exact position.
- The cost model and throughput figures in this README were measured on
  10^9 digits of π.

## The solutions found

Known terms (OEIS revisions A287994 #68 and A290977 #82, both
Sep 2, 2026):

|  n | A287994(n): position | A290977(n): number | a(n) / expected | first found |
|---:|---:|---:|---:|---|
|  1 | 24 | 3 | 2.40 | Bobby Jacobs, 2017 |
|  2 | 413 | 59 | 3.79 | Bobby Jacobs, 2017 |
|  3 | 326 | 209 | 0.29 | Bobby Jacobs, 2017 |
|  4 | 8,239 | 9314 | 0.74 | Bobby Jacobs, 2017 |
|  5 | 107,472 | 64015 | 0.97 | Bobby Jacobs, 2017 |
|  6 | 1,632,152 | 886287 | 1.47 | Robert G. Wilson v, 2017 |
|  7 | 9,719,518 | 7348278 | 0.87 | Bobby Jacobs, 2017 |
|  8 | 106,235,025 | 85105027 | 0.96 | Michael S. Branicky, 2022 |
|  9 | 1,267,602,413 | 669926997 | 1.14 | **Jeff Sponaugle, 2026 (this tool)** |
| 10 | 11,732,857,329 | 6024801436 | 1.06 | **Jeff Sponaugle, 2026 (this tool)** |
| 11 | 82,401,465,264 | 73533771380 | 0.74 | **Jeff Sponaugle, 2026 (this tool)** |
| 12 | 1,701,747,216,801 | 405287536357 | 1.53 | **Jeff Sponaugle, 2026 (this tool)** |

"First found" follows the A290977 edit history; A287994 was created in
September 2017 with a(1)–a(7) already known. "a(n) / expected" divides by
the random-digit expectation E[a(n)] above.

- **a(9)–a(12) were added to both entries by Jeff Sponaugle** (A290977 on
  Aug 31, A287994 on Sep 1, 2026), found with this tool: a(9) on a
  10^10-digit file, a(10)–a(12) on a 10^13-digit file.
- **a(13) lies beyond the first 10^13 digits.** The 10^13-digit run ruled
  it out, and both entries now carry a comment saying so (Jeff Sponaugle,
  Aug 31 / Sep 1, 2026). Under the random-digit model this outcome had a
  prior probability of e^−0.9 ≈ 41%.
- Every term from a(4) to a(12) lies within 0.74–1.53 times its expected
  position: π has been a well-behaved random source for this problem.
- a(1)–a(8) can be re-verified locally with `make test`. a(9)–a(12) need the
  10^10- and 10^13-digit files.

## What could be found next

Under the model, the search beyond 10^13 digits for a(13) starts fresh (the
exponential has no memory), so the chance of finding it within N digits is
1 − e^(−0.9·(N − 10^13)/10^13):

| digits searched | a(13) | a(14) | a(15) |
|---|--:|--:|--:|
| 10^13 | ruled out | 8.6% | 0.9% |
| 2 × 10^13 | 59% | 16% | 1.8% |
| 3 × 10^13 | 83% | 24% | 2.7% |
| 5 × 10^13 | 97% | 36% | 4.4% |
| 10^14 | 99.97% | 59% | 8.6% |
| 3 × 10^14 | ≈ 100% | 93% | 24% |

The a(14) and a(15) columns give the chance that the term lies within the
first N digits at all.

- **a(13)** is a near-certain find in 10^14 digits and better than even odds
  in 2 × 10^13. **a(14)** is better than even in 10^14 digits. **a(15)**
  probably lies beyond every pi computation to date (the largest published
  is about 3 × 10^14 digits, as of 2025).
- Extra lengths are nearly free (about 0.1 compares per digit each, and no
  extra I/O), so any future run should include every open length:
  `-l 13-16`.
- `a287994` reads text files only. A 10^14-digit run needs either the digits
  as text (100 TB) or a reader for y-cruncher `.ycd` files, the format
  Google's 100-trillion-digit computation is distributed in. The newer
  `pi_common.h` in the A197123 tools has one (`pistream`).
- Every run starts at digit 1; there is no start-offset option. Searching
  only past 10^13 for a(13) would skip 10% of a 10^14-digit pass.
- The pass is limited by read speed, not computation: 10^14 digits of text
  at 1 GB/s is about 28 hours. A `.ycd` file packs 19 digits into 8 bytes,
  so the same digits are 42 TB.

## Building

    make                               # builds ./a287994
    make test                          # checks a(1)..a(8) against ../pidata/pi-1b.txt
    make test PI1B=/path/to/pi-1b.txt  # ... or against a 10^9-digit file elsewhere

Needs a C11 compiler with pthreads and `__uint128_t` (clang or gcc) on
64-bit macOS or Linux. The flags are `-O3 -march=native`, so a binary built
on one CPU family may not run on another; rebuild on each machine.

## Usage

    ./a287994 -p <pifile> -l <n | lo-hi> [-n COUNT] [-t N] [-o FILE] [-P SECS] [-C COUNT]

| option | meaning |
|---|---|
| `-p FILE` | pi text file: `3.` followed by digits (`3141...` and `1415...` are accepted too). Non-digits in the first 64 MiB cause the file to be compacted into RAM; a non-digit after that is a fatal error. |
| `-l SPEC` | block length n, or an inclusive range: `-l 9` or `-l 1-12` (1 ≤ n ≤ 64) |
| `-n COUNT` | digits to search: `500M`, `10B`, `1T`, `1e12`, or `all` (default). Suffixes are 1000-based; `B` means billion. |
| `-t N` | worker threads (default: one per online CPU) |
| `-o FILE` | append a header, each confirmed result, and a closing `# done` line to FILE |
| `-P SECS` | status-line interval (default 0.5; at least 30 when stderr is not a terminal) |
| `-C COUNT` | chunk size in start positions (default 8,388,608) |
| `-h` | help |

Examples:

    ./a287994 -p pi-1b.txt -l 1-8                       # all terms inside 10^9 digits
    ./a287994 -p pi-10b.txt -l 9-12 -o results.txt      # the run that found a(9)
    ./a287994 -p pi-10t.txt -l 10-16 -o results_10t.txt -P 30

## Output

**stdout** gets one line per length the moment its answer is proven, then a
summary table (example from the 10^9-digit file):

    n=7   A287994(7) = 9719518  A290977(7) = 7348278   ("73482787348278" at position 9,719,518)
    n=8   A287994(8) = 106235025  A290977(8) = 85105027   ("8510502785105027" at position 106,235,025)
    n=9   no repeat found in first 1,000,000,000 digits

    Summary (positions are 1-based after the decimal point):
      n    A287994 (position)    A290977 (value)
      7    9719518               7348278
      8    106235025             85105027
      9    -                     not found in 1,000,000,000 digits

If the first doubled block for some n starts with `0`, that length's line
reads `first repeat "0..." at position P has a LEADING ZERO;`, gives the
first leading-zero-free repeat (or says there is none), and adds a second
line with the term the published convention would use. In the summary, such
a block is flagged `[leading zero!]`.

**stderr** gets a start-up line, a status line that redraws in place, and a
final statistics line (example from a single-thread run, `-t 1`, with
successive redraws of the status line shown one per line):

    a287994: scanning 1,000,000,000 digits of pi from '../pidata/pi-1b.txt' for n=9..12, 1 thread, 8,388,608-digit chunks
     50.3%  503,316,480 / 1,000,000,000 digits  1,559,984,378/s  ETA 0:00  searching n=9,10,11,12
     98.1%  981,467,136 / 1,000,000,000 digits  1,511,467,883/s  ETA 0:00  searching n=9,10,11,12
    scanned 1,000,000,000 digits in 0.8s (1,320,463,218 digits/s), peak RSS 955 MB

The status line shows the confirmed frontier, which trails the work in
flight by about one chunk per thread. The ETA is the time to reach the end
of the file at the average rate so far. The run finishes earlier if every
length is resolved first, so the ETA is an upper bound.

**`-o FILE`** gets the same result lines (each flushed at once, so an
interrupted run keeps every confirmed result) between a header and a footer:

    # a287994 -p ../pidata/pi-1b.txt -l 7-9 -n 1000000000 -t 14
    n=7   A287994(7) = 9719518  A290977(7) = 7348278   ("73482787348278" at position 9,719,518)
    ...
    # done: scanned 1000000000 digits in 0.1s

### Exit codes

| code | meaning |
|---:|---|
| 0 | the run finished, whether or not repeats were found |
| 1 | usage error (bad or missing option) |
| 2 | fatal error: unreadable file, non-digit byte, out of memory, ... (message on stderr) |
| 130 | interrupted by Ctrl-C (SIGINT) or SIGTERM |

### Interrupting

The first Ctrl-C stops the workers at the next chunk boundary. Every length
already reported is exact. Lengths still open are listed as `UNCONFIRMED`.
The candidate shown for an open length is a genuine doubled block, so it
bounds a(n) from above, but an earlier one may sit in the unfinished part.
The `-o` file still gets its `# done` footer, so for an interrupted run, rely
on stderr and the exit code (130). A second Ctrl-C exits immediately with no
summary.

## Performance

Measured on an Apple M4 Max (10 performance + 4 efficiency cores), reading
10^9 digits from the page cache:

- **14 threads**, n = 9–12 (no hits in 10^9 digits, so a full pass):
  about **9.6 G digits/s**.
- **1 thread** on a performance core: about 2.3 G digits/s for one length
  and 1.3 G digits/s for four. Efficiency cores are about 4 times slower,
  so single-thread timings vary with where the OS places the thread.
- **From disk** the run is limited by read speed: a 10 TB file takes about
  2.8 hours at 1 GB/s, or 7 hours at 400 MB/s.
- **Memory:** a pure-digit file needs no RAM beyond the page cache. The
  reported peak RSS counts the file pages that were resident at once (956 MB
  for the 10^9-digit file on macOS). A compacted file needs one byte of RAM
  per digit, and a single-threaded copy runs before the search starts.

## Files

- `a287994.c`: the search program. Every function is documented with its
  inputs, outputs, locking and failure modes.
- `pi_common.h`: shared helpers (error handling, formatting, count parsing,
  large allocations, signals), an older copy of the header used by the
  A197123 tools. a287994 maps the file itself and does not use its
  `pireader`.
- `Makefile`: `make` and `make test`.
- `results_n9-12.txt`: the `-o` output of the 10^10-digit run that found
  a(9).
- `a287994`: a prebuilt macOS binary. Run `make` to rebuild it for your
  machine.
