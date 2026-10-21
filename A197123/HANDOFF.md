# HANDOFF - A197123 pi repeat search: state of the work

Read this first in a new session. It summarizes the problem, the machines, the
tools, the design decisions, what was measured, what went wrong, and what is next.
The README has the per-tool reference; this file has the *why* and the numbers.

## 1. The problem

OEIS A197123: a(n) is the first n-digit substring to repeat in the decimal
expansion of pi. "First" means the repeat whose **second occurrence** comes
earliest. Positions are **1-based from the first digit after the decimal point**
("1 appears at positions 1 and 3"); the leading 3 is never part of a window;
leading zeros are preserved (a(4) = 0582, a(18) = 013724950651727463).

Known terms: a(1)..a(24) are on OEIS; a(25), a(26), a(27) and a(28) were found here (see below). **a(25) = 2420215682379102240706463 at
positions 399,369,008,413 and 2,564,331,708,881** was found here (bloom pipeline
over 4T digits, all ten first-digit partitions scanned to the threshold position,
both positions spot-checked with pifind on the raw file). Runner-up:
2209805007189562893228030 at 1,607,917,458,042 / 2,903,162,347,272. OEIS
submission text (data, %C comment with positions, %E extension) was drafted in
conversation; Jeff (jeff@sponaugle.com) submits.

**a(26) = 21381728990849390313328992 at positions 1,803,801,456,180 and
11,975,559,503,988** was found 2026-09-11 with the pimatch pipeline over the
21.1T-digit text file on house1 (exact: every window >= 26 digits covered).
Runner-up: 95798890137711775569397580 at 3,905,852,113,873 / 15,807,462,740,009.
Two 26-digit repeats vs 2.2 expected; no 27-digit repeat (0.2 expected), so
a(27) needs the 68T ycd run. pifind confirmation of both positions pending at
the time of writing; OEIS entry drafted (same shape as a(25)'s).

Birthday model: P(repeat of length n by N digits) = 1 - exp(-N^2 / (2*10^n)); the
median first repeat is ~1.18*10^(n/2) digits. a(26): 86% within 20T, 88% within
21.1T, median 11.8T. a(27): 18% in 20T, ~68T for 90%. a(28)+ are beyond any
published digit set (215T for 90%).

## 2. Machines and data

| machine | role | notes |
|---|---|---|
| laptop (this repo, macOS/clang, Apple Silicon, 36 GB) | development | `pi-1b.txt`, `pi-10b.txt` (text), `pi.ycd` (y-cruncher block 1 = positions 100B+1..200B, 42 GB) |
| mathstore (10.20.30.33) | file server, old 8-core Xeon | `/databig/pi/google/` = ycd set, 312 blocks x 100B digits = 31.2T digits (`dd` 592 MB/s); NFS export `databig` |
| mathg (10.1.30.26) | a(27) machine: 1.5 TB RAM, 32 cores, Ubuntu 24.04, ZFS 2.2.2; two 42-drive arrays of 14 TB SAS (one HBA, two expanders each) = pools `scratchA`/`scratchB`, each 6 x raidz2 of 7 (535 TB raw, 356 TiB usable), datasets `/scratchA/a27`, `/scratchB/a27`, ARC capped 64 GB; creation scripts `~/a27_zfs_setup.sh`, `~/a27_zpool_create.sh` (drive groups annotated with shelf/slot/serial); 4 NVMe unused by design. Source: `/mnt/mstore/ycd` (NFS 4.2, nconnect=8, 100 GbE) = Google pi100t ycd blocks, downloading ~60 blocks/day (577 on 2026-10-09). Tools in `~/piutils`. |
| house1 (10.20.30.29) | file server, ~500 GB RAM | `/bigoutput/pi-20t.txt` = 21.1T digits text (2 x raidz2 of 1.8 TB 10K SAS, local read ~283 MB/s); **`/scratch`** = new 2 x raidz1 of 12 x 18 TB Exos, ~160 TB, for pimatch scratch; `bigwork` was destroyed to build it |
| mathh (10.20.30.27) | big-memory compute, 32 CPUs | 1 TiB DRAM + 4 TiB Optane in **Memory Mode** (3.9 TiB visible, DRAM is a direct-mapped cache); NFS client with `nconnect=8,rsize=1M` |
| mathc | older compute | ran pass-2 verifications |

NFS from mathh: `/mnt/databig` (ycd), `/mnt/bigoutput` and `/mnt/bigwork` (text).

## 3. The tools (all C, `make`, `make test`, one shared version `PI_TOOLS_VERSION`)

Bloom pipeline (RAM-bound, many passes):
* **pibloom** - pass 1 single-threaded: every window into a k=4 bloom; windows whose 4 bits are already set are candidates (`digits:position`). `-B` blocked mode (1 cache line/window). Any table size 1M..16T.
* **pibloomt** - pass 1 with a reader thread + `-t N` workers sharing one bloom (atomic bit ops). Workers own windows by the 3 digits after the `-f` prefix (value v in 0..999, worker w owns [w*1000/N,(w+1)*1000/N)), scanning with a 16-lane SIMD range prefilter. **Invariant: both occurrences of a repeat share prefix and v, so they hit the same worker in file order - no false negatives from threading.** `-T` dry run.
* **pisearch** - pass 2: candidates -> open-addressing table + prefilter bitmap, three-stage FIFO prefetch pipeline (hash -> bit -> probe); several `-c` files verified in one pass; reports every repeat and the earliest second occurrence.
* `-f` everywhere: 1-3 digit prefix value/range or `K/N` fraction (`2/20` = `[05-09]`); pisearch auto-detects the tightest range from its candidates.

Minimizer/sort pipeline (I/O-bound, ONE read of pi + scratch; exact; all lengths >= L at once):
* **ycd library** (`ycd.h`, `ycd.c`, `ycdtool.c`, `ycd_test.c`, `ycd.md`; v1.0.0, 2026-09-19) - standalone reader/writer for y-cruncher files for Jeff's other projects; independent of pi_common.h (the pi tools keep their own reader with prefetch + decode pool). ycd.md is the format spec with a verified/unverified table. Open item: confirm the partial-last-word convention at a real block seam on house1 (`ycdtool dump DIR 199999999987 14` vs the text file).
* **pimatchscan** - minimizers over windows of w k-mers (L = k+w-1 guaranteed), 14-byte records (8-byte exact k-mer value for k<=19, 6-byte position) into P partition files by `fastrange(mix64(value+C), P)`; block-buffered writers; checkpoint/resume; `-T` dry run; `-d a,b,c` scratch set split by free space (primary = first dir, layout in the manifest); `-H K/R` hash-range pass (hash over R x P global partitions, pass K keeps its P).
* **pimatchsort** - per partition: load, parallel LSD radix sort, emit `key pos1 pos2...` groups; loader thread + third buffer overlap the next load with the sort (`-m` covers 3 buffers); sub-passes by low bits of the same hash if a partition > a third of the RAM budget; `.done` markers, `-R`; `-D` deletes each partition file after its candidates.
* **pimatchverify** - snippets around every candidate position (streaming, or `-S` direct preads from `-j` threads [32] - ~1,350/s on house1's pool), extend each pair to its maximal length, dedupe, report by second occurrence + the earliest per length (= a(n) candidates); with `-H` passes, take the earliest across the passes' matches.txt.

Utilities: **pifind** (multi-number search with context, `-s` seek), **piself** (1.10.0: multithreaded; 58 OEIS sequences in one pass = 13 self-locating "hit" sequences + 45 record sequences (runs of equal digits, prefix first occurrences, doubled blocks, digit counts, missing numbers); `-s` starts anywhere; see piselfrecords.md for records and extension odds), **pitable** (1.10.0: order-dependent scans that keep a table of everything seen: `--last-prime N` A076106/A076130, `--last-string N` A032510/A036903/A080597, `--nth K` A096567/A276992/A276993/A276686/A277171/A291599/A291600 as b-files).

Shared code: `pi_common.h` (digit sources, hashing, window keys, filters, timing, formatting, huge allocations, signals, version) and `pimatch.h` (records, manifest, checkpoint).

## 4. Design facts worth knowing before touching the code

* **pistream** (in pi_common.h) reads text or y-cruncher `.ycd`, auto-detected per file; `-p` takes comma lists and directories (all `*.ycd`, ordered by BlockID, contiguity checked; a set may start at any block -> absolute positions). ycd: text header ending in `EndHeader` + NUL, then little-endian u64 words of 19 digits (MSD first), `Blocksize`/`BlockID` bound the digits (files are padded); offset 0 = first digit after the point (verified against text at position 100,000,000,001). Decoder: 8/8/3-digit split + pair table; a decode pool of 3 helper threads.
* **Reader I/O**: `fadvise(WILLNEED)` readahead plus a prefetch thread that is the ONLY disk reader (the consumer waits for it) so the source sees one sequential stream - two readers at different offsets made a spinning-disk NFS export crawl (30-40 MB/s vs 230). `PI_NO_PREFETCH=1` disables it. The consumer's EOF wait is capped at the file end (that was a deadlock once).
* **pireader** hands out chunks with an L-1 digit overlap so windows tile exactly; `first_pos`/`digits_est` feed banners and % done; never roll the window key past the last window (reads d[L]).
* **Window key**: (hi, lo) = leading L-19 digits and last 19 digits as integers - injective, rolled in O(1); hashed with splitmix64 into two 64-bit hashes; bloom bits by double hashing + fastrange (any table size). Measured fill matches theory to 4 decimals.
* **pisearch memory**: 40-byte entries at <=50% load, power-of-two slots (80-160 B/candidate) + 64 bits/candidate prefilter capped at 8 GiB. 65M candidates ~ 11 GiB; 366M ~ 44 GiB; 1.5G ~ 170 GiB.
* **pimatch**: guarantee L = k+w-1; density ~2/(w+1) (measured exactly 2/9 at w=8); k=19 keys are exact so the only false pairs are equal 19-mers that do not extend (measured ~3x the uniform estimate N^2/(2*10^k), because minimizers favour low-rank k-mers); duplicate records only at chunk/resume boundaries, dropped by the sort. Checkpoint = resume position (start of the first not-fully-processed chunk) + every partition's byte length; the reader keeps in-flight chunks within nslots of `done_contig` so per-slot arrays are unambiguous.
* **Status lines** overwrite in place on a terminal (`isatty`), one line per interval when redirected. All tools print `M digits/s (MB/s)`; **tested/s scales with the filter fraction and is not comparable across partition sizes** (this caused confusion once).
* Every code change: bump `PI_TOOLS_VERSION`, add a README changelog line (also in memory).

## 5. Measured performance (the numbers decisions were made on)

| what | result |
|---|---|
| bloom pass 1, DRAM-resident table | 45 / 68 / 85M tested/s at `-t 10/16/24` (near-linear) |
| bloom pass 1, 3.42 TiB table in Optane Memory Mode | 18M (10 workers) -> ~26M tested/s (24); PMem random-access ceiling, more workers do not help |
| bloom sizing | 700 GiB / 400B inserts -> 23% fill, 366M candidates (measured); 1 TiB -> ~90M; 3.5 TiB / 1T inserts -> 12%, ~70M |
| pisearch | 8.1M tested/s unpipelined (DRAM latency) -> pipelined ~2x on laptop, disk-bound on servers |
| pre-fault | 32 threads: 3.42 TiB in ~6 min at ~9.5 GiB/s (single-thread was 28 min) |
| sources from mathh | databig ycd ~570M digits/s; bigoutput text 409 MB/s (our reader beats `dd`'s 230 thanks to 8 NFS connections); bigwork 121; databig text 170 |
| pimatchscan on house1 (local) | 282M digits/s = source-bound (283 MB/s local read); 878 MB/s of records; RSS 27 GiB with `-t 16 -P 512` |
| mathg source read (pifind, ycd over NFS) | 1,392M digits/s single stream (590 MB/s) |
| mathg pimatchscan dry run (-t 24) | 1,273M digits/s = 3.56 GB/s of records would be written |
| mathg pimatchscan real write (-P 1024 -B 16M, both pools) | 680M digits/s, 1.9 GB/s of records; pools show 1.2-1.7 GB/s each - throttled by ZFS zfs_dirty_data_max = 4 GB (default; raise to 32 GB) rather than by the disks |
| mathg pimatchsort, 782 MiB partitions | 603 MB/s single-stream loader; 1,048 MB/s with -j 8 (1.7.0) |
| mathg pimatchsort, 44 GB partitions (1T-digit scan, P=64) | load 16 s (2.7 GB/s from one pool with 8 streams; 16/32 streams no better), sort+emit 29-31 s -> 1.4 GB/s; MSD sort 26-27 s; with 1.8.0 parallel emit 21-22 s = 1.93 GB/s with PIMATCH_VERIFY_SORT=1 on (the check itself is a serial 3B-record walk, so the real figure is lower; remeasure without it when the pools are idle). Order check passed and group counts matched the LSD sort on every compared partition |
| mathg write rate vs partitions | P=64: 916M digits/s; P=1024: 677M digits/s before AND after zfs_dirty_data_max 4->32 GB (so the stream count, not the throttle, limits); -B 64M made it worse (573M) so -B 16M stays; irrelevant in follow mode (download = ~70M digits/s) |
| mathg SAS | phy for ARRAY-A rear slot 11 (sdbx, serial 9JGXXWST) spewed ~1e9 invalid dwords; reseating fixed it; HBA re-enumerated host3 -> host11 later (phy names changed). Watch `/sys/class/sas_phy/phy-11:3:11/invalid_dword_count` |
| pimatchsort on house1 | 579-619 MB/s with v1.3 (load and sort serial) over the full a(26) set; v1.4 overlaps them with a loader thread + third buffer - not yet measured at scale (`load Ns sort Ns` in the status line shows which side limits) |
| a(26) via pimatch, actual | pass 1: 20:41:42 (283M digits/s, 881 MB/s), 4,688,890,321,625 records = 22.22%, 59.70 TiB in 512 x 119.4 GiB; pass 2 (v1.3): 579 MB/s, ~6,500 groups per partition = the 3x false-pair model (~3.3M total) |

## 6. Bugs found and lessons (do not repeat them)

* Several threads claimed the same chunk (counter read before the condvar wait) -> 3x records. Claim after the wait.
* Prefetch gating deadlocked at EOF (last read wants more than the file has). Cap the wait at total bytes.
* Two `fmt_u64()` calls sharing one buffer in a single printf print the same value twice - always use distinct buffers.
* gcc (not clang) flags: `%0*d` with unbounded args (bound them explicitly), `-Wmisleading-indentation` for `if (a) x; if (b) y;` on one line, `-Wmaybe-uninitialized` when a callee's early return skips outputs (check the return), temp-file buffers the same size as the path. Jeff builds with gcc on Linux; clang here is quieter.
* macOS has no `timeout`; use `perl -e 'alarm shift; exec @ARGV' N cmd`. Killing a hung background batch can let its remaining commands run later and race the next test.
* Do not compare 500M-record sets in Python (50 GB); compare via the tools' outputs (candidates/matches) instead.
* A tool's rate limit can hide behind another: the workers' `memchr` restarts capped filtered passes at ~215M digits/s regardless of reader speed until the SIMD scan replaced them; measure with `-T` dry runs and `pifind` (single-thread read rate) to isolate.
* Old binaries on servers: check `-V`.
* Random access through a streaming abstraction is a trap: pistream_seek reopened the file, issued 4 MB `WILLNEED` hints and woke the prefetcher per position, so 200-digit snippets cost ~4 MB of disk traffic each (73/s on a 290 MB/s pool). Seek workloads need small `pread()`s, no readahead, and enough threads in flight to use the array's IOPS.
* Raw partition files are not comparable between runs (record order depends on worker interleaving); compare candidates.txt bodies (or sorted unions across hash passes) instead.
* ycd block 0 with the leading "3": first_pos must be 1 (the 3 is dropped), not `start + 1 - lead3` = 0; the synthetic ycd test recipe must include the lead 3 to catch this.

## 7. Test recipes (fast, exact)

Known terms for quick checks (positions after the point): a(7) 8530614 @ 4,167/4,601; a(10) 4392366484 @ 182,105/240,479; a(12) 756130190263 @ 447,673/857,982; a(13) 3186120489507 @ 3,143,598/5,563,712; a(14) 18220874234996 @ 4,821,309/9,289,694; a(15) 276854551127715 @ 19,552,188/28,048,917; a(16) 8230687217052243 @ 67,889,102/129,440,088; a(17) 93415455347042966 @ 109,303,021/262,527,966; a(19) 1350168131352524443 @ 4,750,253,204/8,858,170,606 (10B file, `-f 1` or `-f 13`).

* `make test` covers a(7) (both bloom tools), pifind, piself, pitable (last-prime 7, last-string 6, nth 3, batches == `--simple` for K = 7), and pimatch a(10).
* pitable `--nth` K >= 7: compare against `--simple` (b-files must be identical); `PITABLE_EXACT=1` forces the exact bucket layout, and a synthetic file with planted 20-30K-digit runs exercises the fixed-share overflow fallback. Scratch harness: `nth_cmp.sh` (six thread/chunk/batch configs).
* Exactness of any pass-1 variant: run pibloom+pisearch unfiltered on pi-1b.txt L=12 (499,299 verified repeats), then the variant, and diff the sorted verified-repeat sets (or the exact prefix subset for a filtered run).
* pimatch vs bloom: the L=14 pisearch set (5,282 repeats) must each be covered by a maximal match; window counts agree exactly.
* ycd: build a synthetic block set from pi-1b.txt with a 40-line Python encoder (header with `\r\n`, `TotalDigits: 0`, 4 KiB padding) and diff against the text run; real `pi.ycd` checks: first word at 100,000,000,001, EOF marker at 199,999,999,994.
* CR status lines: run under `pty.spawn` in Python and count `\r`.

## 8. Where things stand / next steps

* **1.10.0 (2026-10-16): pitable, and five more piself sequences.** Built and
  tested in house1 `~/piutils-1.10.0` (`~/piutils` and `~/piutils-1.9.0` are
  untouched); test outputs in house1 `~/pitable_test`. Jeff starts the long
  runs himself, one at a time:
  - **Run 1 (piself new families) DONE 2026-10-17 16:42 house1 time**:
    100T in 11:53:39 at 2.34G digits/s (`~/piself_run/piself_new3.*`,
    `records_new3.txt`). New terms are submission.md edits 52 and 60-63:
    - A323036 a(13) = 18487852988933 and a(14) = 25043877525070.
    - A287994 a(13) = 20023129049131, and A290977 a(13) = 6717465457217.
    - A228988 a(14) = 1000000002616 and A260627 a(14) = 99999999999998.
    - Every earlier OEIS term was reproduced, except A323036 a(9)-a(12)
      (edit 52) and a typo in A260627 a(11). OEIS has 9999999998 (10 digits);
      the term is 99999999998, which pifind confirms is absent from the first
      10^11 digits while 99999999999 is present.
    - ycdtool read back the digits for A323036, A287994 and A290977.
    - Nothing further in 10^14: A323036 a(15), A287994/A290977 a(14).
    - Cosmetic: the summary's "a(15): no candidate missing in the range
      tracked" for A228988/A260627 really means a(15) needs 10^15 digits. Fix
      the message at the next piself change.
  - **Run 2 (A076106/A076130 a(12)) DONE 2026-10-17 22:36 house1 time**
    (`~/pitable_run/lp12.*`), 4:25:06 in all:
    - Phase 1: 2:59:43 to 12.03T at 1.12G digits/s; 200,195 primes unseen.
    - Phase 2: 1:24:50 at 2.19G digits/s.
    - **A076106 a(12) = 654557626441, A076130 a(12) = 23156623403172.** That
      is 2.32*10^13 digits, against a 2.48*10^13 estimate. ycdtool read
      `6 [654557626441] 9` there, and the number is prime (Miller-Rabin and
      trial division). submission.md edits 64-65.
  - **Run 3 (A291600) DONE 2026-10-19 02:31 house1 time**
    (`~/pitable_run/nth10.*`): 10,000 terms settled after 93.88T digits, in
    1d 01:23 at 1.03G digits/s (11,757 batches of 8G).
    - a(10000) = 1036687475; its 10,000th appearance starts at digit
      93,872,088,331,591.
    - The b-file is in `bfiles/b291600.txt`, submission.md edit 57.
    - The first 6 terms equal OEIS, and the first 27 equal the 50G test run.
      pifind's occurrence lists confirm the a(7), a(9) and a(13) positions.
  - All three prepared runs are done. Still open: an independent pifind
    check that 654557626441 does not occur before 23156623403172 (about 5 h,
    optional), and the cosmetic piself a(15) message.
  - **piself** gained `--doubles` (A287994, A290977), `--missing` (A228988,
    A260627) and A323036 in `--prefix`. On 1B digits they match OEIS, except
    A323036 a(9).
  - **A323036 a(9)-a(12) are wrong on OEIS.** The correct values are 427238911,
    10585448370, 166617504076 and 329366468458; the published a(10)-a(12) are
    each 10^8 too large, and a(9) is the third occurrence. Checked with piself
    (1T prefix run), ycdtool (digits at both sets of positions) and pifind
    (every occurrence). Edit 52 in submission.md's addendum.
  - **pitable** reproduces every OEIS term it was run against:
    - `--last-prime` and `--last-string` for N = 1..10, N = 8-10 on house1.
      `--last-prime 10` took 2:04 and `--last-string 10` 3:41.
    - `--nth` for K = 1..6: all OEIS b-file terms.
    - `--nth 10`: A291600's six terms. 50G digits gave 27 terms.
  - **New b-files** (10,000 terms each) in `bfiles/`: A276993, A276686,
    A277171 (from the 1B text) and A291599 (9.6G digits, house1). Edits 53-57
    in the submission.md addendum, with A291600 a(7)-a(21).
  - **`--nth 10` speed on house1:** about 1.0G digits/s with `--batch 8G`.
    Sorting and counting are each about half the work, and the machine is
    saturated. Tried and rejected: other thread splits (`--pool`), one socket
    only, splitting the 2 MB count slices, and write-combined stores.
  - **Prepared long runs, in this order, one at a time** (two readers at
    different offsets slow the pool down):
    1. piself, the new families over 100T, about 12.7 h at the measured
       2.2G digits/s (A287994/A290977 a(13) 99.97%, a(14) 59%; A323036 a(13)
       >99.99%, a(14) 63%; A228988/A260627 a(14) certain):
       `cd ~/piself_run && nohup ~/piutils-1.10.0/piself -p /scratch/ycd --doubles --missing --prefix -t 16 -c 256M -R records_new3.txt > piself_new3.log 2> piself_new3.status < /dev/null &`
    2. A076106/A076130 a(12), about 25T digits, 4-5 h, 30 GB bitmap:
       `mkdir -p ~/pitable_run && cd ~/pitable_run && nohup ~/piutils-1.10.0/pitable -p /scratch/ycd --last-prime 12 -o lp12.terms > lp12.log 2> lp12.status < /dev/null &`
    3. A291600 to 10,000 terms, about 93T digits, about 26 h, 20 GB counts +
       143 GB of keys:
       `cd ~/pitable_run && nohup ~/piutils-1.10.0/pitable -p /scratch/ycd --nth 10 --batch 8G -b b291600.txt -o nth10.terms > nth10.log 2> nth10.status < /dev/null &`
  - pitable has no checkpoint. Ctrl-C or SIGTERM ends a run cleanly and
    prints what is settled (`--nth` writes its b-file), but a restart starts
    over.

* **piself 1.9.0 (2026-10-14).** Rewritten multithreaded, with 40 record
  sequences added (runs, prefixes, digit counts). piselfrecords.md has every
  sequence's OEIS record, our new terms and the extension odds.
  - **Bug fixed:** the A057680/A064810 labels were swapped in every earlier
    version. 1-based is A057680, 0-based is A064810.
  - **Built and tested on house1** in `~/piutils-1.9.0`; the old `~/piutils`
    is untouched. `~/piself_run/ycd836` is a symlink snapshot of the 836
    complete blocks of `/scratch/ycd` (Google 100T set, still downloading,
    about 1 block per 19 min).
  - **1T test:** the first 1T digits reproduced every OEIS term of all 53
    sequences.
  - **New terms, ycdtool-verified:**
    - A153220: 119539196694, 624015451225, 944411555024.
    - A153227: 8629489856.
    - A153228: 8692973146.
    - From the 2025 10B scan: A153227 781117981 and 3798368934; A153228
      998701890.
  - **Throughput:** 2.4G digits/s at `-t 16 -c 256M`. More threads were
    slower, because they compete with the reader on 16 cores.
  - **Full 83.6T scan done 2026-10-14** (9:47:40 at 2.37G/s). Outputs are
    in house1 `~/piself_run` (`piself_836.log`, `selfhits_836.o`,
    `records_836.txt`). The OEIS edits are in **submission.md** (Jeff
    submits):
    - 20 new hit terms, all ycdtool-verified.
    - Corrections to A049523 a(15) and A084144 a(15).
    - A065593 and A084073 extended by 5 each; A099291-A099300 a(13).
    - Bound comments to send after the 100T top-up.
  - **100T complete 2026-10-16.**
    - Top-up over positions 83600000000001..10^14: 1:55:21; `piself_top.*`,
      backed up in `~/piself_run/top/`.
    - Seam check: `piself_seam.log`, clean.
    - New: A057679 a(9) = 96260601090786 and A064810 a(14) = 96496084321447.
    - **submission.md is final:** 22 new terms, 2 corrections, 10 derived
      terms, 20 counts and 26 bound comments ("> 9.9999*10^13" or the
      k-equivalent). Jeff submits.

* **a(26) run on house1**: pass 1 finished 2026-09-10 (20:41:42); pass 2 finished 2026-09-11 with v1.3.3 (1d 05:27, 619 MB/s, 3,339,973 groups = the 3x false-pair model, largest group 3, RSS 239 GiB). Pass 3 with the v1.3/1.4 seek path ran at ~73 snippets/s (25 h for 6,679,947 positions) - replaced in 1.5.0 by parallel direct preads: `./pimatchverify -d /scratch/a26 -S -j 64` then ran at ~1,350 snippets/s (80 min). **Result (2026-09-11): a(26) = 21381728990849390313328992 at positions 1,803,801,456,180 and 11,975,559,503,988** (exactly 26 digits, not truncated; second occurrence at 12.0T is the 51st percentile of the birthday model). pifind confirmation of both positions was in progress; OEIS submission pending.
* Bloom partition runs for a(26) on mathh (`-f 1/10`, 3.5T bloom) were in progress before the pivot; partitions done there still count.
* **a(27) on mathg (2026-10-09)**: pools built and tested, tools v1.7.0 built in ~/piutils, source verified (block 0 at position 1). Waiting on the download (577/1000 blocks; ~60/day). Plan: single pass, no -H needed (280 TB of records vs 712 TiB free): `pimatchscan -p /mnt/mstore/ycd -d /scratchA/a27,/scratchB/a27 -L 27 -P 1024 -t 24 -B 16M -C 900`, then `pimatchsort -d /scratchA/a27 -m 1200G -t 24 -j 8`, then `pimatchverify -d /scratchA/a27 -S -j 128`. Jeff chose: all 1000 blocks, follow mode (1.8.0 `-F`, SIGUSR1 finishes), faster sort (1.8.0). Start: `nohup ./pimatchscan -p /mnt/mstore/ycd -d /scratchA/a27,/scratchB/a27 -L 27 -P 1024 -t 24 -B 16M -C 900 -F > scan27.log 2>&1 &`; when the download is complete and the scan has consumed it, `kill -USR1 <pid>` (or let -n 100T end it).
* (superseded) **a(27) next**: 1.6.0 (2026-09-11) added everything the run needs - multi-directory scratch (`-d a,b`, split by free space, layout in the manifest), hash-range passes (`-H K/R`), `pimatchsort -D`, parallel seek verify (`-j`). Commands are in the README ("The a(27) plan"): two passes of ~106 TB on the 160 TB pool, P=1024, `-m 400G`, source = first 680 blocks of the Google 100T ycd set (to be downloaded to a `scratch/pi100t` dataset, ~29 TB). Estimate ~10 days end to end.
* **Rehearsal 2026-10-10 on mathg (while paused)**: L=18/k=17 over 100B digits and L=20/k=19 over 1.5T digits with follow mode reproduced a(18)-a(24) exactly, all 18 positions pifind-confirmed (details in the README "Rehearsal" section). Sort reached 2.4 GB/s. **Seek verify over the NFS mount is slow (280 snippets/s with -j 128)**: a(27) has ~60M false pairs = ~120M positions, so run pass 3 in streaming mode (`pimatchverify -d /scratchA/a27`, no -S): one 20-24 h pass, 26 GB of snippets in RAM.
* **CAMPAIGN COMPLETE 2026-10-20 10:27 (mathg time)**: pass 3 over the full 100T digits (sort 1d 20:13 at 1.76 GB/s, streaming verify 23:23; 67,021,674 pairs; files `~/matches27_pass3.txt`, `~/verify27_pass3.log`) found 4 repeats >= 27: a(27), its runner-up, a third 27-digit repeat 947332824344842423048208508 at 14,248,677,484,970 / 94,979,421,993,323, and a(28). **No 29-digit repeat within the first 10^14 digits** (bound comments for A197123 and A159345 added to submission.md). Nothing is running on mathg; the 358 TB of scratch in /scratchA/a27 and /scratchB/a27 can be deleted (`rm -rf` the two directories, or `zfs destroy scratchA/a27 scratchB/a27`) once Jeff is done with them. Next campaign needs the 314T digits (see the 2.0 note below).
* **Pass 3 STARTED 2026-10-17 14:48 (mathg time)** by `~/pass3_run.sh` (notes `~/pass3_notes.log`) over the complete 100T scratch (manifest complete=1, 20.0T records = 254.66 TiB): sort (`~/sort27_pass3.log`, ~42 h, done ~2026-10-19 09:00) then streaming verify (`~/verify27_pass3.log`, ~24 h, done ~2026-10-20 09:00), outputs -> `~/candidates27_pass3.txt`, `~/matches27_pass3.txt`, pifind checks `~/verify27_pass3_pifind.log`. Purpose: a(29) (5% prior within 100T); a(27)/a(28) will be re-reported. No scan to resume afterwards - the campaign ends with this pass; the scratch (358 TB) can then be deleted.
* **a(28) FOUND 2026-10-17 10:32 (mathg time) = 8210743259261319996337585126 at positions 38,799,937,093,171 and 89,693,177,626,569** (second pass over the first 90.1T digits; the only repeat >= 28 in the range, so final; pifind-confirmed; files `~/matches27_pass2.txt`, `~/verify27_pass2.log`). A159345(28) = 89693177626569 + 27 = 89693177626596. No 29-digit repeat within 90.1T. The scan then resumed and COMPLETED at 100T (manifest complete=1), so the scratch holds the full 100T; a third pass (sort ~1.7 d + verify ~1 d) would only add a 5% chance of a(29) - Jeff's call. OEIS submissions for a(27), a(28) and the A159345 terms pending (Jeff submits).
* **Pass 2 STARTED 2026-10-14 23:25 (mathg time)** by `~/pass2_run.sh` (notes `~/pass2_notes.log`) at Jeff's request without waiting for the last 99 blocks: scan paused at 90.1T digits (901 blocks; checkpoint next_pos=90,099,999,999,975; 18.02T records = 229.45 TiB), sort (`~/sort27_pass2.log`, ~35 h) then streaming verify (`~/verify27_pass2.log`, ~22 h), outputs -> `~/candidates27_pass2.txt`, `~/matches27_pass2.txt`, pifind checks `~/verify27_pass2_pifind.log`, then the scan resumes with `-R -F`. An `n=28` line would be a(28) (final; 33% prior chance within 90.1T). A third pass over the full 100T later is Jeff's call (+6% a(28) chance for ~3 days).
* **a(27) FOUND 2026-10-13 01:46 (mathg time) = 711821262143976465504520010 at positions 20,980,082,470,081 and 37,428,859,010,347** (intermediate pass over the first 67.1T digits; exhaustive, so final; 2 repeats >= 27 found vs 2.25 expected, none of 28 digits; both positions pifind-confirmed; files `~/matches27_pass1.txt`, `~/candidates27_pass1.txt`, `~/verify27_pass1.log`). The scan resumed automatically (pid 717693) toward 100T for a(28) (39% chance in 100T). OEIS submission pending (Jeff submits). Companion A159345(n) = end position of the second occurrence = start2 + n - 1: a(27) = 37428859010373. NOTE: the published A159345 a(26) = 11975559504012 is off by one - it must be 11975559504013 (second occurrence of a(26) starts at 11,975,559,503,988, re-verified on the ycd set 2026-10-13); a(18)-a(25) all check out.
* **Intermediate pass 1 STARTED 2026-10-11 07:11 (mathg time)** by `~/pass1_run.sh` (notes in `~/pass1_notes.log`): scan paused at 67.1T digits (671 blocks; checkpoint next_pos=67,099,999,999,975; 13.42T records = 170.88 TiB), `pimatchsort -m 1200G -t 24 -j 8` running (log `~/sort27_pass1.log`, ~21 h expected), then streaming `pimatchverify` (`~/verify27_pass1.log`, ~13 h), outputs copied to `~/candidates27_pass1.txt` / `~/matches27_pass1.txt`, pifind checks in `~/verify27_pass1_pifind.log`, then the scan resumes automatically with `-R -F`. An `n=27` line in verify27_pass1.log is a(27) (final: exhaustive to 67.1T; 89% prior chance).
* **Plan for the waiting state (expected ~2026-10-11 morning PT)**: when scan27.log shows "waiting for more digits" at the end of the ~589 blocks, do an intermediate pass (83% chance a(27) is within 58.9T digits; an intermediate `n=27` hit is final because the scan is exhaustive up to the checkpoint): `kill -INT <pid>` (SIGINT, NOT USR1 - USR1 marks the scan complete and `-R` would then refuse), then `pimatchsort -d /scratchA/a27 -m 1200G -t 24 -j 8` (no -R; ~19 h for ~165 TB), then streaming `pimatchverify -d /scratchA/a27` (~12 h), rename candidates.txt/matches.txt to keep them, then resume the scan with the `-R -F` command below. The sort/verify warn that the scan is incomplete - expected. The download continues throughout, so this costs no wall-clock time on the final answer.
* **a(27) scan RESUMED 2026-10-10 (pid 544502 on mathg, v1.8.0 binary, `-R -F -n 100T`; NOTE the resumed run logs to **~/piutils/scan27.log** - the pre-pause part is in ~/scan27.log)** from the checkpoint; 589 blocks present at restart, ETA ~21 h to the end of them, then follow mode. Source tree is at 1.8.1 (display-only fix, not deployed; deploy at the next restart).
* **a(27) scan PAUSED 2026-10-10 at Jeff's request** after 13 min (579.2B digits, checkpoint next_pos=579,216,691,444, 1.48 TiB written, manifest complete=0). Resume with `cd ~/piutils && nohup ./pimatchscan -p /mnt/mstore/ycd -n 100T -d /scratchA/a27,/scratchB/a27 -L 27 -P 1024 -t 24 -B 16M -C 900 -F -I 60 -R >> scan27.log 2>&1 &` (same options plus -R; the partition files and checkpoint must be left untouched).
* **a(27) scan launched 2026-10-09 ~23:55 PT on mathg** (`~/scan27.log`, v1.8.0, `-F -n 100T -P 1024 -B 16M -C 900`): scans the ~577 blocks present in ~1 day, then follows the download (~60 blocks/day, done ~Oct 16) and ends itself at 100T digits; `kill -USR1 <pid>` ends it early. Then `pimatchsort -d /scratchA/a27 -m 1200G -t 24 -j 8` (~1.4 days at 2.4 GB/s) and `pimatchverify -d /scratchA/a27` (streaming, ~1 day). Check SAS phy-11:3:11 and `zpool status -x` occasionally.
* **If the 314T-digit set becomes available (Jeff is asking, 2026-10-14; a(28) 99.3%, a(29) 39%)**: positions beyond 2^48 = 281T do NOT fit the 6-byte position field - needs 7-byte positions / 15-byte records = scratch format 2.0 (manifest record_bytes check keeps 1.x and 2.0 scratch apart; keep the 1.x binaries on mathg until the a(27)/a(28) campaign's last pass is done). At L=28 (w=10, 18.2%) the records are ~860 TB > the 783 TB of the two pools -> two `-H` hash-range passes of ~430 TB (scan ~2.6 d each at the source rate, sort ~2.5 d each), then ONE streaming verify over the concatenated candidate files of both passes (~3.2 d, ~500M false pairs, ~220 GB of snippets). Source = 132 TB of ycd; the download pace is the long pole. Do not start until Jeff has the digits.
* Pending improvements, in value order: (1) DONE in 1.4.0 - pimatchsort overlaps loading with sorting (third buffer + loader thread); (2) several parallel `pread`s in the reader's prefetcher for local ZFS single-stream sources (~283 -> 400-500 MB/s); (3) multi-threaded pisearch (partition by prefix classes, as pibloomt); (4) a(27) needs ~68T digits and ~190 TB scratch - more spindles.
* A friend is building a similar sort-based approach; the analysis of its I/O (sampling makes scratch traffic ~ the bloom plan's source traffic; the win is moving bytes to local disks and exactness) is in the README's performance notes.
