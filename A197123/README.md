# A197123 tools

C tools for finding a(n) of [OEIS A197123](https://oeis.org/A197123) (the first
n-digit substring to repeat in the decimal expansion of pi) and for exploring pi
generally:

* **pibloom** - pass 1: bloom-filter candidate finder (single-threaded)
* **pibloomt** - pass 1 with `-t` worker threads [10] sharing one bloom filter
* **pisearch** - pass 2: exact verification of the candidates
* **pifind** - find given numbers in pi, with position + context
* **piself** - self-locating numbers and digit records: 53 OEIS sequences in one multithreaded pass
* **pimatchscan / pimatchsort / pimatchverify** - the minimizer + partition + sort
  repeat finder: one read of pi, scratch on local disks, exact results for every
  length at once (see *Minimizer/sort repeat finder* below)
* **ycd library** - `ycd.h` + `ycd.c`, a standalone C99/POSIX reader and writer
  for y-cruncher `.ycd` files and directories of them, with no dependency on
  the pi tools, for use in other projects; `ycdtool` (info / dump / totext /
  check / encode) and `ycd_test` sit on top of it.  The format and the API are
  described in [ycd.md](ycd.md).

They replace `seqbuildbloom.c` / `sequsebloom.c` (kept for reference).

## Results so far

| term | value | positions (1-based after the point) | how |
|---|---|---|---|
| a(25) | 2420215682379102240706463 | 399,369,008,413 and 2,564,331,708,881 | bloom pipeline (pibloomt + pisearch) on the 10T-digit text file, ten first-digit partitions each scanned past the 2.56T threshold, ~9 days on mathh/house1; runner-up 2209805007189562893228030 at 1,607,917,458,042 / 2,903,162,347,272 |
| a(26) | 21381728990849390313328992 | 1,803,801,456,180 and 11,975,559,503,988 | minimizer/sort pipeline over 21.1T digits of text on house1, 2026-09-10/11: scan 20:42, sort 1d 05:27, verify 1:20; exhaustive, so this is the earliest; runner-up 95798890137711775569397580 at 3,905,852,113,873 / 15,807,462,740,009 |
| a(27) | 711821262143976465504520010 | 20,980,082,470,081 and 37,428,859,010,347 | minimizer/sort pipeline on mathg over the first 67.1T digits of the Google 100T ycd set (intermediate pass, 2026-10-11/13: scan 1d 03:13 for the resumed part, sort 1d 02:10, streaming verify 16:23); exhaustive to 67.1T, so this is the earliest; exactly two 27-digit repeats in that range (2.25 expected), no 28-digit one; runner-up 372320849517056767032639188 at 18,022,508,570,764 / 41,808,271,230,506; both positions of the term pifind-confirmed with differing neighbours on both sides (…832[term]364… and …747[term]424…). The second pass found a(28) (next row) |
| a(28) | 8210743259261319996337585126 | 38,799,937,093,171 and 89,693,177,626,569 | second pass on mathg over the first 90.1T digits (2026-10-14/17: sort 1d 13:48, streaming verify 21:17 over 54.4M candidate pairs); the only repeat of >= 28 digits in that range, so final; both positions pifind-confirmed with differing neighbours on both sides (…609[term]500… and …011[term]492…). The final pass over the full 100T (2026-10-20) re-confirmed both terms and found no 29-digit repeat: a(29) > the first 10^14 digits |

Both found positions were confirmed independently with `pifind` on the raw
digit file.  The birthday model behind the confidence figures: the expected
number of n-digit repeats within N digits is N²/(2·10^n), so the chance that
a(n)'s second occurrence lies within N is 1 − exp(−N²/(2·10^n)).

## Digit sources (all tools)

`-p` (or piself's file argument) takes a comma-separated list of files and/or
directories, read as one continuous digit stream.  Two formats are auto-detected
per file:

* **Text** - `3.14159...`; the leading `3.` is skipped and newlines/spaces are
  ignored.  Continuation files must be raw digits (a second file starting with
  `3.` is rejected).  Files are read in the order given.
* **y-cruncher `.ycd`** (`#Compressed Digit File`, v1.0.0/1.1.0, base 10) - read
  natively, no conversion needed.  Each file is block `BlockID` of `Blocksize`
  digits; a directory contributes every `*.ycd` inside it.  Files are ordered by
  `BlockID` (command-line order does not matter), must be contiguous and share a
  `Blocksize`, and a set may start at any block - positions are then absolute
  (block *b* starts at position *b*·Blocksize+1), so a single 100B block from the
  middle of a set scans correctly on its own.  Digits are bounded by the header,
  never by file size, so the padded tail of a block never leaks in.  When block 0
  is present the first word is checked against the known digits of pi (and a
  stream that carries the integer `3` at offset 0 is detected); otherwise the
  offset-0-after-the-point convention is assumed and the banner says so.

  ycd is **0.42 bytes/digit** (19 digits per little-endian 64-bit word) versus 1
  byte/digit as text - 2.4x less I/O per pass, which matters more than anything
  else on a network-mounted 20T-digit set.  Words are decoded with an
  ILP-friendly split (two constant divisions, then two-digit table lookups)
  and, on machines with 8+ CPUs, in parallel by a small pool (3 helper threads +
  the reader; override with `PI_DECODE_THREADS=N`), so the reader stage delivers
  ~900M digits/s and is never the pass's bottleneck.

Positions are 1-based from the first digit after the decimal point (OEIS
convention) in every tool and both formats.  Size arguments take suffixes
(`512M`, `64G`; digit counts `10B`, `1T`, `all`); status lines update in place on a
terminal and log one line per interval when redirected; Ctrl-C stops cleanly with
statistics and flushed output.  Every tool prints a `source format` line
describing what it opened (format, files/blocks, position range).

## Pass 1: pibloom (bloom-filter candidate finder)

    ./pibloom -p pi-10b.txt -l 19 -b 8G -f 1 [-B] [-n 10B] [-o candidates.txt]

| option | meaning |
|---|---|
| `-p SRC` | text file(s) or `.ycd` file(s)/directories, comma-separated (see *Digit sources*) |
| `-l N` | sequence length, 1..38 |
| `-b SIZE` | bloom size in bytes, `1M`..`16T` (1024-based: `512M`, `64G`, `3.5T`) |
| `-n COUNT` | digits to scan: `500M`, `10B`, `1T`, `all` (default all) |
| `-f SPEC` | only test windows whose 1-3 digit prefix is SPEC: a value (`3`, `24`), an inclusive range (`0-4`, `10-15`, `05-09`, `334-666`), or **`K/N`** = the K-th (1-based) of N equal partitions: `-f 2/20` = `[05-09]`, `-f 1/10` = `[0]`, `-f 2/3` = `[333-665]`. K/N resolves to the coarsest prefix length that divides N exactly, else to 3 digits (equal to within 0.1%). The banner shows the resolved range and its percentage |
| `-B` | blocked bloom: 4 bits in one cache line. ~1.7x faster, ~2x more spurious candidates |
| `-o FILE` | candidate file (default `candidates_L<len>_N<count>[_F<d>].txt`) |
| `-P SECS` | progress interval (default 30) |
| `-c SIZE` | read chunk size (default 64M) |
| `-N` | don't pre-fault the bloom memory |
| `-T` (pibloomt) | dry run: no bloom, nothing inserted; measures source + pipeline throughput |

Before scanning it prints the expected fill and false-positive rate for the chosen size so a
too-small table is obvious up front (warns above 50% fill, refuses > physical RAM).
Rule of thumb: bits per insertion ~ 20-70. With `-f`, insertions = digits/10, e.g. 1T digits with
`-f` = 100G insertions → `-b 512G` gives 41 bits/insert, fill ~9%, FP ~0.007% (~7M candidates).

Output lines are `<digits>:<position>` (position = 1-based index after the decimal point,
the same convention as OEIS and the old tools); `#` lines are metadata.

On completion it reports windows scanned/tested, candidates, rate, peak RSS, bits set
(tracked exactly during the run and re-verified with a full popcount), fill vs. theoretical fill
(ratio ≈ 1.0 means the hashes are behaving), and the false-positive rate.

### Hashing
The window is encoded injectively as a 128-bit key (`lo` = last 19 digits as an integer,
`hi` = the preceding digits), kept up to date with O(1) rolling arithmetic, then mixed with
splitmix64 into two 64-bit hashes and expanded to 4 bit positions by double hashing with a
division-free range reduction (works for any table size, not just powers of two). The same
code handles every length 1..38 with no per-length hash functions; measured fill matches
theory to 4 decimals. Bit lookups are software-prefetched 32 windows ahead so the
random DRAM accesses overlap instead of serialising.

## Pass 1, multithreaded: pibloomt

    ./pibloomt -p pi-10b.txt -l 20 -b 16G [-f 8] [-B] [-t 30] ...

Same options and output format as `pibloom` (plus `-t N`, worker threads, default
10, up to 256), but 1 reader thread + N worker threads sharing one bloom filter with
atomic (relaxed `fetch_or`) bit test-and-set.

Work is partitioned by digit *value*, never by file region: the three digits right
after the `-f` prefix form a number v in 0..999 and worker w owns the windows with
v in [w·1000/N, (w+1)·1000/N).  With `-t 10` that is exactly "split by the next
digit", with `-t 100` the next two; any N balances to within 0.1%.  Each worker
scans every chunk with a 16-lane SIMD prefilter (per-byte range tests on the prefix
digits and the leading digits of v - a superset test) and runs the exact check only
on lanes that pass, so scanning costs tens of ms per 64 MB chunk per worker and the
file is read and decoded once.  `-l` must be at least the prefix length + 3.

A campaign of N equal partitions is therefore `-f 1/N` ... `-f N/N` (each run gets
its own candidate file, `pisearch` auto-detects each range); the union covers every
window exactly once, with no range arithmetic to get wrong.

Why this is safe: both occurrences of any given window share the same prefix and
the same v, so they always land on the *same* worker, which sees them in file order
- a true repeat can never be missed to thread interleaving.  Only the few spurious
(false-positive) candidates can differ from a single-threaded run; `pisearch`
verifies exactly either way.

When to raise `-t`: a huge bloom is memory-latency-bound and throughput scales
with the number of independent miss chains in flight.  Measured on a 32-CPU box:
a DRAM-resident table went 45 -> 68 -> 85M tested/s at `-t 10/16/24` (near-linear);
a 3.42 TiB table in Optane Memory Mode went 18 -> ~26M/s from 10 to 24 workers and
then flattens, because the PMem DIMMs' internal concurrency is the ceiling (~26M
random line accesses/s).  On a machine with fewer cores than workers it only adds
contention.  Before the SIMD scanner (v1.0.0) the workers' `memchr` restarts on a
10%-dense digit capped a filtered pass at ~215M digits/s regardless of `-t`; that
is gone.

Validated: `-f 1` L=19 on 10B digits gives the identical a(19); unfiltered L=12
runs on 1B digits with `-t 1`, `10`, `16`, `30` and `100` each produced a verified
repeat set byte-identical to the single-threaded tool (499,299 repeats,
a(12)=756130190263 matches OEIS), with per-worker balance within 0.1%.  On this laptop it is
~2x pibloom (memory-bandwidth-bound); on big-RAM machines where the table dwarfs the
caches the latency hiding across 10 threads should scale further.

## Pass 2: pisearch (exact check)

    ./pisearch -p pi-10b.txt -l 19 -c candidates.txt [-n 10B] [-o results.txt] [-1]

| option | meaning |
|---|---|
| `-p SRC` | text or `.ycd` source(s), comma-separated (see *Digit sources*) |
| `-l N` | sequence length (must match the candidate file) |
| `-c FILES` | candidate file(s) from pibloom/pibloomt (`digits:pos` lines, `#` comments); repeat `-c` or give a comma list to verify several partitions in **one** pass over the digits (the table is the union, the auto filter the union range) |
| `-n COUNT` | digits to scan (default all) |
| `-f X` | test only windows whose 1-3 digit prefix is a value, range or `K/N` (`3`, `24`, `0-4`, `10-15`, `2/20`); `auto` (default) uses the tightest range covering every candidate (up to 3 digits); `none` disables |
| `-o FILE` | results file (default `results_L<len>.txt`) |
| `-1` | stop at the first repeat found |
| `-P SECS` | progress interval (default 30) |
| `-C SIZE` | read chunk size (default 64M) |

Startup shows progress for each phase (counting the candidate file, pre-faulting
the table, loading); the scan status line overwrites itself on a terminal.

Loads the candidates into an open-addressing hash table (dedups, validates every line),
rescans pi, records the first occurrence of each candidate and reports every second
occurrence. The filter prefix range is detected automatically from the candidate file. A small
bitmap prefilter rejects >99.8% of windows before touching the table. `-1` stops at the
first repeat found.

Results file: `<digits>:<first>:<second>`. The summary names the repeat with the
**earliest second occurrence** (that is a(n)) and, if several, lists them all and the
numerically smallest. Leading zeros are preserved and flagged.

Both programs: Ctrl-C prints the statistics gathered so far and flushes output (a second
Ctrl-C hard-exits); all file/allocation/parse errors are fatal with a clear message; a
pisearch run that saw fewer digits than pibloom warns about never-seen candidates.

## Minimizer/sort repeat finder: pimatchscan, pimatchsort, pimatchverify

An alternative to the bloom passes that reads pi **once** and moves the work to
scratch disks.  For every window of w consecutive k-mers, `pimatchscan` keeps the
k-mer with the smallest random rank (the *minimizer*) and writes a 14-byte record
(k-mer value, position) into one of P partition files chosen by a hash of the
value.  Two identical strings of length >= **L = k + w − 1** contain the same
window of k-mers, hence the same minimizer, hence equal keys in the same
partition - so every repeat of at least L digits is found; shorter ones only by
luck.  With the default k = 19 the key is the k-mer itself (exact, no hash
collisions), and about 2/(w+1) of positions produce a record.

    ./pimatchscan   -p /data/pi_ycd -d /scratch/run26 -L 26 -P 128 -t 24
    ./pimatchsort   -d /scratch/run26 -m 900G -t 24
    ./pimatchverify -d /scratch/run26

**pimatchscan** (pass 1): `-p` source (text or ycd, as everywhere), `-d` scratch
dir or comma-separated list of dirs (see below), `-L` guaranteed length (`-k`
1..19 [19], `-w` derived), `-n` digits, `-P` partitions (size them to <= 30% of
the sorting machine's RAM budget, i.e. a third of `-m`; small values make small
files for tests), `-H K/R` hash-range pass (see below), `-t` workers, `-B` write block per partition [4M] - writes
are buffered and never synced except at checkpoints - `-C` checkpoint seconds
[600], `-R` resume, `-f` overwrite, `-T` dry run (count records, write nothing),
`-I` progress, `-c` chunk, `-F` follow mode (`-W` poll interval: wait at the
end of the source for new complete blocks and continue; `kill -USR1 <pid>`
ends the wait and finishes).  The banner states the guarantee, the sampling
fraction, expected records and scratch bytes per partition, the RAM pimatchsort
will need, expected false pairs, the scratch write rate per 100M digits/s of
source, and free space (refuses to start if the scratch will not fit).
Checkpoints record the resume position and every partition's length; `-R`
truncates and continues (duplicate records around chunk/resume boundaries are
dropped by the sort).  Pipeline: reader thread -> chunk ring -> workers (rolling
k-mer value, random rank, monotonic-deque sliding minimum, O(1)/digit).

**Multi-directory scratch and hash-range passes.**  `-d /a,/b,/c` spreads the
partition files over several directories (different pools, mounts or NFS
exports) in proportion to their free space at scan start, with a 5% margin; the
first directory is the *primary* and holds the manifest, checkpoint, candidate
files and results, and the manifest records which partitions live where, so
`pimatchsort -d /a` and `pimatchverify -d /a` find everything (the full list is
accepted there too and ignored beyond the first entry).  The dry run `-T` prints
the layout.  When even the whole set cannot hold the records, `-H K/R` runs the
scan as R independent hash-range passes: the partition hash is spread over R x P
global partitions and pass K writes only its P of them, so each pass produces
1/R of the records (and of the false pairs) and every repeat lands wholly inside
one pass (both occurrences share the key, hence the hash).  Sort and verify each
pass as usual (pass K's files are identical in content to partitions (K-1)P ..
KP-1 of a single R x P scan); the answer is the earliest second occurrence over
the R matches.txt files.  `pimatchsort -D` deletes each partition file once its
candidates are written, so the next pass can reuse the same space; give every
pass its own primary directory (e.g. `/scratch/a27/p1`, `/scratch/a27/p2`).

**pimatchsort** (pass 2): loads each partition into RAM, radix sorts the
records by key (a parallel 16-bit most-significant scatter, then each bucket
sorted in cache) (`-t` threads, `-m` RAM budget [half of physical] for
three buffers: sort source, sort destination and the next partition being
loaded; a partition larger than a third of the budget is sorted in sub-passes
that re-read the file keeping one hash slice each), and writes every key seen
at >= 2 distinct positions as a candidate group `key pos1 pos2 ...` to
`cand_NNNN.txt` with a `.done` marker (`-R` skips finished partitions, also
those whose file `-D` already deleted); `candidates.txt` is the concatenation.  A loader thread reads the next unit
(partition or sub-pass) straight from disk into the free buffer while the main
thread sorts and emits the current one, so disk and sort time overlap; the
per-partition status line shows both (`load Ns sort Ns`) and the MB/s figure
is the combined throughput of this run.

**pimatchverify** (pass 3): reads the groups, collects the digits around every
candidate position (`-E` context either side [100]) in one streaming pass over pi
- or by seeking with `-S` - and extends every pair to its full common length.
Seek mode reads only each snippet's bytes with `pread()` from `-j` parallel
threads [32] (no reopen, readahead or prefetcher per seek), so a disk array
delivers its aggregate random-read IOPS: use it whenever the candidate set is
much smaller than the source (millions of positions against terabytes); raise
`-j` to 64-128 on a wide array or NFS, and fall back to streaming (one
sequential pass at the source's read rate) only when the positions are dense.  Repeats of at least `-L` [the scan's L] are written
as `len pos1 pos2 digits` sorted by second occurrence, and the summary lists the
earliest second occurrence for every length the run covers: those are the a(n)
candidates, e.g. one L=14 run over 1B digits reports a(14)..a(17).  Pairs whose
match is shorter than L are the "false pairs" the banner predicted.

### Scratch pool and calibration (house1)

The scratch pool is 12 x 18 TB Exos as **2 x raidz1** on ZFS (`ashift=12`,
`recordsize=1M`, `compression=off`, `atime=off`, `logbias=throughput`, ARC capped
at 64 GB), ~160 TB usable, ~2.5 GB/s streaming.  A SLOG, special vdev or L2ARC
buys nothing for this workload (large sequential appends, no sync writes, every
byte read once); the one place SSDs would matter is holding the ycd *source*.
Scratch is regenerable, so raidz1 is the balance between a stripe (one dead
disk = restart) and raidz2.

Calibration on 200B digits of the local text source (`-P 512 -t 16 -B 16M`):

| step | result |
|---|---|
| pimatchscan | 282M digits/s (source read 283 MB/s = the limiter), 878 MB/s of records written (1.09 GB/s on the pool with parity), records exactly 22.22% = 2/9 of positions, 579 GiB in 512 partitions of 1.13 GiB each, RSS 27 GiB |
| pimatchsort | 17:53 for 579 GiB (579 MB/s with v1.3, where load and sort did not overlap; v1.4 overlaps them), 301 candidate pairs, 2,323 boundary duplicates dropped |
| pimatchverify -S | 14 s; all 301 pairs shorter than 26 (expected: 200B digits has a 0.02% chance of a 26-digit repeat) |

Projection for the full 21.1T digits (88% confidence for a(26)): pass 1 ~21 h,
66 TB of scratch (512 x ~128 GB; `-m 400G` on the 500 GB machine = 3 x 133 GiB
buffers, enough for one pass per partition), pass 2 ~32 h at the v1.3 sort rate
(v1.4's overlapped loading brings it toward the slower of the pool read rate and
the sort rate), pass 3 minutes.  The a(26) run:

    zfs create scratch/a26 && chown jbs:jbs /scratch/a26
    nohup ./pimatchscan -p /bigoutput/pi-20t.txt -d /scratch/a26 -L 26 -P 512 -t 16 -B 16M -C 900 > scan26.log 2>&1 &
    nohup ./pimatchsort -d /scratch/a26 -m 400G -t 16 > sort26.log 2>&1 &
    ./pimatchverify -d /scratch/a26 -S -j 64

Both long passes resume with `-R` after an interruption.  The verify summary's
`n=26` line (and `n=27`... for longer repeats found along the way) is the answer.

The a(27) run moved to a machine with ~840 TB of scratch (next section), so
it is a single pass without `-H`; the hash-range passes remain available for a
set that does not hold the records (each pass needs its own primary directory,
`pimatchsort -D` frees the space between passes, and the answer is the earliest
`n=27` line over the passes' `matches.txt` files).

Validation: L=14 (k=12) over 1B digits reproduces a(14)-a(17) exactly, and every
one of the 5,282 distinct 14-digit repeats found by pibloom+pisearch is covered by
a maximal match (the window counts agree exactly); ycd and text sources give
identical output; an interrupted + resumed scan, a sub-pass sort, a resumed sort
and seek-mode verify all give identical results.  Throughput on a laptop: scan
323M digits/s writing 2.3 GB/s of records; the whole 1B-digit run takes ~10 s.
Scaling (90% confidence, sampled 18-22%): a(26) ≈ 55-66 TB of scratch, a(27) ≈
170-200 TB; scratch write bandwidth, not the source, is the pass-1 limiter.

## The a(27) run (mathg)

### Machine

| | |
|---|---|
| host | mathg (10.1.30.26), Ubuntu 24.04.5, kernel 6.8, 32 cores, **1.5 TB RAM**, OpenZFS 2.2.2 |
| storage | two SAS enclosures ("ARRAY-A", "ARRAY-B") of **42 x 14 TB** HGST/Oracle drives each (`W7214A520ORA014T`, formatted 4Kn), on one HBA through one expander pair per enclosure; 4 x 1.9 TB NVMe left out of the pools on purpose |
| source | the Google **pi100t** y-cruncher set, `Pi - Dec - Chudnovsky - <N>.ycd`, 1,000 blocks of 100 billion digits (42,105,266,176 bytes each), on another server, mounted at `/mnt/mstore/ycd` over 100 GbE: NFS 4.2, `rsize=wsize=1048576`, `nconnect=8`, `hard`, `noatime`; readahead 16-64 MB.  Being downloaded at ~60 blocks/day (577 present on 2026-10-09) |
| tools | `~/piutils`, built from this directory with `make`, **v1.8.0** |

### Pools

One pool per enclosure, **6 x raidz2 of 7 drives** (30 data drives, 535 TB
raw, 356 TiB usable each, 712 TiB together), created from `/dev/disk/by-id`
WWN paths by `~/a27_zpool_create.sh` (generated from the enclosure's slot
list and cross-checked against the kernel's by-id links; every drive group is
annotated with shelf, slot, device and serial so a failed drive maps to a bay)
after `~/a27_zfs_setup.sh` installed ZFS and capped the ARC:

    zpool create -o ashift=12 -O recordsize=1M -O compression=off -O atime=off \
        -O xattr=sa -O logbias=throughput -O mountpoint=/scratchA scratchA \
        raidz2 <7 WWNs> raidz2 <7 WWNs> ... (6 groups)        # likewise scratchB
    zfs create -o mountpoint=/scratchA/a27 scratchA/a27        # likewise scratchB/a27
    options zfs zfs_arc_max=68719476736                        # /etc/modprobe.d/zfs.conf
    options zfs zfs_dirty_data_max=34359738368 zfs_dirty_data_max_max=68719476736

raidz2 rather than raidz1 because the space is 2.5x what the run needs, the
drives are used, and a 14 TB resilver under this write load takes more than a
day.  Two pools rather than one so an enclosure or expander fault costs half
the partitions.  No log, cache or special vdevs: the workload is large
sequential writes followed by large sequential reads, every byte read once
(a special vdev would only add a device the whole pool depends on, and an
L2ARC would index data that is never read twice).  The dirty-data limit was
raised from the default 4 GB; it made no measurable difference (see rates).

During pool creation one drive (ARRAY-A rear slot 11, serial 9JGXXWST) threw
SAS link errors - `Nak received`, `Unaligned partial completion` - and ZFS
marked it `UNAVAIL (invalid label)`.  Its expander phy showed ~1e9 invalid
dwords and 24 reset problems, climbing ~90,000/s while idle; every other phy
was clean.  Reseating the drive stopped it and ZFS brought the drive back
online by itself.  The HBA later re-enumerated (host3 -> host11), so the
counter to watch is now:

    cat /sys/class/sas_phy/phy-11:3:11/invalid_dword_count    # must stay at 963925086
    zpool status -x

### Parameters

| | value | why |
|---|---|---|
| `-L 27 -k 19` | w = 9, density 2/(w+1) = 20% | exact 19-digit keys; every repeat >= 27 digits found, longer ones reported too |
| `-P 1024` | ~273 GB per partition at 100T digits | must fit a third of the sort budget; 1024 streams write slower than 64 (below) but that no longer matters in follow mode |
| `-t 24` | 24 workers + reader + 3 decode helpers | 32 cores; the dry run showed workers are not the limit |
| `-B 16M` | 16 GiB of write buffers | 64M was slower (573 vs 677M digits/s) |
| `-C 900` | checkpoint every 15 min | |
| `-F -n 100T` | follow the download, stop at 100T digits | `kill -USR1 <pid>` ends the wait early; Ctrl-C checkpoints for `-R -F` |
| `-d /scratchA/a27,/scratchB/a27` | 512 partitions per pool | split by free space; primary = scratchA |
| sort `-m 1200G -t 24 -j 8` | 3 x 400 GB buffers, 8 read streams | one pass per partition; 8 streams reach the pool's single-file ceiling |
| verify, streaming (no `-S`) | ~120M positions | one sequential pass over the source (~20 h); seek mode over this NFS mount measured only ~280 snippets/s with 128 threads, which would be days for 60M false pairs |

Records: 100T x 20% x 14 B = **280 TB** (255 TiB); 712 TiB free.

### Measured on mathg (2026-10-09)

| what | rate |
|---|---|
| source, one stream over NFS (pifind) | 1,392M digits/s = 590 MB/s of ycd |
| pimatchscan dry run `-T -P 1024 -t 24` | 1,273M digits/s (3.56 GB/s of records would be written) |
| pimatchscan writing, P=1024 | 677-768M digits/s, 1.9-2.1 GB/s of records; identical before and after the dirty-data change |
| pimatchscan writing, P=64 | 916M digits/s, 2.6 GB/s |
| pimatchsort load, 44 GB partitions | 15-16 s = 2.7 GB/s from one pool with 8 streams (16/32 streams: no gain; 16 files at once from both pools: 4.6 GB/s) |
| pimatchsort sort + emit, 44 GB partitions | 29-31 s with the 4-pass LSD sort and serial emission; 26-27 s with the MSD sort; 21-22 s with parallel emission (order check on) -> **1.9 GB/s** overall |
| SAS phy-11:3:11 under full write load | no new errors |

### Rehearsal on known terms (2026-10-10)

With the real scan paused, the whole chain was run on known ground with the
a(27) parameters (P=1024, both pools, `-m 1200G -t 24 -j 8`, v1.8.0):

| run | source | found | checks |
|---|---|---|---|
| A: L=18, k=17 | first 100B digits (symlinks to blocks 0-11) | a(18) = 013724950651727463 at 378,355,223 / 1,982,424,643; a(19) at 4,750,253,204 / 8,858,170,606; a(20) = 84756845106452435773 at 15,494,062,638 / 17,601,613,331; a(21) = 585270898631522188621 at 5,644,388,308 / 69,658,148,238 | all eight positions confirmed by pifind; scan 4:07 (403M digits/s, 3.8 GB/s written), sort 10:23 (1.5 GB/s), verify < 1 s |
| B: L=20, k=19, follow mode | 12 blocks, then blocks 12-14 linked in while it waited; `-n 1.5T` | a(20), a(21) as above; a(22) = 2761994111668451704865 at 73,134,869,029 / 122,027,419,722; a(23) = 64722721994615606186022 at 2,806,926,756 / 486,503,740,533; a(24) = 307680366924568801265656 at 720,433,323,463 / 1,024,968,002,034 | all ten positions confirmed by pifind; the scan waited at 1.2T, resumed on the new blocks within two minutes and stopped itself at 1.5T; 1.0T records (14 TB) sorted in ~1:40 at **2.4 GB/s**; verify 6 min for 121,714 seek reads over NFS = **280/s** |

Everything matched the OEIS, including a(18)'s leading zero and the ordering
by second occurrence (a(21) and a(23) first occur long before a(20)).  The one
surprise was the seek-mode verify over NFS: 280 snippets/s is a fifth of
house1's local pools, and a(27) will have ~60M false pairs (3N²/2·10^19 with
N = 2x10^13 records), so pass 3 uses the streaming collector instead.

### Timeline and commands

The download is the schedule: the scan needs only ~70M digits/s to keep pace
with 60 blocks/day, and it does ~750M.  Expected: all 1,000 blocks around
2026-10-16/17, the scan ending within an hour of the last block, pass 2 about
1.4 days at the 2.4 GB/s measured in the rehearsal, pass 3 about a day (a
sequential read of the 100T digits collecting ~120M snippets, 26 GB in RAM).

    # pass 1 (started 2026-10-09 23:55; PAUSED 2026-10-10 at 579.2B digits, checkpoint written)
    nohup ./pimatchscan -p /mnt/mstore/ycd -n 100T -d /scratchA/a27,/scratchB/a27 \
        -L 27 -P 1024 -t 24 -B 16M -C 900 -F -I 60 > scan27.log 2>&1 &
    # resume after a pause: same options plus -R, appending to the log
    nohup ./pimatchscan -p /mnt/mstore/ycd -n 100T -d /scratchA/a27,/scratchB/a27 \
        -L 27 -P 1024 -t 24 -B 16M -C 900 -F -I 60 -R >> scan27.log 2>&1 &
    kill -USR1 <pid>          # optional: stop waiting for blocks and finish now
    # pass 2, then pass 3 (streaming: the 60M expected false pairs are too many for seeks over NFS)
    nohup ./pimatchsort -d /scratchA/a27 -m 1200G -t 24 -j 8 > sort27.log 2>&1 &
    nohup ./pimatchverify -d /scratchA/a27 > verify27.log 2>&1 &

The verify summary's `n=27` line is a(27); an `n=28` line, if present, is
a(28) with the same certainty, because the scan is exhaustive over the range.

## Utility: pifind

    ./pifind -p pi-10b.txt 1350168131352524443 84756845106452435773
    ./pifind -p /data/pi_ycd_dir -s 100B 5528194976825473781      # ycd set, seek to 100B
    Match 1 at position 4,750,253,204:  ...741<u>1350168131352524443</u>181...
    Match 2 at position 8,858,170,606:  ...593<u>1350168131352524443</u>778...

Prints every occurrence of one or more digit strings (1..30 digits each, up to 64
numbers, leading zeros allowed) - all searched in a single pass over the file - with
3 digits of context each side; the match itself is underlined (ANSI) on a terminal,
`[bracketed]` when piped.  `^` / `$` mark the start / end of the file when there is
less than 3 digits of context.  `-n` limits the scan, `-s` skips to an absolute position before
searching (`-s 1T` seeks instantly on `.ycd` and pure-digit text, across file/block
boundaries, and falls back to a counting skip if a text file contains newlines;
reported positions stay absolute), `-m` caps how many matches are
printed per number (default 1000; counting always continues), `-c` sets the read
chunk size.  With multiple numbers
each match line is labeled `Match N of <number>`, and matches are grouped per number
within each 64MB read chunk rather than globally position-sorted.  Runs at ~700M digits/s (memmem).
A live status line (%% done, digits searched, rate, ETA) ticks on stderr when run in a
terminal.  Exit status 0 = every number found at least once, 1 otherwise (missing
numbers are flagged NOT FOUND in the summary).

## Utility: piself (self-locating numbers and digit records)

    ./piself -p SOURCE [-t 16] [-c 256M] [-n 1T] [-s POS] [-o hits.txt] [-R records.txt] [checks]

One multithreaded pass computes 58 OEIS sequences: 13 "hit" sequences (a
number found at the position it names) and 45 "record" sequences (first
occurrences of runs, prefixes and doubled blocks, digit counts, and the numbers
missing from the first 10^n digits). Two dense ones (A153225/6) are opt-in with
`-m`. With no check flags everything except `-m` runs.
[piselfrecords.md](piselfrecords.md) has the current OEIS records, our new
terms and what it takes to extend each sequence.

Every check is a function of absolute position, so a reader thread cuts the
digits into chunks (`-c` digits each, default 16M) and `-t` workers (default
min(8, CPUs)) scan them independently. The main thread prints each chunk's hits
in position order and merges the record summaries in chunk order, joining runs
that cross chunk boundaries. The output is the same for any `-t` and `-c`.

**Hit sequences.** The sliding family: the window at after-decimal position p
spells p+d.

| flag | label | rule | OEIS |
|---|---|---|---|
| `-0` (= `-d -1`) | `0-based` | k at position k, first decimal = position 0 | [A064810](https://oeis.org/A064810) |
| `-1` (= `-d 0`) | `1-based` | k at position k, first decimal = position 1 | [A057680](https://oeis.org/A057680) |
| `-3` (= `-d 1`) | `3-first` | k at digit k, the leading 3 = digit 1 | [A057679](https://oeis.org/A057679) |
| `-d 2` | `k-2` | k at position k-2 (the 3 and the point count) | [A153220](https://oeis.org/A153220) |
| `-d 3` / `-d 4` / `-d 5` | `k-3` ... | k at after-decimal position k-3, k-4, k-5 | [A153221](https://oeis.org/A153221), [A153223](https://oeis.org/A153223), [A153224](https://oeis.org/A153224) |
| `-r 0` / `-r 1` | `rev-1-based` / `rev-3-first` | k's digit reversal at k (after the point / 3 first) | [A366831](https://oeis.org/A366831), [A366830](https://oeis.org/A366830) |
| `-x 2` / `-x 3` | `2k` / `3k` | k at position 2k / 3k | [A153227](https://oeis.org/A153227), [A153228](https://oeis.org/A153228) |
| `--pithy` | `pithy` / `pithy-3` | the k-th m-tuple is the m-digit k (after the point / 3 first) | [A109513](https://oeis.org/A109513), [A109514](https://oeis.org/A109514) |
| `-m 100` / `-m 1000` | `mod-100` ... | k mod 100 / mod 1000 at position k (dense, opt-in) | [A153225](https://oeis.org/A153225), [A153226](https://oeis.org/A153226) |

`-d`, `-r`, `-x` and `-m` take any value (comma lists; `-d`/`-r` may be negative).
Workers prefilter on two digits. Over a stretch where every target number has
the same length and the same two leading digits, a window can only match if it
carries those two digits: at its start, or at its end for the reversed family.
So about 1% of candidates are compared in full. `--slow` tests every candidate
directly, as a self-check.

**Record sequences** (`--runs`, `--prefix`, `--counts`, `--doubles`,
`--missing`, or `--records` for all five):

* **Runs of equal digits:**
  - Any digit, counting the 3 as index 1: A049523 (exactly n), A049522 (at
    least n), A084144/A084145 (their digits), A084073 (record-breaking runs).
  - Per digit, after the point: at least n is A050279 (0), A035117 (1),
    A050281-A050287 (2-8) and A048940 (9); exactly n is A096764 (0) and
    A096755-A096763 (1-9).
* **Prefixes:** the second occurrence of pi's own first n digits (A081876,
  A065593) and of its first n digits after the point, 1415926535... (A323036);
  the first occurrence of e's first n digits (A090898) and of 1,2,...,n
  concatenated (A121280, A068987).
* **Digit counts** in the first 10^n digits: A099291-A099300.
* **Doubled blocks:** the first n-digit block followed at once by itself,
  such as 209209 (A287994 its position, A290977 the block). The block may not
  start with 0; the summary notes when one with a leading 0 comes first. Each
  worker tests candidate pairs right to left, so a mismatch at digit t rules
  out every start up to t.
* **Missing numbers:** the smallest number (A228988) and the largest n-digit
  number (A260627) that do not occur in the first 10^n digits. Workers set
  bits in shared bitmaps, so the scan must start at position 1. The bitmaps
  cover 10^(n-2) .. 10^(n-2) + 2^20 for A228988 (every smaller number occurs,
  because A036903(n-2) < 10^n) and the top 2^16 n-digit numbers for A260627.
  From n = 9 on, only windows shaped like those ranges (1, zeros, 7 digits;
  or a run of 9s) are looked at. A term is reported only when its range holds
  a missing number.

Terms found beyond position 10^9 are printed as `TERM (Axxxxxx): a(n) = ...`
lines as they are found. At the end, a summary lists every sequence with its
terms (plain numbers, ready for an OEIS data line), the first missing term, and
any later terms. `-R FILE` gets every term as found, then the summary.

**Starting mid-stream.** `-s POS` starts at any position, to resume a run or
split one across machines; a ycd set without block 0 also starts at its first
block. Hits are exact. Record sequences then report first occurrences within
the scanned range. Digit counts cover the range and print with their
positions, so a continuation run's counts can be added to an earlier run's
totals.

**Speed.**
* One thread: about 0.9G digits/s with the hit checks alone, 0.5G with
  everything (M4 Max).
* M4 Max, 8 threads, ycd source: 3.6G/s, limited by the reader.
* house1, 16 threads, `-c 256M`: 2.4G/s with the 1.9.0 families; the reader
  alone does 3.0G/s. With 1.10.0's 58 sequences: 1.76G/s; `--prefix` alone
  2.9G/s; `--doubles --missing --prefix` 2.2G/s (100T in about 12.7 h).

The reader thread decodes straight into the workers' slot buffers.

**Validation.**
* **Old engine:** byte-identical output to the 1.8 single-loop engine on 16
  reference cases, for every `-t` and for chunks as small as 1K.
* **Fast against slow:** the prefilter equals `--slow` on 156 synthetic files
  with 12,722 planted hits at positions up to 4x10^18, using
  `PISELF_TEST_BASE=N`. That test hook treats a file's first digit as position
  N.
* **Records against brute force:** about 5,800 brute-force terms, each checked
  under 6 thread/chunk configurations.
* **OEIS:** every OEIS term of the 53 default sequences below 10^12,
  reproduced on house1's ycd set.

Output file lines are `<label> <number> <OEIS>` (`-` when the convention has no
cataloged sequence); the file is flushed per chunk, so an interrupted run keeps
everything found so far, and the interrupt message prints the `-s` value that
continues it.

## Utility: pitable (last to appear, first to appear n times)

    ./pitable -p SOURCE (--last-prime N | --last-string N | --nth K) [-t 16] [-n N] [-b b-file] [-o terms.txt]

These answers depend on the order of the digits, not just on each position,
so pitable keeps a table of everything seen so far instead of piself's
independent per-chunk checks.

| mode | sequences |
|---|---|
| `--last-prime N` | of the N-digit primes, the one whose first appearance after the point is latest ([A076106](https://oeis.org/A076106)) and where it starts ([A076130](https://oeis.org/A076130)) |
| `--last-string N` | the last N-digit string to appear in 3.14159..., the 3 counting ([A032510](https://oeis.org/A032510)); where its first occurrence ends, after the point ([A036903](https://oeis.org/A036903)) or counting the 3 ([A080597](https://oeis.org/A080597)) |
| `--nth K` | the first K-digit string to appear n times, n = 1, 2, ... (the 3 counts, and so do overlapping appearances): [A096567](https://oeis.org/A096567) (K = 1), [A276992](https://oeis.org/A276992), [A276993](https://oeis.org/A276993), [A276686](https://oeis.org/A276686), [A277171](https://oeis.org/A277171), [A291599](https://oeis.org/A291599) (K = 2-6), [A291600](https://oeis.org/A291600) (K = 10) |

**`--last-*` runs in two phases.**
1. Phase 1 marks every window that starts in the first P1 digits in a bitmap:
   10^N bits for strings, and for primes 8 bits per 30 numbers (30 GB for
   N = 12). Any worker takes any chunk and sets bits atomically.
2. P1 = 10^N ln(count / 2x10^5) leaves about 2x10^5 candidates unmarked
   (12.0T for 12-digit primes). Only those can be last. For primes,
   Miller-Rabin picks out the primes among the unmarked values.
3. Phase 2 reads on from P1, checks each window against a hash filter of the
   candidates and records each one's first occurrence. Chunks are merged in
   order, and the scan stops when every candidate has appeared.

`-P` sets P1. If every candidate was seen in phase 1, the run says so rather
than guess.

**`--nth K`** counts every window. Up to K = 6 one thread does it in order.
From K = 7 the windows go in batches (`--batch`, default min(4G, RAM/128)):
* `-t` workers sort each chunk's windows into 10,000 buckets by their first
  four digits, keeping their order. Each bucket first gets a fixed share of
  the chunk's region (its mean plus 8 standard deviations), which saves a
  counting pass; if one fills up, as only non-random digits make it, the
  chunk is laid out again exactly.
* `--pool` threads (default `-t`) then count each bucket of the batch, in
  order, in its own slice of the table (2 MB for K = 10), while the workers
  sort the next batch into a second arena.
* A count that passes the highest level reached before the batch is a record.
  The earliest record for each level, over all buckets, is that term.

`--simple` uses the one-thread counter for any K, as a check. The scan stops
once `--levels` terms (default 10,000) are settled. Counts for K = 10 take 2
bytes each (20 GB); a count of 65,535, about 600T digits in, stops the run.
`PITABLE_VERBOSE=1` prints each batch's counting time.

**Speed.**
* M4 Max, 1B digits: `--last-prime 7` in under a second; `--nth` up to K = 6
  at about 800M digits/s in one thread; K = 7-9 batched at 0.8-1.6G digits/s.
* house1, Google ycd set: `--last-prime 10` in 2:04 (phase 1 at 1.7G digits/s,
  phase 2 at 2.2G/s); `--last-string 10` in 3:41 (phase 1 at 0.7G/s, since
  every window is marked); `--last-prime 12` in 4:25:06 (phase 1 to 12.03T at
  1.12G/s on average, starting near 0.7G/s while nearly every mark is new;
  phase 2 to 23.16T at 2.19G/s).
* house1, `--nth 10`: about 1.0G digits/s with `--batch 8G` (143 GB of keys),
  0.96G at 4G. Sorting and counting each take about half; more or fewer
  threads for either side, or one socket only, did not help (the machine is
  saturated: about 11 ns of work per window per core). The full A291600 run
  settled 10,000 terms after 93.88T digits, in 25:23 at 1.03G digits/s.

**Validation.**
* `--last-prime` and `--last-string`, N = 1..7: equal to OEIS on the 1B digits,
  from text and from ycd, with chunks down to 4K digits, and with `-P` placed
  just before, at and after the answer. N = 8..10 equal to OEIS on house1.
* `--nth`, K = 1..6: equal to every term of the OEIS b-files (32,373 terms for
  K = 1, 10,000 for K = 2; 1,000, 45, 37 and 1,171 for K = 3-6).
* `--nth`, K = 7..10: the batches equal `--simple` under six thread, chunk and
  batch settings, down to one 4K chunk per batch, with both layouts
  (`PITABLE_EXACT=1` forces the exact one), and on synthetic digits with long
  planted runs that overflow the fixed shares. K = 10 on 5G digits of the
  Google set; K = 10 also reproduces A291600's six OEIS terms.

## Performance notes (measured on the campaign machines)

* **I/O is the budget.** Every pass reads the whole digit set; the tools process
  700-900M digits/s from cache, so a pass is normally bound by the source.  The
  readers issue kernel readahead (`fadvise WILLNEED`) and additionally run a
  prefetch thread that keeps 8 chunks (512 MB) of the file in the page cache ahead
  of the consumer; the consumer waits for it rather than reading the disk itself, so
  the source sees exactly one sequential stream (two streams at different offsets
  make a spinning-disk array seek itself to a crawl) while the large reads keep
  several NFS requests in flight.  Set `PI_NO_PREFETCH=1` to disable it.  For NFS beyond that:
  `read_ahead_kb` on the mount's bdi (live, no remount), and `rsize=1048576,
  nconnect=8` (remount) - a single NFS TCP stream tends to plateau near 200 MB/s.
  ycd sources need 2.4x fewer bytes than text for the same digits.
* **Pass 1 on a 3.42 TiB bloom in Optane Memory Mode** (1 TiB DRAM cache, 4 TiB
  PMem): ~26M tested/s with `pibloomt -B -t 24` (18M at `-t 10`) versus 45-85M/s
  for a table that fits the DRAM cache - a real penalty, not a cliff, and it is
  the PMem's random-access ceiling, so more workers do not help past ~24.  With
  1/10 partitions of 20T digits the pass is Optane-bound (~22h at ~250M digits/s);
  with 1/20 partitions it is network-bound instead (~10h at ~570M digits/s) and
  the bloom sits at 12% fill with ~200M candidates per partition, so pass 2 is
  4x lighter - the two plans cost about the same pass-1 time (20 x 10h vs
  10 x 22h) but 1/20 is the better shape, especially with multi-file pass 2.
  Pre-faulting the 3.42 TiB table takes ~6 min at ~9.5 GiB/s with the parallel
  first-touch (was 28 min single-threaded); the banner shows the thread count and
  rate.  Random bloom access is Optane's worst case, so benchmark before
  committing a campaign to it.
* **Sizing rule:** spurious candidates scale as fill^4 integrated over the run.
  700 GiB / 400B inserts (23% fill) gave ~366M candidates; 1 TiB gives ~90M,
  1.5 TiB ~20M, 3.5 TiB ~1.5M.  Prefer a longer `-f` prefix (or a range) over a
  fuller table: 1T inserts into 3.5 TiB (`-f 20-24` on 20T digits) is 12% fill
  and ~70M candidates.
* **Pass 2 memory:** 40 bytes per hash-table slot at <= 50% load (so 80-160
  bytes per candidate, power-of-two sized) plus a prefilter bitmap of 64 bits per
  candidate capped at 8 GiB.  65M candidates ~ 11 GiB; 366M ~ 44 GiB; 1.5G ~ 170
  GiB.  The scan is a three-stage prefetch pipeline (hash -> prefilter bit ->
  table probe); it doubled throughput on a laptop and should gain more on servers
  with higher memory latency, typically making pass 2 disk-bound again.
* **Pass 2 across partitions:** `pisearch -c a,b,c` verifies several partitions in
  one read of the digits.  Reads are shared but tests are not (three 1/20
  partitions = 15% of windows), and pisearch is single-threaded at ~50-70M
  tests/s, so 3-4 partitions per run stays close to I/O-bound; once pass 1 has
  freed the RAM, several such runs can share the page cache concurrently.
* **Shortcut for later partitions:** once a repeat is known, the remaining
  partitions only need scanning to its second-occurrence position (`-n`), since
  any repeat that beats it has both occurrences before that point.

## Development history

What was built, in order, and why.  The changelog below has the per-version
detail; HANDOFF.md carries the current state for a fresh session.

1. **Bloom pipeline** (`pibloom`, `pisearch`): rewrite of the original
   `seqbuildbloom`/`sequsebloom`.  Pass 1 inserts every L-digit window's hash
   into a bloom filter and records windows that were already present as
   candidates; pass 2 re-reads pi with the candidates in an exact hash table
   and reports the genuine repeats.  Added: any table size from 1 MB to 16 TiB
   (Lemire fastrange, not power-of-two), splitmix64 mixing with double
   hashing (k = 4), a one-cache-line *blocked* variant (`-B`), candidate
   files with headers, banners with expected fill / false-positive /
   genuine-repeat estimates, in-place status lines with digits/s and MB/s.
2. **Prefix partitioning** (`-f`): a run can be restricted to windows whose
   first 1-3 digits match a value, a range (`10-15`) or a fraction (`3/20`),
   so a campaign splits into independent runs that each fit a bloom in RAM.
3. **Threads** (`pibloomt`): workers split the windows by the digits after the
   prefix; both occurrences of a repeat share prefix and partition digits, so
   they meet in the same worker and threading loses nothing.  A 16-lane SIMD
   range prefilter replaced per-digit `memchr` scans (the workers had capped
   filtered passes at ~215M digits/s regardless of disk speed); `-t` for the
   worker count; `-T` dry runs; parallel first-touch of multi-TiB tables (3.42
   TiB in 6 min instead of 28).
4. **Pass 2 pipeline**: `pisearch` takes several candidate files per read,
   keeps a prefilter bitmap in front of a 40-byte open-addressing table, and
   runs a three-stage software prefetch pipeline (hash -> bitmap -> table) that
   doubled its throughput on DRAM latency.
5. **Digit sources**: multiple files, directories, and native **y-cruncher
   `.ycd`** reading.  The format was established from a real block (text
   header ending in NUL, little-endian 64-bit words of 19 digits most
   significant first, files padded past the block's data, offset 0 = first
   digit after the point, verified at position 100,000,000,001).  The reader
   gained kernel readahead, a prefetch thread with single-stream gating (two
   readers at different offsets collapse a spinning-disk NFS export to 30-40
   MB/s), an ILP-friendly word decoder and a parallel decode pool.
6. **Utilities**: `pifind` (find numbers with context, seek with `-s`, CR
   status) and `piself` (self-locating numbers).
7. **a(25)** found with the bloom pipeline, ten first-digit partitions, with a
   3.42 TiB bloom in Optane Memory Mode on mathh (which turned out to cap at
   ~26M tested/s - PMem random access - versus 45-85M/s in DRAM).
8. **The pivot: minimizer / partition / sort** (`pimatchscan`, `pimatchsort`,
   `pimatchverify`).  A friend proposed sampling k-mers and sorting; the
   analysis showed its scratch traffic is about the bloom plan's *source*
   traffic, but the bytes move to local disks, the result is exact for every
   length at once, and one read of pi suffices.  Built with exact 19-digit
   keys, 14-byte records, hash partitions, checkpoint/resume, sub-pass sorts
   for partitions larger than RAM, and a seek-mode verify.  Validated against
   the bloom pipeline on 1B digits (every one of 5,282 fourteen-digit repeats
   covered).
9. **a(26)** on house1 (two raidz1 pools of 12 x 18 TB) over 21.1T digits.
   Along the way: the false-pair estimate scaled by the measured 3x (minimizer
   sampling favours low-rank k-mers, which collide more), a status-density fix,
   the overlapped loader in the sort (third buffer + loader thread, 1.4.0), and
   the seek-mode verify rewritten with parallel direct `pread`s after the old
   path's per-seek reopen/readahead/prefetch held it to 73 snippets/s (1.5.0:
   1,350/s, 25 h -> 80 min), which also exposed a lead-digit position bug on
   synthetic ycd sets.
10. **Scaling to a(27)**: scratch sets over several directories split by free
    space, hash-range passes `-H K/R` and `pimatchsort -D` (1.6.0, for a pool
    smaller than the records); the scan raising its own open-file limit after
    a 1,024-partition run died at partition 1019 (1.6.1); the sort's loader
    reading each partition with 8 parallel streams after one stream from a
    wide raidz pool gave 700 MB/s (1.7.0); the sort replaced by one MSD scatter
    plus in-cache bucket sorts, group emission parallelised (it had been the
    larger cost), and **follow mode** so the scan tracks a download in progress
    (1.8.0).
11. **The ycd library** (`ycd.h`/`ycd.c`, `ycdtool`, `ycd_test`, `ycd.md`): a
    standalone reader/writer for other projects, which found that the bytes
    after a block's last word are valid-looking non-zero words, not padding,
    and that a short final block with `TotalDigits: 0` is unrecoverable.

### Lessons (so they are not repeated)

* Measure with the rate limiter isolated: `-T` dry runs for the scan, `pifind`
  for the raw read rate, `zpool iostat` for the disks.  Several "slow disk"
  diagnoses were really a serial loop (`memchr` restarts, a single-threaded
  3-billion-record walk, one read stream per file).
* Random access through a streaming abstraction is a trap: a 200-digit snippet
  must cost one small `pread`, not a reopen, a 4 MB readahead hint and a
  prefetcher wake-up.
* Two readers at different offsets on spinning disks are far slower than one;
  but one stream per *file* on a wide raidz pool is far slower than eight.
* Claim work after the condition-variable wait, not before (three workers once
  processed the same chunk).
* `fmt_u64`-style helpers need distinct buffers per call in one `printf`.
* Digits in a ycd file are bounded by its header, never by its size.
* 1,024 open partition files exceed the default `ulimit -n`; raise it in the
  program.
* `zfs_dirty_data_max` was not the write-path limiter; the number of
  concurrent streams was.  Measure before tuning.
* Check `-V` on every machine: stale binaries have cost hours more than once.
* gcc warns where clang does not (`-Wmaybe-uninitialized`,
  `-Wstringop-overflow`, `-Wformat-truncation`, `-Wmisleading-indentation`);
  the servers build with gcc.

## Versioning

All tools share one version, `PI_TOOLS_VERSION` in `pi_common.h`, printed in each
banner and `-h`, by `-V`, and stamped into candidate/result file headers (so an
output file records which build produced it).  It is bumped on every change:
patch for fixes/docs, minor for new options or behaviour, major for incompatible
output or file formats.

### Changelog

* **1.10.0** - a new tool, pitable, and five more piself sequences.
  - **pitable:** `--last-prime N` (A076106, A076130), `--last-string N`
    (A032510, A036903, A080597) and `--nth K` (A096567, A276992, A276993,
    A276686, A277171, A291599, A291600, written as a b-file). See its section.
  - **piself:** `--doubles` (A287994, A290977), `--missing` (A228988, A260627)
    and A323036 in `--prefix`. `--records` and the default include them, so
    the default pass covers 58 sequences. Chunks overlap by 32 digits, enough
    for doubled 16-digit blocks. `--missing` is dropped, with a message, when
    the scan does not start at position 1.
  - **OEIS:** A323036 a(9) is 427238911, not 570434346 (the third occurrence).
  - **Tests:** `make test` checks pitable against known terms.

* **1.9.0** - piself rewritten as a multithreaded engine.
  - **Threads:** a reader thread hands chunks (`-c` digits) to `-t` workers.
    Every check depends only on absolute position, so chunks are independent.
    Hits are sorted per chunk and printed in order, so the output is the same
    for any `-t` and `-c`.
  - **Speed:** workers prefilter on two digits, and strided checks visit only
    their own positions. One thread now runs at 0.9G digits/s with the hit
    checks, against 39M before. The reader decodes straight into the slot
    buffers.
  - **Record families:** `--runs`, `--prefix`, `--counts` and `--records` add
    40 sequences (runs of equal digits, prefix first occurrences, digit counts;
    see the piself section). Workers summarise each chunk and the main thread
    merges the summaries in order, joining runs across chunk boundaries.
    `-R FILE` writes the terms and the summary.
  - **New options:** `-s POS` starts anywhere, and a ycd set without block 0
    is accepted; `--slow` is the unfiltered self-check; `-I` sets the status
    interval. `PISELF_TEST_BASE=N` shifts positions for synthetic tests.
  - **Fix:** the A057680/A064810 labels were swapped. 1-based is A057680 and
    0-based is A064810.
  - **Tests:** `make test` checks the threaded prefilter against `--slow` with
    every family, and checks the records on 1M digits.

* **1.8.1** - pimatchscan: the first status line after `-R` no longer reports
  the records already on disk as written in that interval (display only).

* **1.8.0** - two changes for a(27) on mathg.  (1) pimatchscan `-F` follow
  mode: when the source ends before `-n` digits the scan waits for new
  complete `.ycd` blocks in the source directory (`-W` poll seconds [60]; a
  file counts once it is full-block size and untouched for that long, and a
  partial file under its final name holds the reopen), reopens positioned at
  the next window and continues; `kill -USR1` finishes with the digits
  scanned so far, Ctrl-C still checkpoints for `-R`.  Verified: candidates
  identical to a direct scan of the grown set, including blocks added under
  temporary names and a partial final block.  (2) pimatchsort's sort is now one
  parallel 16-bit MSD scatter (by the most significant varying digit) followed
  by in-cache 8-bit LSD sorts of the buckets, instead of four DRAM-bound LSD
  passes; skewed keys fall back to the old sort; `PIMATCH_VERIFY_SORT=1`
  checks the order.  Group emission runs in parallel on key-aligned ranges
  (the single-threaded walk of 3 billion sorted records had been the real
  cost of the sort step).  Output identical on every test set.

* **1.7.0** - pimatchsort loads each partition with `-j` parallel `pread`
  streams [8] over disjoint ranges: a single sequential stream from a wide
  raidz pool (6 x raidz2 of 7 on mathg) delivered only ~700 MB/s, which would
  have made pass 2 longer than pass 1 for a(27).  Output verified identical
  for j = 1, 3, 8, 16 and in sub-pass mode.

* **1.6.1** - pimatchscan raises its own open-file limit to -P + 64 (the
  default 1024 killed a -P 1024 run on mathg with "Too many open files" at
  partition 1019) and explains the remedy if the hard limit is lower.
  `make test` takes the digit file location as `PI1B=/path/pi-1b.txt` (so the
  1 GB file need not live in the repo) and a `.gitignore` excludes binaries,
  digit files and run outputs.

* **ycd library 1.0.0** (2026-09-19; the pi tools are unchanged at 1.6.0) -
  new standalone `ycd.h`/`ycd.c` with `ycdtool` and `ycd_test`, and `ycd.md`
  documenting the format.  Findings while building it: the bytes after a
  block's last word in a real file are valid-looking non-zero words, not
  padding, so digits must be bounded by the header; and a short final block
  with `TotalDigits: 0` is unrecoverable (the writer refuses to create one).
  `make test` gains the library self-test and a ycdtool <-> pifind cross-check.

* **1.6.0** - scratch sets and hash-range passes.  `pimatchscan -d a,b,c`
  spreads partitions over several directories in proportion to free space
  (layout recorded in the manifest; the first directory is the primary that
  holds manifest, checkpoint, candidates and results; `-T` shows the layout;
  old single-directory manifests still read).  `-H K/R` restricts a scan to
  hash-range pass K of R (each pass 1/R of the records, every repeat wholly
  inside one pass; pass K equals partitions (K-1)P..KP-1 of a single R x P
  scan).  `pimatchsort -D` deletes partition files once their candidates are
  written; `pimatchsort`/`pimatchverify -d` accept the list (first entry used).
  Verified: multi-directory and hash-pass candidate sets identical to a
  single-directory scan; interrupted multi-directory scan resumed to identical
  candidates; `make test` gains a two-directory hash-pass check.

* **1.5.0** - pimatchverify `-S` rewritten: `-j` parallel seek threads [32]
  issue small `pread()`s of just the snippet bytes (the old path reopened the
  file, issued two 4 MB readahead hints and woke the sequential prefetcher per
  position, which held the a(26) verify on house1 to ~73 snippets/s = the
  pool's sequential bandwidth); the status line shows snippets/s and an ETA.
  Fix: ycd block-0 sets that carry the leading "3" (lead3) reported every
  streamed position one too low (first_pos was 0); seek mode, pifind and
  piself on such a set now agree with the text source exactly.  Verified: seek
  and streaming results identical on text and on a synthetic two-block ycd.

* **1.4.0** - pimatchsort overlaps loading with sorting: a loader thread reads
  the next partition (or sub-pass) straight from disk into a third buffer while
  the main thread radix sorts and emits the current one (`-m` now covers three
  buffers, so a partition must fit in a third of the budget to sort in one
  pass); unfiltered loads no longer go through a staging copy; the status line
  shows per-partition load and sort seconds; MB/s and ETA after `-R` count only
  this run's bytes.  Output verified identical to 1.3.3 (single-pass, sub-pass,
  and interrupted+resumed runs).

* **1.3.3** - pimatchscan's status "records (% of digits)" now divides by windows
  the workers have finished rather than chunks the reader has published, so it
  reads the true density from the first tick instead of converging to it.

* **1.3.2** - pimatchscan's false-pair estimate scaled by the measured 3x
  (minimizer sampling favours low-rank k-mers, which collide with each other more
  than a uniform sample); README gains the house1 scratch-pool layout, calibration
  numbers and the a(26) run commands.

* **1.3.1** - gcc warning fixes in the pimatch tools (temp-file name buffers,
  redundant unsigned test); no behaviour change.

* **1.3.0** - new `pimatchscan` / `pimatchsort` / `pimatchverify`: the minimizer +
  partition + radix-sort repeat finder (one read of pi, scratch on local disks,
  exact results for all lengths >= L in one run, checkpoint/resume, dry run,
  sub-pass sorting, seek-mode verification).  Text-source seeks cache the
  pure-digit check (seek-mode verify was re-sampling the file per position).

* **1.2.1** - dry-run banner no longer prints bloom size / fill estimates for the
  placeholder table.

* **1.2.0** - `pibloomt -T` dry run (read, decode, dispatch and hash everything, but
  allocate no bloom and insert nothing) to measure a source + pipeline rate without
  the pre-fault or the bloom; status lines of both bloom tools now also show
  M digits/s and MB/s, since tested/s scales with the filter fraction and is not
  comparable between partition sizes.

* **1.1.2** - the reader's prefetch thread is now the only disk reader (the consumer
  waits for it and reads from page cache), so a source sees one sequential stream;
  two readers at different offsets made spinning-disk NFS exports crawl (30-40 MB/s
  where `dd` got 230).

* **1.1.1** - `pibloom` and `pibloomt` status lines overwrite in place on a terminal
  (one line per interval when redirected), like `pisearch` and `pifind`.

* **1.1.0** - `pisearch -c` accepts several candidate files (repeat `-c` or a comma
  list) and verifies all of them in one pass over the digits; the auto filter
  becomes the union range and the results file lists every input.

* **1.0.0** - first versioned release: text + y-cruncher `.ycd` sources (multi-file,
  directories, absolute positions), prefix filters as values / ranges / `K/N`
  fractions up to 3 digits, `pibloomt -t` worker count with SIMD window scanning,
  three-stage prefetch pipeline in `pisearch`, parallel pre-faulting, readahead +
  prefetch thread + parallel ycd decode in the reader, `pifind` multi-number / `-s`
  seek, `piself`, in-place status lines.

## Validation (this machine, Apple Silicon, single thread)

| test | result | time |
|---|---|---|
| a(7) on 10K digits | 8530614 at 4,167 / 4,601 ✓ | <1 s |
| a(10) on 1B digits | 4392366484 at 182,105 / 240,479 ✓ | 17 s + 2:18 (46.8M repeats written) |
| a(19) on 10B digits, `-f 1 -b 8G` | 1350168131352524443 at 4,750,253,204 / 8,858,170,606 ✓ | 26 s + 16 s |
| synthetic 30-digit repeat, L=25 (two-word key), classic and `-B` | all expected positions ✓ | |
| ycd: synthetic block set built from pi-1b.txt (1 block, and a 2-block directory set) | pibloom candidates byte-identical to text; pibloomt+pisearch verified repeats identical; seam window across blocks, cross-block seek, EOF marker ✓ | |
| **a(25) on 10T digits** (pibloom/pibloomt + pisearch, ten prefix partitions on mathh/house1) | 2420215682379102240706463 at 399,369,008,413 / 2,564,331,708,881 ✓ (pifind-confirmed) | days |
| **a(26) on 21.1T digits** (pimatchscan/sort/verify on house1, 2026-09-11) | 21381728990849390313328992 at 1,803,801,456,180 / 11,975,559,503,988; runner-up 95798890137711775569397580 at 3,905,852,113,873 / 15,807,462,740,009; 2 repeats vs 2.2 expected, 3,339,972 false pairs vs ~3.3M expected | 20:42 + 1d 05:27 + 1:20 |
| **a(27) on 67.1T digits** (pimatchscan/sort/verify on mathg, 2026-10-13) | 711821262143976465504520010 at 20,980,082,470,081 / 37,428,859,010,347; 13.42T records, 30,180,779 candidate pairs (27M expected), 2 genuine 27-digit repeats (2.25 expected), 0 of 28 digits | scan ~1d 05h (two segments), sort 1d 02:10, verify 16:23 |
| **a(28) on 90.1T digits** (second pass on mathg, 2026-10-17) | 8210743259261319996337585126 at 38,799,937,093,171 / 89,693,177,626,569; 18.02T records, 54,404,572 candidate pairs (49M expected), 3 genuine repeats >= 27 (the two 27-digit ones from the first pass plus this one), none of 29 digits | sort 1d 13:48, verify 21:17 |
| **full 100T digits, final pass** (mathg, 2026-10-17/20) | 20.0T records, 67,021,674 candidate pairs (60M expected), 4 genuine repeats >= 27: three of 27 digits (a(27), its runner-up, and 947332824344842423048208508 at 14,248,677,484,970 / 94,979,421,993,323) and one of 28 (a(28)); none of 29 digits, so a(29)'s second occurrence ends beyond 10^14 | sort 1d 20:13, verify 23:23 |
| ycd: real 42GB y-cruncher block 1 (positions 100B+1..200B) | first word at 100,000,000,001; padded tail bounded exactly; 3 in-block 19-digit repeats found by pibloomt+pisearch and confirmed by pifind seeks ✓ | 725M digits/s decode |

Throughput: ~60-70M inserted windows/s (classic), ~115M/s (`-B`) when the table fits in RAM;
pisearch ~600M windows/s with the filter. For the 10T-digit file with `-f`, expect roughly
1T insertions → 4-5 h for pass 1 per filter digit if the table fits in RAM.
