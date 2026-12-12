# A401435 — submission notes (draft of Dec 2 2026; a(14) and the full record of the work added Dec 9 2026)

**Status, Dec 9 2026, 22:38 UTC**

- **Ready, not submitted:** a(10) to a(14) (section 3). The live entry has not changed since
  Dec 7 2026 (rev #21, nine terms).
- **The work stopped at a(14)** on Dec 9 2026, at Jeff's request. a(15) was not started: no run
  for n = 15 has been made on any machine. Section 9 says what it needs and how to go on.
- **Nothing is running.** jeff-model1 had no job of this work at 22:38 and at 22:52 UTC (load
  0.00, 92 of 94 GiB free). The VM itself is still up.
- **Nothing is committed or pushed.** `A401435/` is untracked in git.

Text meant for OEIS is in the code blocks of section 3, so that it can be pasted as is (field
contents for the edit form, no `%S A401435` prefixes). The code blocks of the later sections
hold commands, not text for OEIS.

History: the entry was created on Nov 22 2026 with seven terms. On Dec 2 2026 the program was
written and a(8) to a(13) were found on the laptop. On Dec 7 2026 a(8) and a(9) were added to
the entry by Mike German. On Dec 9 2026 a(14) was computed and checked on jeff-model1, the
program was extended to count beyond 128 bits, and the work stopped there.

Contents: 1 the live entry; 2 what to change; 3 the edit, paste-ready; 4 the terms; 5 the
evidence term by term; 6 the a(14) computation in full; 7 a(10) to a(13) in full; 8 what is not
established; 9 where the work stopped (a(15)); 10 files; 11 before submitting.

## 1. The live entry

[A401435](https://oeis.org/A401435), "Number of ways to tile an n X n square with
rectangles of integer side lengths so that the widths weakly decrease from left to right
along every row and the heights weakly decrease from bottom to top along every column."
Offset 1; keywords nonn, more, changed; author Seiichi Manyama, Nov 22 2026.

Live entry (rev #21 of Dec 07 2026; last checked Dec 9 2026 at 22:38 UTC):

```
1, 8, 101, 4495, 301564, 60167097, 18762622110, 14256856133161, 18622601145153885
```

a(8) and a(9) were added on Dec 7 2026 (`a(8)-a(9) from _Mike German_, Dec 07 2026`). They
are the values found here on Dec 2, so the terms still to add are a(10)..a(14). On Dec 2 the
entry was at rev #17 and had seven terms.

It has an EXAMPLE (the 8 tilings for n = 2, and "101 of the 322 tilings of the 3 X 3
square by rectangles qualify"), CROSSREFS (A182275, A402607, A402657) and that one
EXTENSIONS line, and no comments, links, formulas or programs.

## 2. What to change

| field | action | status |
|---|---|---|
| DATA | add a(10)..a(14) | ready (231 characters) |
| EXTENSIONS | add a credit line below the existing one | ready |
| PROG | short Python program (brute force from the definition) | optional; tested for n <= 6 |
| COMMENTS | the diagonal symmetry and a lower bound | optional |
| LINKS | the C program | optional; needs this directory pushed to GitHub first |
| KEYWORD | leave `more` | a(15) is within reach of a machine with about 300 GB of memory (section 9) |

## 3. Proposed edit (paste-ready)

DATA

```
1, 8, 101, 4495, 301564, 60167097, 18762622110, 14256856133161, 18622601145153885, 50757998060446538011, 234290761453902144267966, 2184419880707497739179895589, 33150987365510857612264841069117, 944268584093373443654401083211677823
```

EXTENSIONS (a new line below the existing `a(8)-a(9) from _Mike German_, Dec 07 2026`)

```
a(10)-a(14) from _Jeff Sponaugle_, Dec 09 2026
```

PROG (optional)

```
(Python)
# brute force from the definition; a(6) takes a few minutes
def A401435(n):
    W = [[0]*n for _ in range(n)]  # W[y][x], H[y][x]: width and height of the rectangle covering cell (x, y), 0 if not yet covered; y = 0 is the bottom row
    H = [[0]*n for _ in range(n)]
    def fits(x, y, w, h):
        for j in range(y, y+h):
            if x and W[j][x-1] and W[j][x-1] < w: return False
            if x+w < n and W[j][x+w] > w: return False
        return y == 0 or all(H[y-1][i] >= h for i in range(x, x+w))
    def count(x, y):  # (x, y): lowest, then leftmost, cell that may still be uncovered
        while y < n and W[y][x]:
            x += 1
            if x == n: x, y = 0, y+1
        if y == n: return 1
        c, w = 0, 1
        while x+w <= n and not W[y][x+w-1]:
            for h in range(1, n-y+1):
                if fits(x, y, w, h):
                    for j in range(y, y+h):
                        for i in range(x, x+w): W[j][i], H[j][i] = w, h
                    c += count(x, y)
                    for j in range(y, y+h):
                        for i in range(x, x+w): W[j][i] = H[j][i] = 0
            w += 1
        return c
    return count(0, 0)
print([A401435(n) for n in range(1, 6)]) # _Jeff Sponaugle_, Dec 09 2026
```

COMMENTS (optional; two separate comments)

```
Reflection in the diagonal through the bottom left corner exchanges the two conditions, so it maps these tilings to themselves. In particular the number of tilings whose bottom left rectangle is w X h equals the number of tilings whose bottom left rectangle is h X w. - _Jeff Sponaugle_, Dec 09 2026
```

```
a(n) >= A000041(n)^n: the tilings by rectangles of width 1 are obtained by choosing a partition of n for every column. - _Jeff Sponaugle_, Dec 09 2026
```

LINKS (optional; only after `A401435/` is pushed)

```
Jeff Sponaugle, <a href="https://github.com/jeffsponaugle/Mathpub/tree/main/A401435">C program for A401435</a> (row-by-row transfer matrix).
```

Discussion note for the edit

```
a(10)-a(14) were computed with a row-by-row transfer matrix (multithreaded C program) in which the rectangles of width 1 enter only through numbers of partitions and the rectangles of height 1 only through the number of ways to cut a run of them. Checks: the program reproduces a(1)-a(9); brute-force enumeration from the definition gives a(1)-a(7) and agrees with the program, with the bottom row prescribed, for 40 random bottom rows at n = 10..14; for n <= 13 the number of tilings whose bottom left rectangle is w X h equals the number for h X w for all w, h (reflection in the diagonal, which a row-by-row computation does not use), and these numbers add up to a(n); for n = 14 the same holds modulo the prime 2^61-1 (the comparison keeps all states in memory, which was possible only with residues), and a second run that counts a tiling twice if its bottom left rectangle is wider than tall, once if it is a square and not at all if it is taller than wide gives a(14) again, as the same reflection requires.
```

## 4. The terms

| n | a(n) | digits | bits | a(n)/a(n-1) | found | where and how long |
|---|---|---|---|---|---|---|
| 8 | 14256856133161 | 14 | 44 | 760 | Dec 2 2026 | laptop; in OEIS since Dec 7 2026 (M. German) |
| 9 | 18622601145153885 | 17 | 55 | 1306 | Dec 2 2026 | laptop; in OEIS since Dec 7 2026 (M. German) |
| 10 | 50757998060446538011 | 20 | 66 | 2726 | Dec 2 2026 | laptop, 0.2 s |
| 11 | 234290761453902144267966 | 24 | 78 | 4616 | Dec 2 2026 | laptop, 1.5 s |
| 12 | 2184419880707497739179895589 | 28 | 91 | 9324 | Dec 2 2026 | laptop, 17 s |
| 13 | 33150987365510857612264841069117 | 32 | 105 | 15176 | Dec 2 2026 | laptop, 3.5 minutes |
| 14 | 944268584093373443654401083211677823 | 36 | 120 | 28484 | Dec 9 2026 | jeff-model1, 17 minutes on 96 threads |

The laptop is an Apple M1 Pro, used with 6 threads at reduced priority. a(14) is the last term
that fits in the program's 128-bit counts: 2^128 is 3.4e38, 360 times a(14).

## 5. How strong the evidence is, term by term

| term | checks beyond the main program |
|---|---|
| a(8), a(9) | already in OEIS (added Dec 7 2026 by Mike German), same values as found here on Dec 2; here also: plain transfer matrix with separate transition code (a(8)), full transposition matrix, transposition in one run, two Python prototypes |
| a(10) | full transposition matrix; transposition in one run (`-T`); two Python prototypes; 8 random bottom rows against brute force |
| a(11), a(12), a(13) | full transposition matrix (121, 144 and 169 classes, symmetric, adding up to a(n)); transposition in one run (`-T`); 8 random bottom rows each against brute force |
| a(14) | transposition in one run (`-T`: 1.49e9 states where the count has 2.49e9, and the same 36-digit number); full transposition matrix modulo the prime 2^61 - 1 (196 classes, symmetric, adding up to a(14) modulo that prime); 8 random bottom rows against brute force; the count repeated modulo 2^61 - 1 and modulo 2^64 (same method, other arithmetic: the two residues are those of a(14) and determine it) |

What the checks are (README, "How the new terms were checked", has more):

- **Full transposition matrix** (`-S`). Reflection in the diagonal maps these tilings to
  themselves, so the number of tilings whose bottom-left rectangle is w x h must equal the number
  for h x w. The program sweeps row by row and treats widths and heights completely differently,
  so nothing in it enforces this. `-S` counts all n^2 classes, compares each with its mirror
  image, adds them up, and also sums the transfer matrix backwards (completions of every state).
  It keeps every layer in memory.
- **Transposition in one run** (`-T`). An ordinary run in which a tiling is counted twice if its
  bottom-left rectangle is lower than wide, once if it is a square and not at all if it is taller
  than wide. The result is a(n) again exactly if the two mirror kinds are equally many. It goes
  through a different, smaller set of states.
- **Bottom rows.** With the bottom row prescribed, brute force from the definition can be
  compared with the transfer matrix at any n (`verify/bottom_rows.py`).
- **Plain transfer matrix** (`-P`), **prototypes** (`verify/proto_a.py`, `proto_b.py`): other
  code for the same count, feasible up to a(8) and a(10).

## 6. The a(14) computation in full

All of it was done on Dec 9 2026 on jeff-model1, between 18:27 and 20:12 UTC: 1 hour 45 minutes
of the machine and about 150 hours of thread time. Times below are UTC.

### 6.1 Machine and program

jeff-model1 is a Google Cloud VM of type n2d-highcpu-96: 2 sockets x 24 cores x 2 threads of AMD
EPYC 7B13 (96 vCPU; CPUs 0-23 and 48-71 are one socket, 24-47 and 72-95 the other), 94.4 GiB of
memory (MemTotal 98953152 kB), no swap, Debian 13 (kernel 6.12), gcc 14.2.0, Python 3.13.5. The
build is the Makefile's: `cc -O3 -Wall -Wextra -o a401435 a401435.c -lpthread`.

Three versions of `a401435.c` are behind the logs:

- **The Dec 2 program**, sha256 `4dff67430707cdbfdfec7f4d65f1944837dd642c254e166437a7c2a94ffb09d6`
  (82471 bytes). It is the program as it was when a(8) to a(13) were found: 128-bit counts only.
  It was copied to the VM unchanged at 18:10 and passed `make test` there
  (`results/selftest_model1.log`). It made runs 1 to 3 below. A copy is kept as
  `results/model1_as_run/a401435_dec02.c`.
- **The ring build**, sha256 `ef802725ec4f164eac9e3a03ae2b94d2511baed0d1f95071281e46b7ff981064`,
  copied to the VM at 18:55. It adds counts in rings (`-M`, `-W`), 8 bytes per count in the
  tables for moduli below 2^64, more shards for layers of billions of states (`-k`), progress
  lines inside a layer under `-v`, a(14) in the table of known values, and a section of the
  selftest for the rings. Without `-M` or `-W` it counts as the Dec 2 program does: the selftest
  passes on the VM (`results/selftest_model1_rings.log`) and a(13) comes out with the same
  states and rows placed in every layer (`results/n13_model1_rings_build.log`). It made runs 4
  to 6.
- **The final program**, sha256 `cd4c2a8b39cdc1f80ff51724e22172c758d1f95754e42be9436ea184bb863a6f`
  (90845 bytes): the `a401435.c` in this directory. It differs from the ring build in one line,
  the wording of the progress line (checked: putting the old line back gives the ring build's
  checksum). It made run 7, passes `make test` on the laptop, also when built with `-DCHECK`, and
  reproduced a(13) there.

### 6.2 The runs

Every run had `MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000` in the environment (6.5).

```
1  ./a401435 -t 96 -m 84 -v 14
2  ./a401435 -t 96 -m 84 -v -T 14
3  timeout 2400 python3 verify/bottom_rows.py 14 8 96
4  taskset -c 0-23,48-71 ./a401435 -t 48 -m 44 -v -M 2305843009213693951 14
5  taskset -c 24-47,72-95 ./a401435 -t 48 -m 44 -v -W 64 14
6  ./a401435 -t 96 -m 100 -v -S -M 2305843009213693951 14
7  ./a401435 -t 96 -m 60 14 k  and  ./a401435 -t 96 -m 60 k 14  for k = 1..7;  the same with -b in place of -m 60 for k = 1..3
```

| run | what | program | start to end | time | threads | states | rows placed on them | tables | process | log in `results/` |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | the count | Dec 2 | 18:27:06 to 18:44:16 | 1030.0 s | 96 | 2486696493 | 239353670046 | 40.52 GB | 32.43 | `n14.log` |
| 2 | `-T` | Dec 2 | 18:44:16 to 18:53:28 | 551.4 s | 96 | 1491218893 | 127102778039 | 20.54 GB | 17.59 | `n14_transpose.log` |
| 3 | 8 bottom rows | Dec 2 | 18:55:26 to 18:55:28 | 2.1 s | 96 | | | | | `bottom_rows_n14.log` |
| 4 | the count modulo 2^61 - 1 | ring | 18:58:07 to 19:20:59 | 1372.0 s | 48 | 2486696493 | 239353670046 | 29.24 GB | 25.24 | `n14_mod_p61.log` |
| 5 | the count modulo 2^64 | ring | 18:58:07 to 19:22:28 | 1461.1 s | 48 | 2486696493 | 239353670046 | 29.24 GB | 25.25 | `n14_mod_2e64.log` |
| 6 | `-S` modulo 2^61 - 1 | ring | 19:22:28 to 20:10:50 | 2902.0 s | 96 | 2486696493, all kept | 239353670046, then the way back | 87.14 GB | 74.94 | `n14_matrix_mod_p61.log` |
| 7 | boards of 14 columns | final | 20:11 to 20:12:02 | under a minute | 96 | | | | | `n14_matrix_boards.log` |

Sizes: "tables" is the program's own count of what it has allocated for its tables, in GB of
10^9 bytes. "Process" is the peak resident set as the program prints it on Linux, where it
divides the kernel's kilobytes by 10^6: a unit there is 1.024e9 bytes, so 32.43 means 33.2e9
bytes or 30.9 GiB, and the machine has 98.95 in that unit. Run 6 prints no such line; its
figure is the largest VmHWM in `results/n14b_mem.log`.

What they printed:

| run | result |
|---|---|
| 1 | `a(14) = 944268584093373443654401083211677823` |
| 2 | `a(14) by the transpose count (-T) = 944268584093373443654401083211677823` |
| 3 | `n=14: 8 rows, 0 mismatches` |
| 4 | `a(14) mod 2305843009213693951 = 767833131167907584` |
| 5 | `a(14) mod 2^64 = 2664164920268062847` |
| 6 | `a(14) mod 2305843009213693951 = 767833131167907584   (sum over the 196 bottom-left rectangles; w x h and h x w counts agree, layers consistent; 2902.0s, tables 87.14 GB)` |
| 7 | T(14,k) = T(k,14) for k = 1..7: 135, 246886, 161595181, 183420773576, 79411866830971, 48727209273548095, 16012283812998639366 |

Runs 1 to 6 ended with exit status 0. No run reported a count beyond 128 bits (the Dec 2
program stops if one occurs).

### 6.3 The count, layer by layer

A layer is the set of states with a given number of rows still to fill. "Rows placed" is the
number of (state, next row) pairs the program worked through.

| rows left | states, run 1 | rows placed, run 1 | seconds | states, run 2 (`-T`) | rows placed, run 2 | seconds |
|---|---|---|---|---|---|---|
| 14 | 1 | 1155 | 0.0 | 1 | 1763 | 0.0 |
| 13 | 1155 | 20442 | 0.0 | 1763 | 27100 | 0.0 |
| 12 | 8279 | 517927 | 0.0 | 8691 | 443395 | 0.0 |
| 11 | 77031 | 1953804 | 0.1 | 60599 | 1246813 | 0.0 |
| 10 | 340729 | 35946667 | 2.3 | 215079 | 20917758 | 1.2 |
| 9 | 3612872 | 135722416 | 1.4 | 2058633 | 60059644 | 0.8 |
| 8 | 10575242 | 1031574510 | 12.3 | 5294959 | 464070298 | 3.3 |
| 7 | 54299256 | 3453582850 | 29.2 | 24464089 | 1164917801 | 11.7 |
| 6 | 194652113 | 19400379791 | 121.1 | 74568561 | 6449544235 | 47.1 |
| 5 | 646213716 | 52291796447 | 263.0 | 229497211 | 15103176014 | 86.8 |
| 4 | 479108301 | 54483328829 | 211.4 | 270995667 | 28381744550 | 124.8 |
| 3 | 331523770 | 48811798558 | 187.3 | 259973571 | 32438020282 | 119.3 |
| 2 | 403276491 | 59707046650 | 196.5 | 325639259 | 43018608386 | 151.8 |
| 1 | 363007537 | closed formula | 5.4 | 298440810 | closed formula | 4.6 |
| all | 2486696493 | 239353670046 | 1030.0 | 1491218893 | 127102778039 | 551.4 |

Run 1 placed 2.3e8 rows per second, 2.4 million per thread. Runs 4 and 5 went through exactly
these states and rows in every layer, and so did the forward pass of run 6.

### 6.4 What each check shows

1. **`-T` (run 2).** A different computation over a different set of states (1.49e9, largest
   layer 3.26e8, against 2.49e9 and 6.46e8). It printed the same 36-digit number. The two totals
   are equal exactly if the tilings whose bottom-left rectangle is lower than wide and those
   whose bottom-left rectangle is taller than wide are equally many. Reflection in the diagonal
   guarantees that, and nothing in a row-by-row sweep enforces it. This is the confirmation that
   was asked for. It cannot see an error that changes the two mirror kinds by the same amount,
   or one confined to tilings whose bottom-left rectangle is a square, which both runs count
   once.
2. **Bottom rows (run 3).** For 8 random bottom rows at n = 14 the number of tilings with that
   bottom row from the transfer matrix (`-B`) equals the number from brute-force enumeration
   from the definition (`-b -B`): between 401445 and 161595181 tilings per row, no mismatch.
   The rows are made of tall rectangles so that brute force can finish, so this tests the
   transitions at n = 14 on a small part of the states. One of the rows, two 7 x 11 rectangles,
   leaves a free board of 14 columns and 3 rows, and its count 161595181 is the T(14,3) of
   check 5.
3. **The count again in other arithmetic (runs 4 and 5).** The whole count once more, with 8-byte
   residues in place of 128-bit integers, on 48 threads of one socket each, side by side. The
   results are a(14) modulo 2^61 - 1 and modulo 2^64. `python3 verify/crt.py
   results/n14_mod_p61.log results/n14_mod_2e64.log` puts them together to
   944268584093373443654401083211677823. The product of the two moduli is only 5 bits longer
   than a(14), so by themselves the two residues do not prove the size of the number (the script
   says so); with run 1 they do. This is the same method again: it guards against a fault of the
   machine, a race between threads or a slip in the 128-bit arithmetic, not against an error of
   method. It is also the full-size test of the arithmetic that a(15) will need.
4. **Transposition class by class (run 6).** The forward pass with every layer kept (to 967 s),
   the completions of every state backwards (to 2126 s), then the 196 classes (to 2887 s). All
   of it modulo p = 2^61 - 1:
   - for all 91 pairs w > h the count for bottom-left rectangle w x h equals the count for h x w;
   - the 196 counts add up to 767833131167907584, which is a(14) modulo p;
   - for each of the 14 layers, the sum over its states of (ways to reach it) x (ways to
     complete it) is that same residue.

   For n <= 13 this check is exact. Here it is modulo a prime because all 2.49e9 states have to
   stay in memory: 87 GB of tables with 8-byte residues, which the machine holds, against about
   107 GB with 128-bit counts, which it does not. A false agreement of two classes modulo a
   61-bit prime is not a practical concern, but the statement is "modulo 2^61 - 1", and the
   discussion note says so. The 14 classes with w = h have no mirror image; the symmetry says
   nothing about them, and only the two sums cover them. The log has all 105 class values with
   w >= h as residues.
5. **Full-width classes against rectangular boards (run 7).** If the bottom-left rectangle is
   14 x h with h >= 7, what is left above it is a free board of 14 columns and 14 - h rows, so
   that class must equal T(14, 14 - h), the count for such a board:

   | class | its value in run 6 (modulo p) | board | value from runs of their own |
   |---|---|---|---|
   | 14 x 13 | 135 | T(14,1) | 135 (the number of partitions of 14) |
   | 14 x 12 | 246886 | T(14,2) | 246886 |
   | 14 x 11 | 161595181 | T(14,3) | 161595181 |
   | 14 x 10 | 183420773576 | T(14,4) | 183420773576 |
   | 14 x 9 | 79411866830971 | T(14,5) | 79411866830971 |
   | 14 x 8 | 48727209273548095 | T(14,6) | 48727209273548095 |
   | 14 x 7 | 2177225757716475660 | T(14,7) | 16012283812998639366, which is 2177225757716475660 modulo p |

   Each T(14,k) was computed twice, as a board of 14 columns and k rows and as one of k columns
   and 14 rows; the two runs share nothing but the code and agree. Brute force gives the same
   numbers for k = 1, 2, 3.

### 6.5 Departures from the plan, and things to know

- **`-m 84`, not the `-m 44` of the plan** (and `-m 100` for run 6). `-m` is only the size at
  which the program gives up. The tables peaked at 40.52 GB in run 1, where the estimate before
  the run was 26 GB, so 44 would have passed narrowly.
- **The allocator settings.** `MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000` makes
  glibc take every block of 64 KB or more straight from the kernel. The process then stays below
  the tables (a process of 32.43 against tables of 40.52 GB in run 1), where glibc's defaults
  take about twice the tables (8.5 GB for the 4.3 GB of n = 13). The price is time: 80 s instead of 57 s for a(13) on 96
  threads (`results/model1_tune/`). The settings do not touch the counting.
- **No swap on the VM**, so a sampler wrote the size of the process and the available memory
  every 10 seconds (`results/n14_mem.log`, `results/n14b_mem.log`) and would have stopped the
  program at 3 GB available; a second watchdog at 6 GB was added at 19:06. Neither acted: the
  available memory never fell below 61.0 GiB in runs 1 and 2 and 20.6 GiB in run 6.
- **Runs 4 and 5 ran side by side, one per socket:** 1372 s and 1461 s on 48 threads each,
  against 1030 s for run 1 on 96 threads. That is 1.41 times the throughput.
- **The n = 13 matrix** (step 3 of the plan) was run on the laptop by the session that planned
  this work, not on the VM (section 7).
- **The scripts** that ran the jobs are in `results/model1_as_run/`: `run14.sh` (runs 1 and 2),
  `run14b.sh` (runs 3 to 6, with the selftest and two n = 13 runs of the ring build before run
  4), `wd2.sh` (the second watchdog) and `boards14.sh` (run 7).

## 7. a(10) to a(13) in full

Dec 2 2026 on the laptop (M1 Pro, 6 threads at reduced priority), with the Dec 2 program.
Commands as in README, "Build and run". Logs: `results/nN.log`, `results/nN_transpose.log`,
`results/nN_matrix.log` for N = 8..13.

| n | count: time | states | rows placed | tables | process | `-T`: time, states | `-S`: classes, time, tables |
|---|---|---|---|---|---|---|---|
| 10 | 0.2 s | 929730 | 21458168 | 0.01 GB | 0.03 GB | 0.1 s, 663864 | 100, 0.5 s, 0.04 GB |
| 11 | 1.5 s | 5704699 | 155562353 | 0.08 GB | 0.15 GB | 1.0 s, 4045252 | 121, 3.4 s, 0.25 GB |
| 12 | 17.4 s | 41031907 | 1892643855 | 0.51 GB | 0.83 GB | 10.4 s, 27995505 | 144, 51.4 s, 1.80 GB |
| 13 | 207.6 s | 272094875 | 15927980437 | 3.59 GB | 5.60 GB | 117.0 s, 189574013 | 169, 631.0 s, 11.83 GB (Dec 9) |

- **`-T`** printed a(n) again for every n from 8 to 13.
- **`-S`**: for every n from 8 to 13 the n^2 classes are symmetric and add up to a(n), and the
  layers are consistent. The n = 13 matrix was run on Dec 9 2026 on the laptop
  (`results/n13_matrix.log`: 10.5 minutes, the process peaked at 13.1 GB), so a(13) has the same
  checks as a(11) and a(12). Six of its entries (bottom-left rectangle 13 x 7 to 13 x 12) equal
  the counts for boards of 13 columns and 6 to 1 rows from runs of their own: T(13,1..6) = 101,
  117130, 50502783, 35318157136, 10348275348234, 4115409695791156
  (`results/n13_matrix_boards.log`).
- **Bottom rows:** 8 random rows each at n = 10, 11, 12, 13, up to 1810626048 tilings per row,
  no mismatch (`results/bottom_rows.log`). With the 8 rows at n = 14 these are the 40 rows of
  the discussion note.
- **Other code:** brute force gives a(7) = 18762622110 (`results/n7_brute.log`, 235.5 s); the
  plain transfer matrix gives a(8) from 80260557 states where the main program has 23567
  (`results/n8_plain.log`, 44.5 s); the two Python prototypes give a(1..10)
  (`results/proto_a.log`, `results/proto_b.log`).
- **Rectangular boards:** T(11,12) = T(12,11) = 18936169606711212857591850
  (`results/rect_11x12.log`).
- **Slices:** four slices of n = 12 add up to a(12), cut early and cut late
  (`results/n12_slices.log`, `results/n12_slices_late.log`).
- **On jeff-model1** a(13) came out again from both builds (`results/n13_model1_t96.log`: 56.7 s
  on 96 threads; `results/n13_model1_rings_build.log`), and `-T -W 128 13` gave a(13) and
  reported that no count had passed 2^128 (`results/n13_transpose_w128.log`).

## 8. What is not established

- **No second program has computed a(11) to a(14).** The prototypes stop at a(10) and the plain
  transfer matrix at a(8). Above that, all the evidence comes from one C program, checked by an
  identity it does not use (transposition), by brute force on restricted problems (bottom rows,
  narrow boards) and, for a(14), by recounts in other arithmetic.
- **For n = 14 the class-by-class check is modulo 2^61 - 1**, not exact (section 6.4, check 4).
- **The exact count of a(14) and its `-T` check were each run once**, with the Dec 2 program.
  The program as it is now has not repeated the exact count at n = 14. It has at every n <= 13
  (the selftest up to 11, then a(12), `-T 12` and a(13) on the laptop), and at n = 14 the ring
  build, one line of wording away from it, gave the residues modulo 2^61 - 1 and 2^64, which pin
  down any number below 4.2e37.
- **All n = 14 runs were made on one machine.**

## 9. Where the work stopped: a(15)

No run for n = 15 has been made. Which machine to use was asked on Dec 9 2026; the answer was
to stop for now. What is known:

**It does not fit in 128 bits.** The ratios a(n)/a(n-1) are 1306, 2726, 4616, 9324, 15176,
28484 (section 4). If they go on like that, a(15) is about 4e40, a number of 135 or 136 bits;
to stay below 2^128 the next ratio would have to be under 361. So a(15) has to be counted in
rings and put together from residues. The program does that since Dec 9 (`-W 128`, `-M P`,
`-W 64` and `verify/crt.py`; README, "Counts beyond 128 bits"). That code is tested by the
selftest in three rings up to n = 10 and at full size by runs 4 to 6 of section 6, and not
beyond n = 14. One more thing will be new at n = 15: the program splits a layer into 2^15 or
2^16 shards, in place of the 2^14 that were the most so far, when it expects more than 6e9
states in it, and it expects six times the layer before. That path has run only in a build that
forces it at small n (`-DSHARD_EXPECT=4`: a(11), `-T 11` and `-M` correct).

**It needs a machine with about 300 GB of memory.** These figures are the n = 14 runs scaled by
6.5 to 8.6. A term has had 6.1 to 9.1 times the states of the one before, and the steps to odd
n were the small ones (6.1 and 6.6), so the lower end is the more likely.

| | 16-byte counts (`-W 128`) | 8-byte counts (`-M`, `-W 64`) |
|---|---|---|
| states | 1.6 to 2.1e10, the largest layer 4 to 6e9 | the same |
| rows placed | about 2e12 | the same |
| tables | 265 to 350 GB | 190 to 250 GB |
| process, with the allocator settings | 210 to 280 GB | 165 to 225 GB |
| time on 96 threads like those of jeff-model1 | about 2.5 hours | about 2.5 hours |

A `-T` run needs about half the memory and half the time. Without the allocator settings the
process can be twice the tables, and the run takes about 30% less time. So one run at a time
needs 384 GB or more with the allocator settings. None of the machines used so far has that
(jeff-model1: 94 GiB), and slices do not get around it (README, "Cost").

**Machines that would do:**

- The 96-core machine with 2 TB of memory. Everything fits there, also two runs at once and the
  class-by-class matrix. Its ssh name is not in these notes.
- jeff-model1 with more memory. It is an n2d-highcpu-96 (96 vCPU, 96 GB). The same VM as an
  n2d-standard-96 has 384 GB and as an n2d-highmem-96 768 GB (Google's
  [machine type tables](https://docs.cloud.google.com/compute/docs/general-purpose-machines):
  1, 4 and 8 GB per vCPU). Its disk has 5 GB free, which is enough: the logs are small.

**The plan**, about 8 hours of such a machine if the four runs go one after the other:

```
make && make test
export MALLOC_MMAP_THRESHOLD_=65536 MALLOC_MMAP_MAX_=4000000   # leave out on a machine with 1 TB or more
./a401435 -t T -m G -v -W 128 15                     > results/n15_w128.log 2>&1
./a401435 -t T -m G -v -M 2305843009213693951 15     > results/n15_mod_p61.log 2>&1
./a401435 -t T -m G -v -T -W 128 15                  > results/n15_transpose_w128.log 2>&1
./a401435 -t T -m G -v -T -M 2305843009213693951 15  > results/n15_transpose_mod_p61.log 2>&1
python3 verify/crt.py results/n15_w128.log results/n15_mod_p61.log results/n15_transpose_w128.log results/n15_transpose_mod_p61.log
```

- `T` is the number of threads. `G` is the limit on the tables in GB: about the machine's
  memory with the allocator settings (the process stays below the tables), half of it without.
- Every thread keeps a buffer of 1 KB per shard of the layer being built: 6 GB in all with 96
  threads and 2^16 shards. `-k 15` halves that.
- On a machine without swap, run a watchdog on the available memory as in
  `results/model1_as_run/run14.sh`.
- The answer is a(15) if the script reports the same residue for each modulus in the count and
  in the `-T` run, and the number it builds from 2^128 and the prime has about 136 bits. The
  product of the two moduli has 189 bits, so a wrong residue would show as a number of about
  that size.
- More checks if wanted: `python3 verify/bottom_rows.py 15 8 T` (seconds); a third modulus
  (4611686018427387847 = 2^62 - 57 or 9223372036854775783 = 2^63 - 25); on the 2 TB machine the
  matrix `-S -M 2305843009213693951 15`, which needs tables of 570 to 750 GB.
- With enough memory two runs can go side by side, one per socket (`taskset`, section 6.5).
- Afterwards: a(15) into `MORE[]` (`NMORE` 8), README and this file. DATA would have 274
  characters with a(15), more than the 260 or so that OEIS wants there, so a(15) would go into a
  b-file.

**a(16)** is out of reach of this method: about ten times the needs of a(15), some 3 TB of
memory and two days per run.

## 10. Files

- `a401435.c` (the final program of section 6.1), `Makefile`, `README.md` (method, checks, cost).
- `verify/`: `bottom_rows.py`, `crt.py`, and the prototypes `proto_a.py` and `proto_b.py`.
- `results/`, n = 14, all from jeff-model1 on Dec 9 2026: `n14.log`, `n14_transpose.log`,
  `bottom_rows_n14.log`, `n14_mod_p61.log`, `n14_mod_2e64.log`, `n14_matrix_mod_p61.log`,
  `n14_matrix_boards.log`, and the memory samples `n14_mem.log` (runs 1 and 2) and
  `n14b_mem.log` (runs 3 to 6).
- `results/`, other runs on jeff-model1: `selftest_model1.log` (Dec 2 program),
  `selftest_model1_rings.log`, `n13_model1_t96.log`, `n13_model1_rings_build.log`,
  `n13_transpose_w128.log`, and the allocator trials in `model1_tune/`.
- `results/model1_as_run/`: the Dec 2 program as it ran on the VM (`a401435_dec02.c`) and the
  four scripts of section 6.5. This is a record; the program to use is `a401435.c`.
- `results/`, laptop: the logs named in section 7 and `selftest.log`.
- On jeff-model1, `~/src/math/A401435/` (616 KB) still has the sources, binaries, scripts and
  logs. All of the sources, scripts and logs are also here, so that directory can be deleted.

## 11. Before submitting

- Re-check the live entry for edits by others. It was extended by someone else on Dec 7 2026
  (a(8), a(9)), so more terms may appear there; if they do, shorten the EXTENSIONS range
  and compare the values.
- If the LINKS line is wanted: commit and push `A401435/` first.
- The signature dates say Dec 09 2026; change them to the day of the edit.
- The Python program prints a(1)..a(5) in two seconds; `range(1, 7)` adds a(6) and takes about five minutes.
- If an editor asks how the terms were checked: the discussion note is the short answer,
  sections 5 to 8 the long one.
