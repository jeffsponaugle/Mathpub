# Extending OEIS A285874 and its siblings

This project counts chess games from six modified starting positions. It added 19 new
terms to six OEIS sequences and corrected two published terms. All of it is now in OEIS,
approved on Oct 06–07 2026. The exact published lines are in
**[submission.md](submission.md)**.

Contents: [the problem](#the-problem) · [the technique](#the-technique) ·
[verification](#verification) · [the solutions found](#the-solutions-found) ·
[the A285877 correction](#the-a285877-correction) · [how much further](#how-much-further) ·
[machines](#machines) · [program versions](#program-versions) · [files](#files) ·
[usage](#usage)

## The problem

Each sequence counts the chess games that last exactly n plies (a ply is one move by one
side) when both sides start without some of their pieces:

| Sequence | Start position | FEN | Terms before | Terms now |
|---|---|---|---|---|
| [A285874](https://oeis.org/A285874) | no rooks | `1nbqkbn1/pppppppp/8/8/8/8/PPPPPPPP/1NBQKBN1 w - - 0 1` | a(0)–a(9) | a(0)–a(13) |
| [A285873](https://oeis.org/A285873) | no queens | `rnb1kbnr/pppppppp/8/8/8/8/PPPPPPPP/RNB1KBNR w KQkq - 0 1` | a(0)–a(9) | a(0)–a(12) |
| [A285875](https://oeis.org/A285875) | no knights | `r1bqkb1r/pppppppp/8/8/8/8/PPPPPPPP/R1BQKB1R w KQkq - 0 1` | a(0)–a(9) | a(0)–a(12) |
| [A285876](https://oeis.org/A285876) | no bishops | `rn1qk1nr/pppppppp/8/8/8/8/PPPPPPPP/RN1QK1NR w KQkq - 0 1` | a(0)–a(9) | a(0)–a(12) |
| [A285877](https://oeis.org/A285877) | no pawns | `rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1` | a(0)–a(7), a(6) and a(7) wrong | a(0)–a(10) |
| [A285878](https://oeis.org/A285878) | pawns and king | `4k3/pppppppp/8/8/8/8/PPPPPPPP/4K3 w - - 0 1` | a(0)–a(10) | a(0)–a(13) |

a(n) is the number of legal move sequences of length n from the start position. Chess
programmers call this **perft(n)**, and for the normal start position it is
[A048987](https://oeis.org/A048987). A game that ends in checkmate or stalemate before
ply n has no continuation, so it is not counted. Missing piece types can return by
promotion.

Sean A. Irvine created the six sequences in 2017 and computed their terms with the
[Chesspresso](https://github.com/BernhardSeybold/Chesspresso) Java library. Extending
them is hard because the counts grow by a factor of about 16 (pawns and king) to 30 per
ply, and about 45 without pawns. A285874 a(13) is 1,363,086,189,786,054,605. Counting
those games one at a time at 10⁹ per second would take 43 years.

Two observations make it possible:

- **The last ply never needs to be played.** At one ply from the end, the number of games
  is the number of legal moves, which a bitboard generator counts with a few instructions.
- **Most positions are reached many ways.** 1.Nf3 Nf6 2.Nc3 and 1.Nc3 Nf6 2.Nf3 reach the
  same position, so the games that follow are the same. The count from a position, for a
  given number of remaining plies, needs to be computed only once.

## The technique

All counting is done by [`perft.cpp`](perft.cpp), a multithreaded C++ program. Every
function in it is documented with its inputs, outputs and failure modes.

### Fast legal move generation

- Positions are **bitboards**: one 64-bit set of squares per piece type and per color.
  Rook, bishop and queen moves come from precomputed **magic bitboard** tables, a perfect
  hash from the blocking pieces to the attack set.
- Moves are generated **legally** with check and pin masks: the generator knows which
  pieces are pinned and which squares resolve a check, so no move is tried and taken back.
  En passant and castling are verified directly.
- **Bulk counting:** at one ply from the end, `legalMoves<Us, false>` returns the number
  of legal moves without listing them. Most of the work happens there.

### Transpositions: a shared hash table

The program caches perft(position, remaining depth) in a large hash table shared by all
threads.

- **Two independent 64-bit Zobrist keys.** Key 1 chooses the bucket; key 2, plus the
  depth, must match before an entry is used. A false hit then needs a 64-bit collision
  within one bucket: about 10⁻⁶ expected over the 10¹³ lookups of the largest run. With a
  single 64-bit key, the bits that choose the bucket would not also verify the entry, and
  the same run would expect hundreds or thousands of false hits, each one a wrong count.
- **Lockless.** Each 16-byte entry stores `data = count << 8 | depth` and
  `lock = key2 ^ data`. A thread that reads half of one write and half of another sees a
  lock that doesn't match and ignores the entry.
- **One cache line per bucket:** 8 entries in 128 bytes on Apple Silicon, 4 in 64 bytes on
  x86. When a bucket is full, the shallowest and then the smallest subtree is replaced, so
  expensive results survive.
- **Memory.** Tables ranged from 8 GB to 1.2 TB. On Linux the table is written once right
  after allocation so it is backed by 2 MB huge pages; reading it first maps the kernel's
  shared zero page, which is later split into 4 KB pages. Huge pages made the same job
  1.63× faster on a 200 GB table. The two-socket servers run under
  `numactl --interleave=all`. A table that doesn't fit in free RAM makes a run about 10×
  slower.

### The split ply: dividing the work

The program first enumerates every move sequence of k plies (the **split ply**) and
collects the **unique positions** with the number of sequences that reach each one. For
A285874, ply 5 has 734,593 unique positions reached by 4,505,624 sequences, and ply 6 has
8,095,245 reached by 106,770,421. Each unique position is a **task**: compute
perft(n − k) from it. The answer is Σ multiplicity × count, summed in 128-bit arithmetic
because totals can exceed 2⁶⁴. Positions are compared exactly, not by hash, so this step
cannot err. The task list depends only on the start position and k, so every machine
numbers the tasks the same way.

### Checkpoints and distributed runs

- Every finished task is appended to a **checkpoint** file (`--ckpt`) as
  `index key1 count`, flushed at every progress report. A restarted run reads it back,
  re-verifies each key against its task, trims a partial last line left by a crash, and
  continues. The header records the start position, depth, split ply and seed, so a
  checkpoint can't be resumed into a different run.
- A process can compute just part of a run: `--range A:B`, or `--tasks FILE` with one
  `first last+1` range per line. `--reverse` works through its list from the end.
- `--merge` combines the checkpoints of all the parts. It re-verifies every entry,
  requires every task to be present, and requires tasks computed by more than one machine
  to agree. Otherwise it prints `CONFLICT` and no total.
- **Lesson:** task costs are far from uniform. Tasks are listed in move-generation order,
  so those after White's pawn first moves (1.e4, 1.d4 and so on) come last, and they cost
  about 3× more than early ones. A machine starting early in the list therefore looks
  fast at first. Balance the work on measured rates, not on task counts.

### Rules scope

As in standard perft, the halfmove clock, the fullmove number and repetitions are
ignored, and only checkmate and stalemate end a game. The draw rules that end a game
automatically cannot act early enough to matter here. A fivefold repetition takes at
least 16 plies. The quickest dead position, king against king and minor piece after 13
captures in the no-pawn variant, could first affect a(14).

## Verification

1. **Two independent runs per term**: different Zobrist keys (`--seed`), so any hash
   collision would hit different positions; different split plies, so different task
   lists; and usually different machines, architectures (ARM and x86) and compilers
   (Apple clang and g++). Every term in this README agreed exactly in both runs
   (`runs/results.txt`).
2. **Self-test** (`./perft --test`): the Chess Programming Wiki test positions 2–6
   (including mirrored position 4), A048987, and the terms of all six sequences. Each
   depth is computed up to three ways:
   - a reference count that makes every move, and at every node checks that the
     generator and the counter agree, that incrementally updated keys equal keys
     recomputed from scratch, and that no move leaves the mover's king in check;
   - bulk counting without the hash table;
   - bulk counting with it.

   Every build was tested on every machine that used it for results. The full suite, to
   3·10¹² nodes (234 checks), ran on all six machines; some later x86 builds got a
   reduced suite, to 10¹⁰ nodes, on each server. Every run passed every check except two,
   because the table then held OEIS's old A285877 a(6) and a(7). It now holds the
   corrected values. On the current build the suite to 10¹⁰ nodes (220 checks) passes,
   and a(7) = 390020558283 was rechecked directly.
3. **[`naive.c`](naive.c)**: a second program sharing no code with `perft.cpp`. It uses a
   0x88 mailbox board, generates pseudo-legal moves, tests legality by making each move,
   and has no hashing or bulk counting. It gave identical counts for every first move of
   A285877 a(6) and a(7) (`runs/nopawns_d*_divide_naive.txt`).
4. **Stockfish 19** gave the same A285877 a(6) and a(7), with the same count for every
   first move (`runs/stockfish_nopawns_*`).
5. **Merge tests**: the merge reproduced A285874 a(9) from three overlapping parts, one of
   them computed in reverse. It refused an incomplete set, flagged a deliberately altered
   count with `CONFLICT`, and resumed a part interrupted mid-run correctly.

## The solutions found

All of these are published in OEIS. "Run 1" and "run 2" are the two independent
computations.

| Sequence | n | a(n) | Run 1 | Run 2 |
|---|---|---|---|---|
| A285874 | 10 | 53938077183794 | 46 s, M4 Max | 53 s, M4 Max |
| A285874 | 11 | 1568917594686774 | 13 min, M4 Max | 12 min, M4 Max |
| A285874 | 12 | 45144112430506979 | 3.9 h, M4 Max | 4.0 h, M4 Max |
| A285874 | 13 | 1363086189786054605 | 9 h, 3 x86 servers | 17 h, 5 machines; 193,017 tasks computed by both groups, all agreeing |
| A285873 | 10 | 52504446988449 | 28 s, Mac Studio | 31 s, M5 Pro |
| A285873 | 11 | 1417924743230683 | 5 min, Mac Studio | 5 min, M5 Pro |
| A285873 | 12 | 38045182847789814 | 74 min, M5 Pro | 74 min, M5 Pro |
| A285875 | 10 | 31936882857782 | 35 s, M4 Max | 29 s, M5 Pro |
| A285875 | 11 | 924460957058722 | 5 min, Mac Studio | 5 min, M5 Pro |
| A285875 | 12 | 26485630391196432 | 81 min, Mac Studio | M5 Pro (resumed run) |
| A285876 | 10 | 80165663096785 | 39 s, Mac Studio | 45 s, M5 Pro |
| A285876 | 11 | 2297455042438951 | 8 min, Mac Studio | 8 min, M5 Pro |
| A285876 | 12 | 65331730056646121 | 41 min, mathd (x86) | 2.0 h, M5 Pro (ARM) |
| A285877 | 6 | **8509434052** (corrected) | 0.4 s, M4 Max | 0.4 s, M4 Max; also naive.c and Stockfish |
| A285877 | 7 | **390020558283** (corrected) | 2.5 s, M4 Max | 2.5 s, M4 Max; also naive.c and Stockfish |
| A285877 | 8 | 17528222547068 | 40 s, M4 Max | 40 s, M4 Max |
| A285877 | 9 | 806635564568344 | 14 min, M4 Max; 16 min, mathg | 9 min, M5 Pro |
| A285877 | 10 | 36538968387272899 | 68 min, mathb (x86) | 3.6 h, M5 Pro (ARM) |
| A285878 | 11 | 35270612954472 | 8 s, M4 Max | 8 s, M4 Max |
| A285878 | 12 | 570918858679054 | 27 s, M4 Max | 25 s, M4 Max |
| A285878 | 13 | 9146467706177090 | 82 s, Mac Studio | 82 s, M5 Pro |

**A285874 a(13)** was the largest computation:

- **Run 1:** seed 1, split ply 5 (734,593 tasks), divided among mathd, mathb and mathg.
  The merge confirmed that every task was covered exactly once.
- **Run 2:** seed 2, split ply 6 (8,095,245 tasks). The Mac Studio worked from the front
  of the task list, and mathd, mathb, mathg and the M5 Pro from the end. Where the two
  groups met, 193,017 tasks were computed by both, mostly on different architectures,
  and every one agreed.

**OEIS status** (checked Oct 12 2026; no pending changes):

| Sequence | Published revision | Approved |
|---|---|---|
| A285874 | #16 | Oct 06 2026, Alois P. Heinz |
| A285877 | #9 | Oct 06 2026, Sean A. Irvine, who added a comment on the Chesspresso bug |
| A285878 | #14 | Oct 06 2026, Alois P. Heinz |
| A285873, A285875, A285876 | #18, #16, #14 | Oct 07 2026, Michael De Vlieger |

## The A285877 correction

OEIS had a(6) = 8509434855 and a(7) = 390020597683. The correct values are
**8509434052** and **390020558283**: 803 and 39,400 fewer. Three independent programs
agree on the corrected values, with the same count after each of White's 50 first moves:
`perft.cpp`, `naive.c` and Stockfish 19.

**Finding the cause.** The OEIS terms came from Chesspresso, so we ran Chesspresso itself
([`chesspresso/CPDivide.java`](chesspresso/CPDivide.java), the same recursion as the
original computation). It reproduced 8509434855. Comparing its per-move counts with ours
put all 803 extra games under 1.Rxh8, the rook capturing from h1 to h8 along the empty
h-file. Following the difference down one move at a time led to an illegal castle.

**The bug** is in Chesspresso 0.9.2's `Position.java`:

1. **Rights not cleared** (lines 828–838). Castling rights are updated with an
   `if ... else if` chain over the corner squares, so a move touching two corners updates
   only the first. After 1.Rxh8 the h1 test clears White's kingside right, and the test
   that should clear Black's (its h8 rook was just captured) is never reached.
2. **Rook not checked** (lines 1643–1656). Castling is generated when the right is set
   and the squares are empty and safe, without checking that the rook is on its corner.
3. **Rooks created** (lines 721–725). Castling moves the rook by toggling the bits of its
   two squares. With no rook on h8, the toggle puts rooks on both f8 and h8.

In `1. Rxh8 Nf6 2. Rh1 Ba3 3. Ra2 O-O`, Black castles at ply 6 without a rook:

```
before 3...O-O   rnbqk3/8/5n2/8/8/b7/R7/1NBQKBNR b kq - 4 3
after            rnbq1rkr/8/5n2/8/8/b7/R7/1NBQKBNR w - - 5 4   (black rooks on a8, f8 and h8)
```

Ply 6 is the first ply at which Black can castle in this variant, which is why the error
starts at a(6).

**Confirmation.** [`chesspresso/perft_cpbug.cpp`](chesspresso/perft_cpbug.cpp) is
`perft.cpp` with only this behaviour added (compile with `-DCHESSPRESSO_BUG`). It
reproduces OEIS's old a(5) = 191462298, a(6) = 8509434855 and a(7) = 390020597683
exactly. The essential difference is one line:

```cpp
// perft.cpp: each corner square clears its own right, independently
const int nc = p.castle & CastleMask[from] & CastleMask[to];

// perft_cpbug.cpp, imitating Chesspresso: only the first matching test fires
int nc = p.castle;
if (from == A1 || to == A1) nc &= ~2;
else if (from == H1 || to == H1) nc &= ~1;
else if (from == A8 || to == A8) nc &= ~8;
else if (from == H8 || to == H8) nc &= ~4;
...
```

**The other sequences.** The bug needs a rook to travel between opposite corners, which
needs a completely empty a- or h-file. With pawns on the board that takes many plies.
Comparing the bug imitation with the correct program:

- **A285873, A285875, A285876** (no queens, knights, bishops): no published term from
  Chesspresso is affected, since all agree through a(9). Chesspresso would first have
  been wrong at a(10), too high by 132, 34,881 and 9,176 respectively. Those a(10) values
  come from this program, so they are correct.
- **A285874, A285878** (no rooks; pawns and king): there is no castling, so the bug can't
  occur.

The full evidence, as submitted, is in
[submission.md](submission.md#a285877--chess-games-after-n-plies-starting-without-pawns-correction).

## How much further?

Each further term costs about 15–25 times the previous one in time, depending on the
sequence and on how much of the tree fits in the hash table. For A285877, using the a(10)
timings and the measured speeds of these machines (mathd ≈ mathb; mathg, the M5 Pro and
the Mac Studio each about 0.3–0.35 of mathb):

| Term | Approx. value | One run on the cluster | Verified (two runs) |
|---|---|---|---|
| a(11) | 1.7 × 10¹⁸ | about 10 hours | about 1 day |
| a(12) | 7.6 × 10¹⁹ | about 12 days | 3–4 weeks of every machine |
| a(13) | 3.5 × 10²¹ | about a year | out of reach |

These estimates are good to about ±50%. a(12) is about the size of standard chess
perft(14), first computed in 2013. a(13) is larger than perft(15), which was computed in
2017 with a GPU program on a cluster of NVIDIA DGX-1 servers
([Chess Programming Wiki](https://www.chessprogramming.org/Perft)). No code changes are
needed for larger terms: totals are 128-bit, and the table skips counts it can't hold.

## Machines

| Name | Hardware | RAM | Table | Role |
|---|---|---|---|---|
| M4 Max (laptop) | MacBook Pro, 14 cores | 36 GB | 8 GB | A285874 a(10)–a(12), early sibling terms, coordination |
| M5 Pro | MacBook Pro, 18 cores | 64 GB | 32 GB | the second run of most sibling terms; A285873 a(12); part of A285874 a(13) run 2 |
| Mac Studio | M2 Ultra, 24 cores | 64 GB | 24–32 GB | sibling confirmations, the naive a(7) check, Stockfish, the front of A285874 a(13) run 2 |
| mathd | 2× Xeon Platinum 8168, 48 cores / 96 threads | 754 GB | 600 GB | A285874 a(13) runs 1 and 2, both merges; A285876 a(12) |
| mathb | 2× Xeon Platinum 8268, 48 cores / 96 threads | 754 GB | 600 GB | A285874 a(13) runs 1 and 2; A285877 a(10) |
| mathg | 2× Xeon Gold 5315Y, 16 cores / 32 threads | 1.5 TB | 1.2 TB | A285874 a(13) runs 1 and 2 (at about 0.3× mathd's rate); A285877 a(9) |

## Program versions

Every log starts with `build: <source hash> <compiler> <arch>`.

| Source hash | Change | Used for |
|---|---|---|
| `71656dc13d5c` (`runs/perft_v1.cpp`) | first version; power-of-two tables | M4 Max runs; M5 Pro runs before 09:45 Oct 03 |
| `7c75e38c1115` | portable (x86 and ARM), any table size, build stamp | all Mac Studio runs, including the front of A285874 a(13) run 2; A285877 a(9) on mathg; first x86 validation |
| `452923c2df94` | huge-page fix on Linux | validation on mathb |
| `f938ceff9324` | task lists, `--range`, `--reverse`, `--merge` | A285874 a(13) run 1 shares (`perft3`) |
| `7de4dcb9ad85` (`runs/perft_7de4dcb9ad85.cpp`) | hardened checkpoint reading | later runs on the M5 Pro and the x86 servers: the siblings' a(12), A285877 a(10), the phase-2 and run-2 parts of A285874 a(13), and both merges |
| `9a706bed856a` | documentation comments throughout; self-test table updated to the published OEIS terms; errors reported for an unusable checkpoint file, a malformed `--tasks` line or a failed thread creation | current `perft.cpp` |

The move generator and counting logic are unchanged since v1. Later versions change only
memory handling, the driver and checkpoint I/O. `9a706bed856a` differs from
`7de4dcb9ad85` in comments, in the self-test's expected values, and in that error
handling. A token-by-token comparison of the two sources confirms that the move
generator, counting and hash-table code did not change.

Earlier versions had these failure modes, now fixed:
- `perft` crashed if a new checkpoint file couldn't be created. It also ran without
  checkpointing if the file couldn't be reopened for appending, and would have
  overwritten an existing checkpoint it couldn't read.
- A malformed line in a `--tasks` file silently ended the task list. A later `--merge`
  would have reported the missing tasks.
- `naive` overflowed an array with more than 64 threads, and silently printed wrong
  counts for a depth or thread count of 0.

None of these could have changed a published value. A truncated task list leaves tasks
missing, which the merge refuses, and every merge covered every task. The checkpoint
problems could crash a run or lose work, but never miscount. `naive` always ran with a
positive depth and at most 24 threads.

## Files

- **Programs**
  - [`perft.cpp`](perft.cpp): the counting program.
  - [`naive.c`](naive.c): the independent cross-check.
  - [`chesspresso/CPDivide.java`](chesspresso/CPDivide.java): runs Chesspresso's own
    perft, split by first move. `chesspresso/Chesspresso-master/` is the library's source
    (third party, unmodified).
  - [`chesspresso/perft_cpbug.cpp`](chesspresso/perft_cpbug.cpp): `perft.cpp` plus the
    bug imitation.
- **Running jobs**
  - `build.sh`: builds `perft` and `naive`, stamping the source hash, compiler and
    architecture.
  - `extend.sh`: runs a job file (`variant depth split1 split2 [split3]`) for the seeds in
    `$SEEDS`. `jobs_*.txt` are the job lists.
  - `run_queue.sh`, `studio_chain.sh`, `run_a12.sh`, `verify_a13.sh`: the queues of
    individual machines.
  - `collect.sh`: pulls logs from all machines into `runs/<machine>/` and appends agreeing
    results to `runs/results.txt`.
  - `sf_move.sh`: Stockfish's count after one first move of the no-pawn position.
- **Distributed A285874 a(13)**
  - `assign.py`: splits a run's tasks among machines in weighted, interleaved blocks.
  - `rebalance.py`: moves the unfinished tail of one machine's list to the others'
    phase-2 lists. `phase2.sh` runs a machine's phase-2 list, and `after_a13.sh` starts its
    next job afterwards.
  - `merge_a13.sh`: run 1's merge on mathd, retried until the parts cover every task.
  - `coord_a13v.sh`: run 2's coordinator on the laptop. It merges all five checkpoints on
    mathd when the two groups meet, then stops every machine.
  - `tasks_*.txt`: task lists (`first last+1` per line). Earlier lists are in `runs/`.
- **Results**: `runs/` holds the logs, checkpoints, self-test logs, `results.txt`, the
  A285877 per-move breakdowns from all three programs, and the exact sources of two
  earlier versions: `perft_v1.cpp` (`71656dc13d5c`) and `perft_7de4dcb9ad85.cpp`.

Each of the project's programs and scripts starts with a header describing its purpose,
inputs, outputs and failure modes, and every function is documented the same way. The
source snapshots in `runs/` are kept exactly as they were run.

## Usage

```
./build.sh
./perft --test --max 3000000000000 --hash 8192                     # validation suite
./perft --variant norooks --depth 11 --hash 8192 --split 5 --seed 1 --ckpt runs/x.ckpt
./perft --variant nopawns --depth 6 --divide                        # count after each first move
./perft --fen "<FEN>" --depth 7                                     # any position
./naive "rnbqkbnr/8/8/8/8/8/8/RNBQKBNR w KQkq - 0 1" 6 8            # independent check, 8 threads
# a distributed run: each machine computes its share, then the checkpoints are merged
python3 assign.py 734593 done.ckpt 2000 mathd=1.0 mathb=1.05 mathg=0.3
./perft --variant norooks --depth 13 --split 5 --seed 1 --tasks tasks_mathd.txt --ckpt part.ckpt
./perft --variant norooks --depth 13 --split 5 --seed 1 --merge a.ckpt,b.ckpt,c.ckpt
```

Variants: `std noqueens norooks noknights nobishops nopawns pawnsking`. Choose a `--hash`
size in MB that fits in free RAM. On Linux, run large tables under
`numactl --interleave=all`. To reproduce the Chesspresso values, see the headers of
`chesspresso/CPDivide.java` and `chesspresso/perft_cpbug.cpp`.
