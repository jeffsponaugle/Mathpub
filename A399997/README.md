# A399997 — maximum number of distinct differences of an n-set in {0, ..., n(n-1)/2}

[A399997](https://oeis.org/A399997): a(n) is the maximum number of distinct positive
differences of an n-element subset of {0, 1, ..., M}, M = n(n-1)/2.

    n     3  4  5   6   7   8   9  10  11  12  13  14  15   16   17
    a(n)  3  6  9  13  19  26  32  40  49  58  68  79  91  103  117

a(3..14): Wujie Gu (Zenodo 10.5281/zenodo.22302268), a(13) Sean A. Irvine.
a(15) = 91: Ed Pegg Jr (Oct 26 2026); this work proved it by exhaustive search, and
the edit was approved Oct 27 with that confirmation.  a(16) = 103 is proved here by
two independent programs (Oct 27 2026), with exactly 32 optimal 16-sets, and
a(17) = 117 by exhaustive search (Oct 28 2026; the previous lower bound was 116),
with exactly two optimal 17-sets; see below.

## Reformulation

An n-set has exactly M pairs and the container offers exactly M values 1..M, so
with D distinct differences, R = M - D is at the same time the number of repeated
pairs ("collisions") and the number of values in 1..M that are not differences
("holes"); a(n) = M - min R.  Translate the set to start at 0; it ends at some
L <= M, and the values L+1..M are holes, so L >= M - R.

## Programs

| file | what it does |
|---|---|
| `a399997.c` | Exhaustive branch and bound (CPU, pthreads). Marks are placed from both ends inward, extending the shallower side; prunes on collisions, on holes no future mark can fill (a union of intervals, computed by dilation), and on a lookahead: the sum of the r smallest per-position collision counts. Tasks + append-only log = checkpoint; `-p i-j/m` partitions; `summary` merges logs. 128-bit sets (n <= 16) by default, `make a399997_w3` for 192-bit (n <= 20). Also `lb` (simulated annealing lower bounds), `brute`, `rescore`, `selftest`. |
| `a399997_cuda.cu` | The same search on the GPU (DGX Spark GB10, sm_121): one thread per task as an explicit-stack state machine, same task list and log format, identical per-task node counts. When the queue runs dry the host splits the stacks of busy threads into new work items, so large tasks do not leave a tail. `make cuda` (W=4: n <= 16), `make cuda W=5` (n <= 18). Compiles without CUDA as a host emulation (`make a399997_emu`). |
| `a399997_vd.c` | Independent check with a different algorithm (no shared search code): branches on the largest unresolved difference value (a hole, or covered by a new mark next to a placed one, or by two new marks). `-p i/m` partitions, `-o LOG` resumable log, `merge` combines logs; tasks run largest spans first. 128-bit sets (n <= 16) by default, `make a399997_vd_w3` for 192-bit sets (n <= 20; same tasks, node counts and logs for n <= 16, about 1.7x slower). |

All of them reproduce a(3..14) and Ed Pegg's counts of optimal sets (up to
reflection; translates not counted): 1, 1, 9, 75, 14, 1, 38, 18, 3, 16, 25, 19
(`a399997_vd` the counts for n <= 13).
`a399997` and `a399997_cuda` give identical per-task node counts (checked on full
runs for n = 12, 13 with and without GPU work splitting, and for both bitset widths).

Speed: the n = 14 optimality proof (no 14-set with 80 differences) takes 1.4e10
nodes, 15 s on one GB10 GPU (Gu: 1.3e13 nodes, 10.4 h on 12 threads).  A Spark
CPU (19-20 threads) does about 2.3e8 nodes/s, its GPU about 7-9e8 nodes/s;
`__launch_bounds__` occupancy variants (-DMINB) did not help.

## Results

### a(15) = 91 (proved Oct 27 2026)

`a399997 search 15 14 -d`, split over both Sparks (CPU): all 673,892 tasks, 4.3e11
nodes, about 15 minutes per Spark.  No 15-set has 92 or more distinct differences,
and there are exactly 5 optimal sets up to reflection:

    0 1 2 3 24 29 34 39 44 79 87 91 95 98 104      (L = 104, Pegg's example)
    0 1 5 8 26 36 46 56 66 76 88 90 99 103 105
    0 1 2 24 29 34 39 44 74 80 88 92 96 99 105
    0 1 2 8 15 20 32 43 54 65 76 92 101 102 105
    0 2 3 11 16 21 42 49 64 69 76 93 99 101 105

### a(16) = 103 (proved Oct 27 2026)

Lower bound 103 (Pegg; also found by `a399997 lb 16`):
{0, 5, 10, 14, 21, 29, 34, 69, 75, 81, 87, 92, 117, 118, 119, 120}.

Upper bound: `search 16 16 -s 5 -d` (no 16-set with R <= 16, i.e. D >= 104), all
12,146,750 tasks, 2.145e12 calls, 6.164e12 nodes, about 45 minutes on both Sparks
(GPU residues 0-12 and 18-30 of 36, CPU 13-17 and 31-35; the GPU finished the last
CPU tasks).  `a399997 summary` of the four logs: complete, no ruler with R <= 16.

All optimal 16-sets: `search 16 17 -s 5 -d` (all rulers with R <= 17) on both GPUs
(`a399997_cuda` W=4; residues 0-17 of 36 on atom1, 18-35 on atom2), Oct 28 14:16 to
15:48.  `a399997 summary` of n16_K17_g1.log and n16_K17_g2.log (merged copy in
atom1:~/A399997/n16k17merge): all 15,284,257 tasks, 4.392e12 calls, 1.202e13 nodes,
R = 17: 32 rulers.  The awk audit agrees (every task exactly once, the solution counts
on the task lines add up to the 32 S lines, nothing malformed), and all 32 re-score
in Python to 103 distinct differences, no two of them equal or mirror images.  So
there are exactly 32 optimal 16-sets up to reflection: 28 of span 120, 2 of span 119
and 2 of span 118, listed with their holes in `optimal16.txt`.  Pegg's example is the
mirror image of 0 1 2 3 28 33 39 45 51 86 91 99 106 110 115 120.

### a(17) = 117 (proved Oct 28 2026)

`search 17 19 -s 4 -d` (2,414,242 tasks, all rulers with R <= 19, i.e. D >= 117),
Oct 27 12:55 to Oct 28 13:41 on both Sparks:

- GPU residues 0-15 of 36 (atom1, `a399997_cuda` built with W=5): 6.712e13 nodes,
  19.2 h, no ruler with R <= 19.
- GPU residues 16-31 (atom2): 6.968e13 nodes, 19.9 h, the two rulers below.
- Residues 32-35: 16,253 tasks on atom2's CPU (`a399997_w3`), paused for the n = 16
  check, the rest on both GPUs from Oct 28 11:05 (32-33 on atom1 from a copy of the
  CPU log, `n17_K19_c2a.log`; 34-35 on atom2, `n17_K19_c2.log`), 2.6 h each: nothing.

`a399997 summary` of the four logs (merged copy in atom1:~/A399997/n17merge): all
2,414,242 tasks, 5.043e13 calls, 1.551e14 nodes, R = 19: 2 rulers, none with R <= 18.
An awk audit of the logs that does not use the program's parser agrees: every task
is there exactly once (the 16,253 CPU tasks are in both copies of the CPU log, with
identical counts), no malformed lines, and the only S lines are these two.  So no
17-set has 118 or more distinct differences, a(17) = 117 (previous lower bound 116),
and there are exactly two optimal 17-sets up to reflection:

      0 1 2 17 22 38 46 51 63 69 94 103 122 126 129 133 136     (L = 136)
      0 1 2 3 34 40 46 52 58 100 105 115 119 122 126 130 135    (L = 135)

Re-scored in Python: 17 marks, 117 distinct differences each; the holes in 1..136
are 27 54 55 58 74 79 89 96 97 99 106 108 110 113 115 117 118 123 130 and
23 27 28 29 36 41 62 87 91 93 94 106 107 108 109 110 111 131 136.

### n = 18 (sized Oct 28 2026, not run)

Pegg's lower bound is a(18) >= 129 (M = 153, R = 24).  `search 18 23 -s 5 -d` (all
rulers with R <= 23, i.e. D >= 130; 67,100,277 tasks) would either prove a(18) = 129
or find a better set.  A systematic 1/1000 sample of it (67,101 tasks: residue 0 of
2000 on atom1's GPU, residue 1000 on atom2's; logs n18_K23_a.log and n18_K23_b.log in
~/A399997/n18size) took 6.209e12 nodes, about 50 minutes per GPU at 8.5e8 nodes/s,
and found no ruler with R <= 23.  The two halves extrapolate to 6.6e15 and 5.8e15
nodes, and the first 1/10000 of the tasks (the start of the same logs) to 6.1e15.  The
work is spread out: the heaviest sampled task is 1% of the sample, the top 100 are 38%
and the top 1000 86%.  So the full run is about 6.2e15 nodes: roughly 6 weeks on both
GPUs, about 5 with both CPUs added (`a399997_w3`).  It can reuse the sample logs:
`-p 0-999/2000 -o n18_K23_a.log` on one Spark and `-p 1000-1999/2000 -o n18_K23_b.log`
on the other skip the tasks already done.

### Numbers of optimal sets

Up to reflection and translation, for n = 3..17:

    1, 1, 9, 75, 14, 1, 38, 18, 3, 16, 25, 19, 5, 32, 2

(n = 3..14 from Ed Pegg and reproduced here; n = 15, 16, 17 from this work).
This sequence is not in the OEIS (search of Oct 28 2026).

### Independent checks

- `a399997_vd` (value-driven branching, no shared search code) reproduces all
  counts for n <= 13 and proves a(14) <= 79.
- **n = 15 confirmed:** `a399997_vd 15 14` (1.04e11 nodes, 22 min on atom1) finds
  no 15-set with D >= 92 and exactly the same 5 optimal sets as the main search
  (the two lists diff as identical).
- **n = 16 production data:** a systematic 1/10000 sample of the n = 16 tasks (1215
  tasks, 810 of them computed by the GPUs in production) re-run on the M1 with the
  CPU program gives node counts identical, task by task, to the logs.  The a(16)
  witness was re-scored in Python (103 distinct differences, span 120).
- **n = 16 confirmed:** `a399997_vd 16 16` split over both Sparks' CPUs (`-p 0/2`
  on atom1, `-p 1/2` on atom2, 2.5 h each), `a399997_vd merge` of the two logs: all
  56,835 tasks, 1.266e12 nodes, no ruler with R <= 16.  So a(16) = 103 rests on two
  programs with different branching and no shared search code.
- **n = 16 optimal sets (GPU data):** the systematic 1/10000 sample of the K = 17 tasks
  (1,529 tasks, all computed by the GPUs) and the 31 tasks that hold the 32 optimal
  sets, re-run on atom1's CPU with the 128-bit `a399997` (40 s; chk16k17.sh and its
  report chk16k17.txt in atom1:~/A399997/n16k17merge), give calls, nodes and solution
  counts identical, task by task, to the GPU logs, and the same 32 S lines.  The count
  itself rests on one search program; `a399997_vd 16 17` would check it independently
  (not run).
- **n = 17 production data:** the systematic 1/10000 sample of the n = 17 tasks (242
  tasks, 240 of them computed by the GPUs in production, 8.7e9 nodes) re-run on
  atom1's CPU with `a399997_w3` gives calls, nodes and solution counts identical, task
  by task, to the logs (8 minutes).
- **n = 17 independent check (about a third done, paused Oct 29):**
  `a399997_vd_w3 17 18 -s 8` will show that no 17-set has R <= 18, i.e. a(17) <= 117,
  with the value-driven algorithm (1,730,540 tasks; log header hash b24b1980621dd23d).
  It ran on both Sparks' CPUs (19 threads each; atom2 the even tasks, `-p 0/2`, atom1
  the odd ones, `-p 1/2`) from Oct 28 20:13 to Oct 29 14:25: 49,407 + 47,835 tasks done,
  largest spans first, 2.39e12 nodes on each Spark, no ruler with R <= 18 so far.
  Against the sizing sample below that is about a third of the work, with 1.3-2 days
  on both CPUs left (the ~19 tasks per Spark that were running restart from scratch).  The 192-bit build
  writes logs identical to those of the 128-bit build that confirmed n = 16 (n = 8..13
  in full, a 1/20 sample of n = 15, and a 1/200 sample of n = 16 whose 285 tasks also
  match the production logs of the n = 16 check task by task); and a unit test checks
  every bit-set helper against a plain
  array model at all bit positions and shift amounts, plus `place()` and the hole step
  for n = 8..20.  A 1/1000 sizing sample (1,730 of its 1,731 tasks, 1.17e10 nodes; the
  last task was stopped unfinished) puts the whole run at 1.6e13 nodes or more: about
  2-3.5 days on both Sparks' CPUs.  The sample is in atom2's vd_17_18_p0.log and is
  skipped on resume.  To restart after an interruption (binaries in ~/A399997/new2 on
  both Sparks; finished tasks are skipped):

      atom2:  (setsid nohup ./run_vd17_p0.sh ./new2/a399997_vd_w3 > /dev/null 2>&1 &)
      atom1:  (setsid nohup ./run_vd17_p1.sh ./new2/a399997_vd_w3 > /dev/null 2>&1 &)
      then:   ./new2/a399997_vd_w3 merge vd_17_18_p0.log vd_17_18_p1.log

## Running

    make && ./a399997 selftest                  # a(3..12) + counts, a few seconds
    make a399997_w3 a399997_vd a399997_vd_w3    # 192-bit CPU build (n >= 17), checkers
    ./a399997 search 15 14 -d                   # all optimal 15-sets
    ./a399997 search 16 16 -s 5 -p 0-17/36 -o n16_a.log   # one share of a run
    ./a399997 summary n16_*.log                 # combine the shares
    make cuda && ./a399997_cuda search 16 16 -s 5 -p 18-35/36 -o n16_b.log
    ./a399997_cuda search 16 17 -s 5 -d -p 0-17/36 -o n16_K17_g1.log   # optimal 16-sets
    make cuda W=5 && ./a399997_cuda search 17 19 -s 4 -d -p 0-15/36 -o n17_a.log
