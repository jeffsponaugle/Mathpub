# A003034: Sylvester's problem, the minimal number of ordinary lines

Given n points in the plane, not all on one line, an *ordinary line* is a line through exactly two of them. [A003034](https://oeis.org/A003034)(n) is the smallest possible number of ordinary lines. The OEIS entry (rev #27, May 2026) stops at a(14).

| n | 15 | 16 | 17 | 18 | 19 | 20 | 21 |
|---|---|---|---|---|---|---|---|
| a(n) | 9 | 8 | **12** | 9 | **12** | 10 | 14 or 15 |
| source | Bu, Gill, Yi 2026 (confirmed here) | known | new | known | new | known | lower bound new, search running |

* a(n) = n/2 for even n from 6 to 24: Csima and Sawyer's bound a(n) >= 6n/13 meets Böröczky's examples.
* a(15) = 9 is the result of the preprint of Bu, Gill and Yi (Sept 2026, [Zenodo](https://doi.org/10.5281/zenodo.23343345)). The searches here confirm it, also for pseudolines.
* a(17) = 12 and a(19) = 12 are new; the literature had 8..12 and 9..12.
* a(21) >= 14 (literature: 10..15): no arrangement of 21 pseudolines has 12 or fewer simple points, and exactly three types have 13, none of which can be drawn with straight lines. Levels 12 and 13 have each been run twice, the second time with the other symmetry representative; both runs of level 13 give the same three types (second run finished Nov 12 2026). Level 14, which would decide between 14 and 15, was stopped on Nov 12 2026 at 221 of 2400 parts (none of the 25 types found in them can be drawn with straight lines); the rest would take about five days on the three machines, see "Running a level on several machines".

`submission.md` has the proposed OEIS edit and the full list of evidence.

## Method

Work in the dual: n lines, not all through one point, and a *simple point* is a point on exactly two of them. With t_k the number of points on exactly k lines, Euler's formula gives

    t_2 = 3 + sum_{k>=4} (k-3) t_k + sum over faces (sides - 3)

so an arrangement with t_2 <= T has only T - 3 to spend on points of multiplicity 4 or more and on faces that are not triangles.

1. **Search.** Put one line at infinity. The others form a wiring diagram that is swept from left to right; each step is a crossing of k >= 2 adjacent wires. The search builds every sweep whose budget is not exceeded, in a normal form for crossings that commute, and prints one representative of every isomorphism class of the resulting point-line incidence structures. This enumerates arrangements of *pseudolines*, which include all arrangements of lines.
2. **Realizability.** Every structure found is tested for a straight-line realization: Pappus and Desargues configurations whose conclusion fails (hand-checkable certificates), then exact algebra (a projective frame, one unknown, gcd of the collinearity conditions, Sturm count of real roots).
3. **Upper bounds.** Böröczky's examples, checked in exact arithmetic: a regular octagon with its center and the 8 directions of its sides and diagonals (17 points, 12 ordinary lines); a regular decagon with 9 of its 10 directions, leaving out one that is not parallel to a side (19 points, 12 ordinary lines).

Result of the searches:

| lines | at most | types found | realizable |
|---|---|---|---|
| 15 | 8 simple points | 0 | |
| 17 | 11 | 4 (three with 10 simple points, one with 11) | none: all violate Pappus |
| 19 | 11 | 1 (11 simple points) | no: violates Pappus |
| 21 | 12 | 0 | |
| 21 | 13 | 3 (all with 13 simple points; the same three in both runs) | none: all violate Pappus |
| 17 | 12 | 258 | exactly 2, both with 12: the octagon set, and a regular nonagon with 8 of its 9 directions |
| 18 | 9 | 1 | Böröczky's set |
| 19 | 12 | 42 | exactly 1: the decagon set |
| 20 | 10 | 1 | Böröczky's set |

So 17 is the smallest n for which some arrangement of n pseudolines has fewer simple points than every arrangement of n lines (10 against 12). `certificates.txt` lists the five non-realizable arrangements with a Pappus certificate each; `results/n21_T13_certificates.txt` does the same for the three types of 21 pseudolines. The last four rows are positive controls: the search at the known minimum finds the known examples, and shows that the set of 19 points with 12 ordinary lines is unique.

## Programs

* `a003034.c` is the first search program. Pruning: the Euler budget, a bound on the faces that can no longer become triangles, and a canonical choice of the line at infinity. Work units are logged, so a run can be resumed, and a unit that grows too large hands its unvisited subtrees back to the queue.
* `verify/a003034_verify.c` is a second search program, written in a separate session without reading the first. It uses a different normal form, a different choice of the line at infinity and different extra bounds; its "pure" mode uses the Euler budget alone. With all its bounds on it visits 40 to 90 times fewer nodes, so it was used for 21 lines. `verify/REPORT.md` is its own report; its addendum lists the three later changes (a size limit, `-part i/k`, work sharing between threads), none of which changes the nodes visited.
* `realize.py` tests realizability (Pappus and Desargues filters, exact algebra). `realize_check.py` is a second implementation of the algebra that tests every structure from 20 projective frames.
* `certify.py` prints Pappus and Desargues certificates that can be checked by hand.
* `boroczky.py` counts the lines of the examples in exact arithmetic over Q(sqrt 2) and Q(sqrt 5); with `-blocks` it prints them in the format of the search programs.
* `verify/iso_check.py` compares two class lists and prints the bijection of the lines.
* `cluster/` has the job queue scripts for running a level in parts on several machines: `runq2.sh` (runner), `merge_parts.py`, `status.sh`, `collect.sh`, `pause14.sh`, and the queue files of the three machines (`queue_vm*.txt` up to level 13, `queue13x_vm*.txt` for the second run of level 13, `queue14_vm*.txt` for level 14).

Both search programs give the same class lists, up to isomorphism, for the first three rows of the table above. The 21-line levels and the positive controls were run with the second program only; levels 10 to 13 of 21 lines were repeated with its `-lexmax` option, which searches the other representative of every symmetry class (levels 10, 11 and 12 empty again; level 13 the same three types, compared in `results/n21_T13_lexmax_iso.txt`). Both reproduce a(3)..a(16), the number of simple wiring diagrams ([A006245](https://oeis.org/A006245)) and the complete list of arrangements of up to 9 pseudolines (1, 2, 4, 9, 22, 65, 365 types for n = 3..9), with and without pruning. The simplicial arrangements (every face a triangle) in the class lists for 12 to 21 lines agree with Cuntz's catalogue of simplicial arrangements with up to 27 lines ([arXiv:1108.3000](https://arxiv.org/abs/1108.3000)); the table is in `submission.md`, section 5.

## Build and run

```
make && make test                       # program 1 and its self test (seconds)
./a003034 -n 17 -T 11 -t 96 -list       # all types of 17 pseudolines with <= 11 simple points
./a003034 -n 15 -T 9 -list | python3 realize.py

cd verify && make && make test          # program 2 and its self test
./a003034_verify 19 11 -t 22 -fast -key 3,0,7 > n19_T11.out
./a003034_verify 17 11 -t 22            # "pure": Euler budget only
./a003034_verify 21 12 -t 96 -fast -key 3,0,7 -split 2 -part 7/40 > n21_T12_part07.out   # one of 40 parts
python3 ../cluster/merge_parts.py n21_T12_part*.out     # put the 40 reports together

python3 realize.py FILE                 # realizable or not, for every type in a class list
python3 certify.py FILE                 # Pappus / Desargues certificates
python3 realize_check.py FILE           # second algebra, for the types without a certificate
python3 boroczky.py                     # line counts of the examples
```

## Running a level on several machines

Every machine has a copy of `verify/` with the program, `runq2.sh` and a queue file with one job per line. A job is one part of a level (`-split D -part i/k`); a runner takes the next free job, writes `results/<job>.out` and `.err`, and marks it `.done`.

```
cluster/status.sh                 # from the Mac: what every machine is doing
cluster/collect.sh                # fetch finished reports, merge the parts, run the realizability tests
touch HALT                        # on a machine, in verify/: every runner stops after its current job
./runq2.sh -clean                 # on a machine, after a crash or reboot: forget the jobs that were cut off
for w in 1 2; do (QUEUE=queue14.txt EXE=./a003034_verify2 AFTER=queue.txt nohup ./runq2.sh > runq14.$w.log 2>&1 < /dev/null &); sleep 2; done
                                  # ... and start the level-14 runners again (they wait for the jobs of queue.txt)
for w in 1 2; do (QUEUE=queue13x.txt EXE=./a003034_verify2 nohup ./runq2.sh > runq13x.$w.log 2>&1 < /dev/null &); sleep 2; done
(nohup ./pause14.sh > pause14.log 2>&1 < /dev/null &)
                                  # how the second run of level 13 was started (finished Nov 12), with level 14 stopped until it had ended
```

A queue file can be changed while runners are working: upload the new file under another name and `mv` it over the old one. A part must never be in the queue of two machines.

**State since Nov 12 2026, 18:03 UTC: everything is stopped.** No runner and no search job is running on the three machines, and each `verify/` there has a `HALT` file. Level 14 stands at 221 of 2400 parts (jeff-model1 101 of its 1383, jeff-model3 73 of 667, jeff-model2 47 of 350); all reports are in `results/` on the machines and, collected, in `verify/results/` here. To take level 14 up again, on each machine in `verify/`:

```
rm HALT
./runq2.sh -clean
for w in 1 2; do (QUEUE=queue14.txt EXE=./a003034_verify2 nohup ./runq2.sh > runq14.$w.log 2>&1 < /dev/null &); sleep 2; done
```

About 2179 parts (1.3e14 nodes) are left, 117 hours with the three machines together.

Two sets of runners on one machine share the CPU evenly, whatever their nice values: the jobs of one ssh session form one systemd scope, the kernel divides the CPU between scopes, and nice only orders jobs inside a scope. To put one run ahead of another, stop the other one: `pause14.sh` kept the level-14 jobs stopped while the second run of level 13 was working and let them continue afterwards.

## Timings

Nodes are search tree nodes; the two programs are not comparable node for node.

| lines, at most | program 1 | program 2, all bounds | program 2, Euler budget only |
|---|---|---|---|
| 17, 11 | 2.0e11 nodes, 27 min on jeff-model1 (96 threads) | 5.4e9 nodes, 2 min on jeff-model2 (22 threads) | 1.7e11 nodes |
| 19, 10 | 4.3e11 nodes, 41 min on jeff-model1 | 4.8e9 nodes, 2 min on jeff-model2 | 2.7e11 nodes |
| 19, 11 | 3.0e12 nodes, 4.7 hours on jeff-model1 | 3.9e10 nodes, 15 min on jeff-model2 | 2.2e12 nodes, 5.6 hours on jeff-model2 |
| 21, 10 | | 2.4e10 nodes, 6 min on jeff-model3 (44 threads) | |
| 21, 11 | | 2.3e11 nodes, 51 min on jeff-model3 | |
| 21, 12 | | 2.1e12 nodes in 40 parts, 3.6 hours on jeff-model1 and jeff-model3 together | |
| 21, 13 | | 1.8e13 nodes in 240 parts, about 20 hours on the three machines together; second run (`-lexmax`) 2.5e13 nodes in 400 parts, 22 hours | |

Each level costs 8 to 10 times the one before it. Settling a(21) needs every level up to 14: level 14 is about 1.5e14 nodes (five and a half days on the three machines, which together do 3.2e8 nodes per second).

## Results

`results/` holds the reports of program 1 and the realizability logs; `verify/results/` holds the reports of program 2 (file names `n<lines>_T<max simple points>_<mode>_<machine>.out`).
