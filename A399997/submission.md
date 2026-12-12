# A399997 — submission notes (draft, Oct 27-28 2026)

State of the entry when this work started: data a(3..14); Ed Pegg Jr had a
**pending edit** (#5–#8, Oct 26 2026, status "proposed") adding a(15) = 91 with the
example {0, 1, 2, 3, 24, 29, 34, 39, 44, 79, 87, 91, 95, 98, 104}, a comment with
heuristic lower bounds 103, 116, 129, 143, 159, 175, 193, 211, 229 for a(16..25),
and (in the discussion) the numbers of optimal sets for n = 3..14:
1, 1, 9, 75, 14, 1, 38, 18, 3, 16, 25, 19.

Check https://oeis.org/history?seq=A399997 before acting: the pending edit may
have been approved or changed since.

Live entry as of Oct 28 2026 (evening): a(15) approved, DATA ends at 91, b-file for
n = 3..15, no pending edit.  Pegg's bounds comment now lists lower bounds for
a(16)-a(25) (103, 116, 129, 143, 159, 175, 193, 211, 229) and adds that "the same
technique got a(15)=90, which was non-optimal".  The optimal-set counts are not in
the entry.

## 1. Discussion comment on the pending a(15) edit — DONE

Posted by Jeff Oct 27 2026 16:24 EDT (#9); Michael De Vlieger approved the a(15)
edit at 17:26 EDT ("Good to see confirmation!").  Text as posted:

> Confirmed by exhaustive search: a(15) = 91. No 15-subset of {0..105} has 92 or
> more distinct differences, and there are exactly 5 optimal sets up to reflection
> (translates not counted, as in the counts above):
> {0,1,2,3,24,29,34,39,44,79,87,91,95,98,104},
> {0,1,5,8,26,36,46,56,66,76,88,90,99,103,105},
> {0,1,2,24,29,34,39,44,74,80,88,92,96,99,105},
> {0,1,2,8,15,20,32,43,54,65,76,92,101,102,105},
> {0,2,3,11,16,21,42,49,64,69,76,93,99,101,105}.
> Branch and bound placing marks from both ends inward, with a lookahead bound on
> forced repeated differences; it reproduces a(3..14) and all the counts above
> (n = 14 takes 15 s on one GPU).  A second, independent program (branching on the
> largest difference value not yet covered) finds the same 5 sets. — _Jeff Sponaugle_

## 2. Next edit: a(16) = 103 (proved twice) and a(17) = 117 (proved Oct 28) — ready

DATA: ..., 79, 91, 103, 117

EXTENSIONS: a(16)-a(17) from _Jeff Sponaugle_, Oct 28 2026 (use the submission date)

EXAMPLE (suggested): a(16) = 103: {0, 5, 10, 14, 21, 29, 34, 69, 75, 81, 87, 92,
117, 118, 119, 120} attains 103 of the 120 available values.
a(17) = 117: {0, 1, 2, 17, 22, 38, 46, 51, 63, 69, 94, 103, 122, 126, 129, 133, 136}
attains 117 of the 136 available values.

B-FILE: the entry has a b-file for n = 3..15; extend it with "16 103" and "17 117".

COMMENTS (suggested): Pegg's comment gives lower bounds 103, 116, 129, ... for
a(16)-a(25); a(16) = 103 meets his bound and a(17) = 117 exceeds it, so it could
become "lower bounds for a(18)-a(25): 129, 143, 159, 175, 193, 211, 229.  The same
technique got a(15)=90 and a(17)=116, which were non-optimal." (bounds not re-checked
here).  Optionally: "The numbers of optimal sets up to reflection for n = 3..17 are
1, 1, 9, 75, 14, 1, 38, 18, 3, 16, 25, 19, 5, 32, 2."  That list is not in the OEIS
(search of Oct 28 2026), so it could also go in as a new sequence (offset 3, 15 terms;
the 32 optimal 16-sets are in optimal16.txt).

LINKS: Jeff Sponaugle, C and CUDA programs for A399997 (GitHub Mathpub-/A399997).

Discussion text for a(16):
> a(16) = 103 by exhaustive search: no 16-subset of {0..120} has 104 or more
> distinct differences (outside-in branch and bound, 6.2e12 nodes, CPU + GPU, about
> 45 min on two DGX Sparks; the same program reproduces a(3..15) and the counts of
> optimal sets).  Confirmed by a second, independent program that branches on the
> largest difference value not yet covered (1.3e12 nodes, 2.5 h on two Sparks).
> There are exactly 32 optimal 16-sets up to reflection (all 16-sets with at most 17
> missing values were enumerated: 1.2e13 nodes, 92 min on the GPUs of two Sparks).

Discussion text for a(17):
> a(17) = 117 by exhaustive search with the same program: no 17-subset of {0..136}
> has 118 or more distinct differences (all sets with at most 19 missing values were
> enumerated: 1.55e14 nodes, about 22 hours on the GPUs of two DGX Sparks), and there
> are exactly two optimal 17-sets up to reflection:
> {0,1,2,17,22,38,46,51,63,69,94,103,122,126,129,133,136} and
> {0,1,2,3,34,40,46,52,58,100,105,115,119,122,126,130,135}.
> This exceeds the lower bound 116 in the comment.

## Evidence

- `a399997 search 15 14 -d` logs: n15_K14_p0.log (atom1), n15_K14_p1.log (atom2);
  `a399997 summary` of both: 673,892 of 673,892 tasks, 4.306e11 nodes, R=14: 5.
- n=16: logs n16_K16_{g1,c1,g2,c2}.log, merged copy in atom1:~/A399997/n16merge;
  `a399997 summary` of the four: 12,146,750 of 12,146,750 tasks, 2.145e12 calls,
  6.164e12 nodes, "complete, no ruler with R <= 16: a(16) <= 103".
- n=16 optimal sets: `search 16 17 -s 5 -d` logs n16_K17_g1.log (atom1 GPU, residues
  0-17/36) and n16_K17_g2.log (atom2 GPU, 18-35/36), merged copy in
  atom1:~/A399997/n16k17merge; `a399997 summary`: 15,284,257 of 15,284,257 tasks,
  4.392e12 calls, 1.202e13 nodes, "R=17 (D=103): 32 rulers".  awk audit: every task
  exactly once, the solution counts on the task lines add up to the 32 S lines.  Python
  rescore: 32 sets, distinct up to reflection, each with D = 103 (optimal16.txt).  The
  CPU program (128-bit) re-ran a 1/10000 sample (1,529 tasks) and the 31 tasks with
  solutions: identical counts and the same 32 S lines (chk16k17.txt).  One search
  program only; an independent `a399997_vd 16 17` count has not been run.
- n=17: `search 17 19 -s 4 -d` logs n17_K19_{g1,g2,c2,c2a}.log, merged copy in
  atom1:~/A399997/n17merge; `a399997 summary` of the four: 2,414,242 of 2,414,242
  tasks, 5.043e13 calls, 1.551e14 nodes, "R=19 (D=117): 2 rulers", "a(17) = 117".
  An awk audit independent of the program's log parser: every task exactly once
  (16,253 CPU tasks duplicated between c2/c2a with identical counts), no malformed
  lines, 2 S lines.  Both optimal sets re-scored in Python (D = 117, R = 19).
  A 1/10000 sample (242 tasks, 240 GPU-computed) re-run on atom1's CPU (`a399997_w3`,
  chk17_s10000.log) matches the logs task by task.  An independent a399997_vd check
  (192-bit build, `17 18 -s 8`) ran 18 hours on both Sparks' CPUs and is paused about
  a third done, with no ruler with R <= 18 so far (README: "n = 17 independent check").
- Independent check (a399997_vd.c, value-driven branching, no shared code):
  agrees with all counts for n <= 13, proves a(14) <= 79; for n = 15 (K=14) finds
  exactly the same 5 optimal sets; for n = 16 (K=16) all 56,835 tasks, 1.266e12
  nodes, no ruler with R <= 16 (vd_16_16_p0.log + vd_16_16_p1.log, merged on atom1).
- n = 16 production logs: a 1/10000 sample (1215 tasks, 810 GPU-computed) re-run on
  a different machine (M1, CPU program) matches the logged node counts exactly.
