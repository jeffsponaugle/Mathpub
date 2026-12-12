# Draft OEIS edits (not submitted; Jeff submits)

Checked against the live entries on 2026-11-06: A005184 rev 99, A303698 rev 26, A059198 rev 10.
Facts 1-3 in README.md are proofs, not computations. Each one is checked against the data by
`check_a303698.py` (A303698 rebuilt from A005184, plus a brute-force run below 2^22) and by the selftest.

## A303698 — one change set

1. Add a comment (it answers the open question in the second comment):

   > Answer to the question above: no, unless k lies on a nontrivial cycle. For odd k, the first
   > multiple of k after k in its trajectory is of the form 3x+1 (if it were reached by halving, its
   > double would be an earlier multiple), so it is even, and its ratio to k is at least 4 (a ratio of
   > 2 would bring the trajectory back to k); hence it is a multiple of 2k larger than 2k, and 2k is a
   > term. In general, the terms are the numbers 2^e*k with k in A005184 and 2^e dividing m for some
   > multiple m*k > 2^e*k in the trajectory of k. Each of the 7 known terms of A005184 has only one such
   > multiple, up to halving (see A059198), and these give exactly the 15 terms listed.
   > - _Jeff Sponaugle_, Nov 06 2026

2. Add a comment (the bound follows from the comment above and A005184's search bound):

   > If it exists, a(16) > 10^15: the odd part of every term is in A005184, which has no terms
   > between 2025797 and 10^15. - _Jeff Sponaugle_, Nov 06 2026

   (This supersedes "If it exists, a(16) > 1.5*10^11. - _Giovanni Resta_, May 04 2018". Keep or
   delete that one as the editors prefer.)

## A059198 — one change set

- Add a comment:

  > All terms are even, not divisible by 3, and at least 4: the first multiple of k = A005184(n)
  > after k in its trajectory is reached by a step x -> 3x+1 (were it reached by halving, its double
  > would be an earlier, larger multiple); no number after the first step of the trajectory of an odd
  > number is divisible by 3; and a ratio of 2 would bring the trajectory back to k.
  > - _Jeff Sponaugle_, Nov 06 2026

- Keyword: add "more". Every new term of A005184 adds one here, and A005184 has "more".
- Xref: add A303698.

## A005184 — one change set

- Add a comment:

  > No term is divisible by 3: after the first step, no number in the trajectory of an odd number is
  > divisible by 3, so the trajectory of a multiple of 3 contains no further multiple of it.
  > - _Jeff Sponaugle_, Nov 06 2026

- Optional, and heuristic (editors may decline it; trim as you like):

  > Heuristically there are no further terms. With T(x) = (3x+1)/2 for odd x and x/2 for even x,
  > T^i(k)/k = (3^a/2^i)*Product_{x} (1+1/(3x)), where a is the number of odd steps among the first
  > i and x runs over the odd numbers reached. For T^i(k) = m*k, D = m*2^i - 3^a = 3^a*(Product - 1)
  > must be a positive integer congruent to -3^a mod 2^i, while 3^a*(Product - 1) is only about
  > a*3^(a-1)/k unless the trajectory first falls far below k. Weighting each step that reaches 3k or
  > more by the probability of an exact hit given the actual values of 3^a mod 2^i, summed over all
  > trajectories of k < 2^31, gives about 8 expected terms below 2^23 (there are 7). It gives 0.014 in
  > [2^20, 2^21), 0.0013 in [2^24, 2^25) and 1.6*10^-5 in [2^30, 2^31), roughly proportional to 1/k,
  > and about 10^-11 above 10^15. - _Jeff Sponaugle_, Nov 06 2026

## A005184 search bound (only if a run is done)

> There are no more terms < X. - _Jeff Sponaugle_, <date>

This needs a run of `a005184.c` over [10^15, X). At the model2 speed measured so far, that is about
28 days per +10^15.
