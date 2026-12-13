# Draft notes for possible OEIS edits (for review — nothing has been submitted)

All numbers below are from the first **10^14** terms unless stated otherwise. Files ready to upload are in
`oeis_submission/`: a b-file for each sequence, and the data lines of A399949/A399950. The archive of all 10^14 terms
and its viewer are in `../release/`, with a README for hosting. Earlier snapshots are in `at_55T/`, `at_43T/`, ….
Everything previously published agrees with this computation:
* the A400000 b-file (all 10,000 terms);
* A399763 a(0..55);
* A397493 / A400121 (330 terms each);
* A399949 / A399950 (24 terms each);
* the b-files and data of the 13 cross-referenced sequences listed at the end.

**Verification status (2026-10-29 16:30 PDT; to be finalized).** The generator finished n = 10^14 at 14:13. A
separate build without memoization recomputes every segment of 2^31 terms on four machines and checks every stored
term. That recomputation is gap-free through n = 8.57·10^13 with 0 failures, and should reach 10^14 tonight. The
single-file archive has been checked in full: all 46,567 chunks decompressed and matched against the generator's
running hash and sums (`A400000_view verify -j 20`, 0 failures).

## A400000 (city-building sequence)
* b-file (optional): n = 1..100000 (`b400000.txt`, 0.8 MB), extending the current 10,000 terms.
* Links (new):
  * "Jeff Sponaugle, a(1)..a(10^14): compressed archive (16.5 GB) and a viewer program (A400000_view.c) that
    prints any range, also directly from the URL". These are the files in `../release/`, to be hosted by you.
  * "Jeff Sponaugle, A400000_1T.c: a fast generator (about 1.6 ns per term, for n < 2^42)".
* Comment: "The sequence has at least 10^14 terms" (replaces "2.3 billion").
* Comment (new): the records after 1910 are 1968 = a(6148187642), 1998 = a(66490736512), 296961 = a(147875405265),
  309063 = a(4961932825110) and 314463 = a(22433065737435). At the step n = 147875405265, v(h) > h for every
  h < 296961 (about 1.02·h for every h up to 65535), so a search capped below 296961 fails there. 296961 and 309063
  were confirmed by recomputing a(n) from the upper convex hull of all earlier terms. 314463 was confirmed by a
  memo-free recomputation of its segment.
* Comment (new): before n = 1.48·10^11 no term exceeds 1998. In the first 10^14 terms there are 4231 terms
  >= 20000, and 54 terms >= 100000 (only three of them records). No new record appears after n = 2.24·10^13.
* Comment (new, sharpening Sigrist's k(k-1) comment; computer-assisted, using a(1..7088)): if a(n) = G is a record
  and a(m)*i <= (G-1)*(i-m) for all 1 <= m < i <= L, then a(n+i) = a(i)+1 for i = 1..L. The earlier terms are hidden
  behind the record, and the condition keeps the record visible from height 1 at every step (collinear points count
  as visible). With the actual terms, L = 1246 for 22079 <= G < 138418, L = 2721 for 138418 <= G < 402857,
  L = 3984 for 402857 <= G < 657526, and L = 7088 for 657526 <= G < 935749. The k(k-1) form corresponds to the worst
  case a(m) <= m-1; for G = 296961 it gives k = 545.
* Comment (new, observation): after each of the three giant records, a(n+i) = a(i)+1 holds exactly for i = 1..2721,
  as the bound above predicts. It fails at i = 2722, because the echo of a(2721) = 148 (now 149) hides the giant from
  position n+2722. After 296961 and after 309063 it holds again for i = 2723..3984, and fails for good from i = 3985.
* Comment (new, observation): the 466145069 terms before 296961, before 309063 and before 314463 are identical. The
  213833971945 terms before 309063 and before 314463 are identical; they follow a(4748098853164) = 67791 and
  a(22219231765489) = 67792 respectively. Six non-record terms >= 100000 in the first 1.05·10^13 terms share the last
  109425 terms before 296961.
* Comment (new): the distribution of terms is very stable. In the first 10^14 terms, 1, 2, 3, 4, 5 occur with
  frequencies 31.1314%, 32.7644%, 15.6779%, 9.3147% and 4.2800%, exactly as in the first 5.5·10^13 terms. Also
  P(a >= 100) = 4.919·10^-4 and P(a >= 1000) = 9.09·10^-8. There are 2342 distinct values.
* Comment (new, observation; first 1.046·10^13 terms): the farthest earlier term visible from the top of building n
  is most often of height 4 (15.41%), then 5 (10.90%), 3 (9.32%) and 11 (8.23%). The longest view in that range is
  from a(4961932825110) = 309063 back to a(147875405265) = 296961, a distance of 4814057419845 positions.

## A397740 (partial sums) and the conjecture in A400000's Formula section
* b-file: n = 1..100000 (`b397740.txt`).
* A397740(10^14) = 293509519875334, so Sum_{k<=n} a(k)/n = 2.935095199 at n = 10^14.
* Comment: A397740(10^k) for k = 1..14 is 14, 244, 2678, 29015, 292524, 2931483, 29328290, 293501236, 2935127340,
  29351433668, 293514796838, 2935109083112, 29350985445283, 293509519875334.
* Supporting Xausa's conjecture (limsup <= 3):
  * max_{n <= 1.1·10^11} S(n)/n = 2.935191195, at n = 429540755 (every n checked).
  * For 1.1·10^11 <= n <= 10^14, S(n)/n < 2.9637. This uses the exact sums at all 93,133 multiples of 2^30, and
    holds because the terms are nonnegative. At those checkpoints S(n)/n never exceeds 2.9351552, reached at
    n = 202937204736.
  * Every block of 2^30 consecutive terms has a mean between 2.934404 and 2.935485.
  * S(n)/n has been slowly decreasing since about 10^11: 2.935109 at 10^12, 2.9350985 at 10^13, 2.9350952 at 10^14.
* The natural visibility graph of the sequence is not planar: a(16), a(20), a(22), a(24), a(32) are mutually
  visible, a K5, and the first 10^6 terms contain a 7-core. So the conjecture does not follow from Euler's formula.

## A399763 (index of the first building of height n)
* b-file: a(0..656), 657 terms (`b399763.txt`), extending a(0..55). Update the comment "56 is the smallest unseen
  height in the first 2.3 billion terms" to: "657 is the smallest unseen height in the first 10^14 terms".
* New terms include a(56) = 13886043432, a(58) = 147875444638, a(381) = 14757803636354 and
  a(656) = 13472615134116. The last gaps below 657 to be filled were a(604) = 69267806709400,
  a(602) = 53820666654763 and a(473) = 51801952897436. Many first appearances follow the giant records.
* All of a(0..656) lies below 6.93·10^13, inside the range already verified by the memo-free recomputation.

## A399949 / A399950 (records and their indices)
* 29 terms each, unchanged since n = 2.24·10^13 (`data_A399949_A399950.txt`; also as `b399949.txt`, `b399950.txt`).
  The 5 new terms are 1968, 1998, 296961, 309063, 314463, at n = 6148187642, 66490736512, 147875405265,
  4961932825110, 22433065737435.

## A397493 / A400121 (distinct heights in order of first appearance, and where each first appears)
* b-files with 2342 terms each, n = 0..2341 (`b397493.txt`, `b400121.txt`). Line k of the two files is one event:
  A397493(k) first appears at n = A400121(k). The last new height in the first 10^14 terms is 1292, at
  n = 99958227120569.

## A399965 (inverse of A397493)
* b-file n = 0..656 (`b399965.txt`). n = 657 is unknown, because height 657 has not appeared yet.

## A401554 (draft, Paolo Xausa): least k such that A400000(k) = A400000(k+1) = n
* a(5) = 4420867017582 (new), so the data become 2, 18, 1264, 11940292, 4420867017582. The term a(4) = 11940292 is
  confirmed. a(6) > 10^14: no two adjacent terms both equal to 6 or more occur among the first 10^14 terms. (Full scan of
  the 10^14-term archive, `src/pairscan.c`; a(4420867017582) = a(4420867017583) = 5 read back from the archive.)
* Comment (observation): in the first 10^14 terms the pair (4,4) occurs 24598907 times and the pair (5,5) only 8 times.
* Comment (observation): a(5) = 4420866987266 + 30316, where A400000(4420866987266) = 141451. Every (5,5) pair in the
  first 10^14 terms stands at a fixed distance after a tall building. Five of the eight stand exactly 30316 terms after
  a building of height 141417..141451 (141451, 141419, 141421, and 141417 twice). The other three stand exactly 43468
  terms after the buildings of height 202828, 202852 and 202830 (at n = 8982077944554, 66230326503031,
  92030358201775). What follows a tall building is determined for a long stretch by its height and the terms before
  it (see A400000), so each such building repeats the same pair.
* This contradicts the suggestion in the discussion that each term exceeds the square of the previous one:
  a(5) < a(4)^2 = 1.4257·10^14.
* Comment (why (4,4) pairs are common): after a term G >= 138418, a(n+i) = a(i)+1 for i = 1..2721 (see A400000), so
  the (3,3) pairs at i = 1264, 1275, 1280, 1288 reappear there as (4,4) pairs. This mechanism cannot produce a (5,5)
  pair before an echo of length >= 11940293 exists.

## A401552 / A401553 (drafts, Paolo Xausa): run lengths of A400000, and the positions of the 2s
* b-files with 100000 terms each (`b401552.txt`, `b401553.txt`), extending the 10000-term b-files; they agree with all
  published data. A401553(100000) = 745936. Among the first 2645498 runs, 13.40% have length 2.

## A401613 (draft, Peter Munn): least height of a building at position 0 that building n would see
* b-file: n = 2..100001, 100000 terms (`b401613.txt`, 1.2 MB; it can be cut to 10000 terms if preferred). It agrees
  with all 15 published terms.
* Method (possible PROG / comment): A397809(n), the farthest building visible from building n, is the leftmost
  point where the tangent from (n, A400000(n)) touches the upper convex hull of the earlier rooftops. One pass of
  the monotone-chain upper hull, popping collinear points as well, therefore gives every A397809(n) and every
  a(n) = ceiling((n*A400000(m) - m*A400000(n))/(n - m)) in linear time. This reproduces our independently computed
  A397809 b-file (n <= 100000, plain sight-line method) exactly. Python, with A[1..N] the terms of A400000:
      def A401613_list(A):
          hull, out = [], []
          for n in range(1, len(A)):
              while len(hull) >= 2 and (hull[-1][0]-hull[-2][0])*(A[n]-hull[-2][1]) - (hull[-1][1]-hull[-2][1])*(n-hull[-2][0]) >= 0: hull.pop()
              if hull: m, am = hull[-1]; out.append(-((m*A[n] - n*am)//(n - m)))
              hull.append((n, A[n]))
          return out          # a(2), a(3), ...
* Observations (n <= 10^6): the only negative term is a(2) = -1; a(n) = 0 only for n = 4 and n = 16; the largest
  value is a(991813) = 357052681.
* Peter Munn's formula "If A400708(m) = k, for n <= k, a(n) <= m - 1" holds for every m <= 100000 (99998 cases).

## How it was computed and verified (for the Links or a comment)
* Program: an accelerated version of R. Sigrist's sight-line method. Lines are kept in tiers by level; the runs
  between tall terms are memoized and replayed; the arithmetic is exact 64/128-bit. It runs at about 2.2 ns/term on
  a Mac Studio: 10^14 terms in 2.6 days, one sequential run. Sources and a description of the optimizations are in
  `src/README.md`. `A400000_1T.c` is the same engine as a single commented file for n < 2^42.
* Verification:
  * a memo-free recomputation of every segment (see the status above);
  * an independent plain verifier on the first 4.62·10^10 terms and on samples;
  * a first-principles convex-hull recomputation of the giant records 1998, 296961 and 309063;
  * a check of the archive against the generator's running hash and sums;
  * agreement with every published term.

## Other sequences cross-referenced from A400000 (files in `oeis_submission/`, also in `xref/`)
All were recomputed from scratch from the first 10^6 terms by the plain sight-line method (`src/xref.c`, with a(n)
checked against the stored terms at every step). Each agrees with every published term: the 10000- or 10960-term
b-files, A400111's 281 terms, A400708's 1001 terms, and the data of A400134 and A400709.
* b-files with 100000 terms (n = 1..100000): A397740 (partial sums), A397809 (least visible building), A399194
  (least height that sees every earlier building), A399977 (number of candidate heights), A400110.
* b-files with 100000 terms: A397831 (indices of 1s), A400183, A400184, A400133, and A400134 (rows of visible
  indices; it has no b-file yet, only data).
* A400111: 10000 terms (was 281). A400708: n = 0..100000 (was 0..1000). A400709: 25 terms (was 13). The new terms
  are 1161, 1530, 1813, 1247, 1983, 1077, 2776, 2075, 765, 3400, 1763, 453. The run of 1246's that starts at
  A400708(20918) is still open at n = 100000.
* Comment for A400708 (observation): a(n) = 1246 for 20918 <= n <= 100000 (at least). A pole of height n facing the
  city raised by one floor is the configuration after a record building, so these plateaus mirror the echo lengths
  in A400000. The building at position 1247 = 1246+1 blocks the view, as it ends the echo of the ~115000-storey terms.
* Comment for A397740: see the values at 10^k above.
* Comment for A397831: the number of terms <= 10^k for k = 1..14 is 5, 37, 332, 3150, 31200, 311609, 3114767,
  31131131, 311307473, 3113062025, 31130557572, 311312329081, 3113136480617, 31131402540349. The density of 1s in
  A400000 appears to tend to 0.311314.
* Comment for A397809 (exact, from the full scan of the first 1.046·10^13 terms): A397809(4961932825110) =
  147875405265. The record 309063 sees back to the record 296961, and n - A397809(n) is largest there in that range.
* Not derived from A400000's terms (separate square-spiral constructions): A398355, A400185, A400190.
