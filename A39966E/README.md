# Minimum number of edges of a sum-free edge saturated graph on n vertices

**Result.** The sequence has a closed form, valid for every n >= 1:

    a(n) = Sum_{r=1..n} s(r),    s(r) = min{ c >= 0 : 2^(c+1) + c - 1 >= r }.

Equivalently:

* `a(n) - a(n-1) = c` for `2^c + c - 1 <= n <= 2^(c+1) + c - 1`, n >= 2
  (each increment c >= 1 occurs exactly 2^c + 1 times: 1,1,1, 2,2,2,2,2, 3 (x9), 4 (x17), 5 (x33), ...);
* `a(n) = c*n - 2^(c+1) - c*(c-3)/2 + 2`, where c is the largest integer with `2^c + c <= n + 1`;
* `a(n) = max_{c>=0} ( c*n - 2^(c+1) - c*(c-3)/2 + 2 )`;
* `a(2^(c+1) + c - 1) = (c-1)*2^(c+1) + c*(c+1)/2 + 2`  (n = 1, 4, 9, 18, 35, 68, 133, ...);
* `a(n) = n*log2(n) - Theta(n)`.

In particular `a(n) = 2n - 5` holds **only for 4 <= n <= 9**; from n = 10 on the growth is faster
(`3n - 14` for 9 <= n <= 18, `4n - 32` for 18 <= n <= 35, `5n - 67` for 35 <= n <= 68, ...).

    n    : 1  2  3  4  5  6  7  8  9  10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30
    a(n) : 0  1  2  3  5  7  9  11 13 16 19 22 25 28 31 34 37 40 44 48 52 56 60 64 68 72 76 80 84 88

    a(31..70): 92, 96, 100, 104, 108, 113, 118, 123, 128, 133, 138, 143, 148, 153, 158, 163, 168,
               173, 178, 183, 188, 193, 198, 203, 208, 213, 218, 223, 228, 233, 238, 243, 248, 253,
               258, 263, 268, 273, 279, 285

`b-file.txt` contains a(1..10000).

The proof below is elementary (about one page).  Independently of the proof, the values were
confirmed by exhaustive computer search for n <= 71 with no restriction on the labels
(see "Computational checks").


## Definitions

A *labeled graph* is a finite simple graph G with a label `l(v)`, a positive integer, on every vertex;
labels may repeat.  For a set S of vertices write `l(S)` for the sum of the labels in S.

* (G, l) is **sum-free** if there is no vertex v and no set S of at least two neighbours of v with
  `l(v) = l(S)`.
* (G, l) is **sum-free edge saturated** if it is sum-free and, for every pair u, w of non-adjacent
  vertices, G + uw is not sum-free.

a(n) is the least number of edges of a sum-free edge saturated labeled graph on n vertices.
(This reading reproduces all the examples in the original post, including the 11-edge graph on 8
vertices, and the nine known terms 0, 1, 2, 3, 5, 7, 9, 11, 13.)

For a vertex u put

    N^-(u) = { x in N(u) : l(x) < l(u) }          ("lower neighbours"),
    P(u)   = { l(T) : T a nonempty subset of N^-(u) }.


## Proof

### Lemma 1 (local description)

(G, l) is sum-free edge saturated if and only if every vertex u satisfies

* (S1) `l(u) != l(T)` for every subset T of N^-(u) with |T| >= 2;
* (S2) every other vertex with the same label as u is adjacent to u;
* (S3) every vertex w with `l(w) < l(u)` that is not adjacent to u satisfies `l(u) - l(w) in P(u)`.

*Proof.* If S is a set of at least two neighbours of u with l(S) = l(u), every label in S is
smaller than l(u), so S is a subset of N^-(u).  Hence "sum-free" is the same as (S1) for all u.

Now let G be sum-free and u, w non-adjacent.  G + uw is not sum-free iff some vertex v has a set S
of >= 2 neighbours in G + uw with l(v) = l(S).  As G is sum-free, S must use the new edge: v is one
of u, w and S consists of the other endpoint together with a nonempty set T of neighbours of v in
G.  Say v = u; then `l(u) = l(w) + l(T) > l(w)`, and every label in T is smaller than l(u), so
T is a subset of N^-(u).  Conversely, if `l(u) - l(w) = l(T)` for a nonempty subset T of N^-(u),
then T together with w is a set of at least two neighbours of u in G + uw (w is not in T, because
w is not adjacent to u in G) whose labels sum to l(u).  Thus G + uw fails to be sum-free iff the
two labels are different and the endpoint with the larger label, call it u, has
`l(u) - l(w) in P(u)`.  That is (S2) and (S3). QED

### Counting lemmas

Let (G, l) be sum-free edge saturated on n vertices.  List the vertices as u_1, ..., u_n with
nondecreasing labels (ties in any fixed order).  For u = u_k define

    b(u) = number of neighbours of u among u_1, ..., u_(k-1)      ("back-degree"),
    d(u) = |N^-(u)|,
    e(u) = number of j < k with l(u_j) = l(u_k).

Every edge is counted once, at its later endpoint, so `|E(G)| = Sum_u b(u)`; and by (S2),
`b(u) = d(u) + e(u)`.

**Lemma 2.** For every t >= 0 there are at most `2^t + t` labels L for which some vertex u with
l(u) = L has d(u) <= t.

*Proof.* If there is no such label there is nothing to prove.  Otherwise let L* be the largest
such label, u* a vertex with l(u*) = L* and d(u*) <= t, and f := d(u*).
Every other such label L is smaller than L* and is the label of some vertex w.  By (S3) either w
lies in N^-(u*), or L = L* - p with p in P(u*).  At most f labels occur in N^-(u*), and
|P(u*)| <= 2^f - 1.  Total: at most 1 + f + (2^f - 1) <= 2^t + t. QED

**Lemma 3.** For every t >= 0 there are at most `2^t` labels L such that (1) at least two vertices
carry the label L, and (2) some vertex u with l(u) = L has d(u) <= t.

*Proof.* Call such labels *good*, and assume there is at least one.  Let L* be the largest good
label, u* a vertex with l(u*) = L* and d(u*) <= t, and f := d(u*).  Let m_1, ..., m_q be the distinct labels occurring in N^-(u*), the label m_i
occurring c_i >= 1 times, so c_1 + ... + c_q = f.  Every element of P(u*) has the form
x_1 m_1 + ... + x_q m_q with 0 <= x_i <= c_i, not all zero, hence

    |P(u*)| <= (c_1 + 1)(c_2 + 1)...(c_q + 1) - 1.

Let L < L* be good.  If some vertex w labeled L is not in N^-(u*), then L = L* - p with p in P(u*)
by (S3).  Otherwise all (at least two) vertices labeled L lie in N^-(u*); call L *covered*; then
L = m_i for some i with c_i >= 2.  Let k be the number of covered good labels; they occupy
disjoint sets of at least two vertices of N^-(u*), so 2k <= f.  Since j + 1 <= 2^j for j >= 1
and j + 1 <= (3/4) 2^j for j >= 2,

    |P(u*)| <= (3/4)^k 2^f - 1.

So the number of good labels (L* itself, the k covered ones, and at most |P(u*)| others) is at most

    1 + k + (3/4)^k 2^f - 1  =  2^f - ( 2^f (1 - (3/4)^k) - k )  <=  2^f  <=  2^t,

because 2^f (1 - (3/4)^k) >= 4^k (1 - (3/4)^k) = 4^k - 3^k >= k. QED

**Lemma 4.** For every c >= 0, at most `M(c) := 2^(c+1) + c - 1` vertices have b(u) <= c.

*Proof.* For i >= 1 let Q_i be the set of vertices u with b(u) <= c and e(u) = i - 1.  Among the
vertices carrying one fixed label, e takes each of the values 0, 1, 2, ... exactly once, so the
vertices in Q_i have pairwise distinct labels.  If u is in Q_i then d(u) = b(u) - e(u) <= c + 1 - i;
in particular Q_i is empty for i > c + 1.

* |Q_1| <= 2^c + c by Lemma 2 with t = c.
* For 2 <= i <= c + 1 the label of each u in Q_i is carried by at least i >= 2 vertices, so
  |Q_i| <= 2^(c+1-i) by Lemma 3 with t = c + 1 - i.

Adding up: (2^c + c) + (2^(c-1) + ... + 2 + 1) = 2^(c+1) + c - 1. QED

### Lower bound

Sort the back-degrees: b_(1) <= b_(2) <= ... <= b_(n).  For each r, at least r vertices have
back-degree <= b_(r), so r <= M(b_(r)) by Lemma 4, i.e. `b_(r) >= s(r)`.  Therefore

    |E(G)| = Sum_u b(u) >= Sum_{r=1..n} s(r).

### Upper bound: one infinite graph whose first n vertices are optimal for every n

Vertices of the infinite labeled graph Gamma:

* `o(x, i)` for every odd x >= 1 and every i >= 1, with label x ("i-th copy of the odd label x");
* `p(j)` for every j >= 1, with label 2^j.

For odd x let t(x) = floor(log2 x), so t(1) = 0 and 2^t(x) < x < 2^(t(x)+1) for x >= 3.  Edges:

* (E1) o(x, i) -- o(x, i') for i != i'              (equal labels);
* (E2) o(x, i) -- p(j) for 1 <= j <= t(x)           (odd x is joined to 2, 4, ..., 2^t(x));
* (E3) p(j) -- p(j') for j != j'                    (the powers of two form a clique);
* (E4) p(j) -- o(1, 1) for all j                    (each power of two is joined to ONE vertex labeled 1).

The *level* of o(x, i) is t(x) + i - 1; the level of p(j) is j.  Level 0 consists of o(1,1) only;
level c >= 1 consists of the 2^c vertices o(x, c+1-t(x)), x odd, x < 2^(c+1), and of p(c):
2^c + 1 vertices.  So exactly M(c) = 2^(c+1) + c - 1 vertices have level <= c.

Order the vertices by level, and inside level c >= 1 in this order: first the vertices
o(x, c+1-t(x)) with x < 2^c, then p(c), then o(x, 1) for the odd x with 2^c < x < 2^(c+1),
each of the two groups in increasing order of x.
**G_n is the subgraph of Gamma induced by the first n vertices.**  The labels read

    1 | 1 2 3 | 1 3 4 5 7 | 1 3 5 7 8 9 11 13 15 | 1 3 5 ... 15 16 17 19 ... 31 | ...

*Every vertex of level c has exactly c neighbours earlier in the order.*  The neighbours of
o(x, i) are p(1), ..., p(t(x)) (levels <= t(x); p(t(x)) precedes o(x, 1) inside the level), the
copies o(x, i') with i' < i (earlier), the copies with i' > i (later), and for o(1,1) all the p(j)
(later).  That is t(x) + i - 1 earlier neighbours.  The neighbours of p(j) are o(1,1), p(1), ...,
p(j-1) (earlier; j of them), the p(j') with j' > j, and the o(x, i) with t(x) >= j (later).
Since exactly M(c) vertices have level <= c, the r-th vertex in the order has level
min{c : M(c) >= r} = s(r).  Consequently the r-th vertex has exactly s(r) earlier neighbours and

    |E(G_n)| = Sum_{r=1..n} s(r).

*Every G_n is sum-free edge saturated.*  In the previous paragraph every neighbour listed as
"later" has the same label as the vertex (another copy) or a larger one.  So the lower neighbours
of a vertex precede it, and N^-(u) is the same in G_n as in Gamma.  As G_n is an induced subgraph
and (S1)-(S3) only speak about N^-(u) and about the vertices that are present, it is enough to
check (S1)-(S3) of Lemma 1 in Gamma:

* u = o(x, i), x >= 3, t = t(x): N^-(u) = {p(1), ..., p(t)} has labels 2, 4, ..., 2^t, so
  P(u) = {2, 4, 6, ..., 2^(t+1) - 2}.  (S1): x is odd.  (S2): (E1).  (S3): a vertex with a smaller
  label that is not adjacent to u is some o(y, i') with y odd, y < x (the powers of two below x
  are neighbours), and x - y is even with 2 <= x - y <= 2^(t+1) - 2.
* u = o(1, i): there are no smaller labels; (S2) is (E1).
* u = p(j): N^-(u) = {o(1,1), p(1), ..., p(j-1)} has labels 1, 2, 4, ..., 2^(j-1), so
  P(u) = {1, 2, ..., 2^j - 1}.  (S1): 2^j is not in P(u).  (S2): p(j) is the only vertex labeled
  2^j.  (S3): every smaller label y satisfies 1 <= 2^j - y <= 2^j - 1.

Hence a(n) <= |E(G_n)| = Sum_{r<=n} s(r), which together with the lower bound proves the theorem.
All labels of G_n are smaller than n (for n >= 2).

### The closed forms

s(r) = c exactly for M(c-1) < r <= M(c), i.e. for 2^c + c - 1 <= r <= 2^(c+1) + c - 1; that is
2^c + 1 values of r (for c >= 1).  Summing, a(M(c-1)) = Sum_{b=1..c-1} b (2^b + 1)
= (c-2) 2^c + 2 + c(c-1)/2, and for M(c-1) <= n <= M(c):

    a(n) = a(M(c-1)) + c (n - M(c-1)) = c n - 2^(c+1) - c(c-3)/2 + 2.

The differences of consecutive linear pieces are g_(c+1)(n) - g_c(n) = n - M(c), so a(n) is the
maximum of the pieces.


## Remarks

1. **The original 8-vertex example is one of these graphs.**  G_8 has label multiset
   1,1,1,2,3,3,4,5 and 11 edges, exactly the graph in the post.  G_9 adds a vertex labeled 7
   joined to 2 and 4 (13 edges); G_10 adds a fourth vertex labeled 1 (16 edges).

2. **Why 2n - 5 stops at n = 9.**  By Lemma 4 at most 9 vertices can have back-degree <= 2, so
   the tenth vertex costs at least 3 edges.

3. **Real labels.**  Nothing in the lower bound uses integrality: the theorem also holds for
   positive real labels.

4. **Minimum for a prescribed label multiset** (this is what the search programs use).  Let the
   distinct labels be v_1 < ... < v_k with multiplicities m_1, ..., m_k.  By Lemma 1 the vertices
   can be treated independently: the minimum number of edges over all saturated graphs with these
   labels is `Sum_j ( C(m_j, 2) + m_j f_j )`, where f_j is the least size of a multiset D of
   labels smaller than v_j such that v_j is not a subset sum of D and `v_j - y` is a nonempty
   subset sum of D for every smaller label y having a copy outside D.

5. **Uniqueness (computational).**  For n = 4, 9, 18 and 35 the exhaustive search finds exactly one optimal
   label multiset up to scaling, the one of G_n:  {1,1,2,3},  {1^3, 2, 3^2, 4, 5, 7},
   {1^4, 2, 3^3, 4, 5^2, 7^2, 8, 9, 11, 13, 15},  and the analogous multiset with largest label 31.  For other n there are several (5, 11, 12, 6 for
   n = 5..8; 9, 39, 96, 144, 138, 87, 36, 9 for n = 10..17).


## Computational checks

All programs are in this folder.

| program | what it checks | result |
|---|---|---|
| `brute.cpp` | Straight from the definition: every labeled graph on n <= 7 vertices with labels <= 9 (n <= 6) or <= 7 (n = 7). | minima 0, 1, 2, 3, 5, 7, 9; the per-multiset minimum agrees with Remark 4 for all 6,720 multisets |
| `symsearch.py` | Exhaustive branch-and-bound over **all** labelings (labels are kept symbolic, so there is no bound on their size). Uses only Lemma 1 and Lemma 2, not Lemma 3. | a(n) = formula for every n <= 71 |
| `intsearch.cpp` | Same search in C++ restricted to labels <= 60 (and <= 126 for n <= 24). | agrees for every n <= 41 |
| `construct.py verify N` | Builds G_n and tests (a) and (b) of the definition directly. | G_n is saturated with a(n) edges for all n <= 700, and for n = 2000 |
| `referee/` | A second implementation, written independently from this file alone: Lemma 1's "if and only if" on every labeled graph with n <= 5 (labels <= 8), n = 6 (<= 14), n = 7 (<= 12), n = 8 (<= 6); Lemmas 2-4 and every step of their proofs on saturated graphs with 10-24 vertices; G_n for n <= 400. | 4.1 * 10^11 labeled graphs, no mismatch; 1.0 * 10^8 saturated graphs, no violation |
| `lemma_check.cpp` | Lemmas 2, 3, 4 on every multiset with labels <= 15, 13, 11, 9 (multiplicities up to 3, 4, 5, 6 respectively) and on 300,000 random ones with labels <= 40. | 2.7 * 10^9 multisets, no violation; all three bounds are attained |

    clang++ -O2 -std=c++17 -o brute brute.cpp            &&  ./brute 6 9 | python3 formula.py 6 9
    python3 symsearch.py 1 40                            # exact values, arbitrary labels
    python3 symsearch.py 9 9 --all                       # all optimal label multisets for n = 9
    python3 construct.py verify 700                      # definition-level check of G_1..G_700
    python3 construct.py show 10                         # labels and edge list of G_10
    python3 construct.py bfile 10000 b-file.txt


## Lines for the OEIS entry

    NAME
    Minimum number of edges of a sum-free edge saturated graph with n vertices.

    DATA
    0, 1, 2, 3, 5, 7, 9, 11, 13, 16, 19, 22, 25, 28, 31, 34, 37, 40, 44, 48, 52, 56, 60, 64, 68,
    72, 76, 80, 84, 88, 92, 96, 100, 104, 108, 113, 118, 123, 128, 133, 138, 143, 148, 153, 158,
    163, 168, 173, 178, 183, 188, 193, 198, 203, 208, 213, 218, 223, 228, 233, 238, 243, 248,
    253, 258, 263, 268, 273, 279, 285, 291, 297

    COMMENTS
    a(n) = 2*n - 5 only for 4 <= n <= 9.
    An optimal graph for every n: take vertices in the order 1 | 1, 2, 3 | 1, 3, 4, 5, 7 |
    1, 3, 5, 7, 8, 9, 11, 13, 15 | ... (block c consists of a new copy of each odd label below
    2^c, then 2^c, then the odd labels between 2^c and 2^(c+1)); join equal labels, join each
    odd label x > 1 to all powers of 2 (>= 2) below x, join the powers of 2 (>= 2) to each other
    and to the first vertex labeled 1.  Each vertex of block c gets exactly c edges to earlier
    vertices, and no graph can do better.

    FORMULA
    a(n) = Sum_{r=1..n} s(r), where s(r) = min{c >= 0 : 2^(c+1) + c - 1 >= r}.
    a(n) - a(n-1) = c for 2^c + c - 1 <= n <= 2^(c+1) + c - 1, n >= 2.
    a(n) = c*n - 2^(c+1) - c*(c-3)/2 + 2, where c is the largest integer with 2^c + c <= n + 1.
    a(n) = max_{c>=0} (c*n - 2^(c+1) - c*(c-3)/2 + 2).
    a(2^(c+1) + c - 1) = (c-1)*2^(c+1) + c*(c+1)/2 + 2.
    a(n) = n*log_2(n) - Theta(n).

    EXAMPLE
    a(10) = 16: labels 1,1,1,1,2,3,3,4,5,7.  The four 1's form a K_4 (6 edges); 2 is joined to
    one of the 1's; the two 3's are joined to each other and to 2; 4 is joined to the same 1
    and to 2; 5 and 7 are each joined to 2 and 4.  Total 6 + 1 + 3 + 2 + 2 + 2 = 16.

    PROG
    (PARI) a(n) = my(c=0); while(2^(c+1)+c-1 < n, c++); c*n - 2^(c+1) - c*(c-3)/2 + 2;
    (Python)
    def a(n):
        c = 0
        while 2**(c+1) + c - 1 < n: c += 1
        return c*n - 2**(c+1) - c*(c-3)//2 + 2

    CROSSREFS
    Breakpoints: A052944 (2^c + c - 1) and A083706 (2^(c+1) + c - 1).
    First differences: a(n) - a(n-1) = A284248(n+1) for n >= 2, so a(n) = Sum_{k=1..n+1} A284248(k).
    (A284248's own FORMULA line reads "If 2^j + j <= n <= 2^{j+1} + j then a(n) = j.")

A search of the OEIS for the terms 0, 1, 2, 3, 5, 7, 9, 11, 13, 16, 19, 22, 25, 28, 31, 34, 37,
40, 44, 48, 52, 56 returned no existing sequence.
