# OEIS submission: records of A402487

Converted from `submission-draft.txt` on Nov 29 2026, with the real A-numbers filled in and checked against OEIS the same day. Each grey box holds exactly one field, ready to paste. Text outside the boxes is a note for you.

## Where things stand

| Entry | Name | Status on Nov 29 2026 | What's left |
|---|---|---|---|
| [A402786](https://oeis.org/A402786) | Records in A402487 | Approved Nov 28, b-file installed | Nothing required |
| [A402787](https://oeis.org/draft/A402787) | Positions of records in A402487 | Draft, status "editing", not submitted for review | Fix FORMULA line 1 and COMMENTS, then submit |
| [A402487](https://oeis.org/draft/A402487) | Your edit #28 | Draft, status "editing" | Sign the FORMULA lines, add the period to CROSSREFS, add comments |

On Nov 29 an editor set A402787 to "proposed" and back to "editing" nine seconds later, without leaving a comment.

The only placeholders left are the A402487 signatures: `_Jason [surname]_`, `_[Name]_` and `[date]`.

---

## A402787: Positions of records in A402487

Draft: <https://oeis.org/draft/A402787>. Two fields need changes. The others are already in the draft and are repeated further down for reference.

### FORMULA (change line 1)

```text
A402487(a(n)) = A402786(n).
a(n+1) <= 2*a(n).
```

The draft's line 1 reads `A402487(a(n)) = A402787(n)`, which says `A402487(a(n)) = a(n)`. The record values are A402786.

### COMMENTS (suggested points, no box)

There's no box here on purpose. OEIS lists "Using AI to generate the full text of comments" as a prohibited activity, so these are points for you to write up, not text to paste.

The comment now in the draft has three problems:
- It is copied word for word from my notes.
- It writes `b(2k) = 2*b(k)`, but `b` is only defined in my notes. In the entry, write `A402487(2k) = 2*A402487(k)`.
- It has no final period.

Suggested points, most important first. Two or three comments are plenty.

1. **Halving, from Jason (P2).** Even terms / 2 give 1, then this sequence. Same fact: for `k >= 2`, `k` is a term iff `2k` is, and then `A402487(2k) = 2*A402487(k)`. Sign it with Jason's name. With Jason's permission, their own sentence can be the comment:
   > "If you take just the even record indices and divide them by 2, you get the original list with a 1 prepended."
2. **Odd terms (P3, P4, P7).**
   - `k > 2` a term implies `ceiling(k/2)` is a term.
   - So odd terms are composite, the first is 15, and the terms form a binary tree with root 2 under `k -> ceiling(k/2)`.
   - 143846 of the 328263 terms up to 2^31 are odd, so the terms can't all be halved.
3. **Mersenne link (P1, P8, P9).**
   - Every `2^k` is a term, and the term just before `2^(k+1)` has the form `2^(k+1) - 2^j`.
   - `2^k - 1` is a term for k = 4, 9..12 and 25..30 (all below 2^32), and for k = 43..60 next. This follows from the closed form for `A402487(2^k-1)`.
4. *(Optional)* **Terms per block (P6).** The count in `[2^k, 2^(k+1))` is 1 + the number of odd terms below `2^(k+1)`.

### Already in the draft (for reference)

LINKS, KEYWORD and AUTHOR: leave them as they are. The uploaded b-file shows as `b402787_1.txt` until approval, and then the server installs it as `b402787.txt`, as it did for A402786.

#### NAME

```text
Positions of records in A402487.
```

#### DATA

```text
2, 4, 8, 15, 16, 30, 32, 60, 64, 120, 128, 240, 256, 480, 511, 512, 960, 1022, 1023, 1024, 1920, 2044, 2045, 2046, 2047, 2048, 3839, 3840, 4088, 4089, 4090, 4092, 4094, 4095, 4096, 7677, 7678, 7679, 7680, 8175, 8176, 8177, 8178, 8180, 8184, 8188, 8189, 8190
```

#### OFFSET

```text
1
```

The server shows it as 1,1.

#### EXAMPLE

```text
a(4) = 15 because A402487(15) = 5 is larger than A402487(m) for all 2 <= m < 15, whose maximum is A402487(8) = A402487(12) = 4.
The terms grouped by size, one row for each k with 2^k <= a(n) < 2^(k+1):
   k | terms
  ---+---------------------------------------
   1 | 2
   2 | 4
   3 | 8, 15
   4 | 16, 30
   5 | 32, 60
   6 | 64, 120
   7 | 128, 240
   8 | 256, 480, 511
   9 | 512, 960, 1022, 1023
  10 | 1024, 1920, 2044, 2045, 2046, 2047
Each row contains twice every term of the row above. The other terms, 15, 511, 1023, 2045 and 2047, are odd, and for each odd term m, (m+1)/2 is also a term.
```

#### PROG

```text
(PARI) lista(nn) = my(v=vector(nn), r=0); for(n=2, nn, v[n] = if(isprime(n), 1, v[n\2] + v[n\/2]); if(v[n] > r, r = v[n]; print1(n, ", ")));
(PARI) \\ Faster: list_below(K) returns all terms < 2^K; f(n) = A402487(n).
f(n) = my(q=n, c=1, d=0, s=0); while(c||d, if(c && isprime(q), s+=c; c=0); if(d && isprime(q+1), s+=d; d=0); if(q%2, d+=c+d, c+=c+d); q\=2); s;
list_below(K) =
{
  my(S = [[2, 1]], R = List([2]), C, T, best, t, v, c);
  for(k = 2, K-1,
    C = List();
    for(i = 1, #S,
      t = S[i][1]; v = S[i][2];
      listput(C, [2*t, 2*v]);
      if(i > 1, c = 2*t-1; listput(C, [c, if(isprime(c), 1, f(t-1) + v)])));
    c = 2^(k+1)-1; listput(C, [c, if(isprime(c), 1, f(2^k-1) + 2^(k-1))]);
    C = vecsort(Vec(C), 1); T = List(); best = 0;
    for(i = 1, #C, if(C[i][2] > best, best = C[i][2]; listput(T, C[i]); listput(R, C[i][1])));
    S = Vec(T));
  Vec(R);
}
(Python)
from sympy import isprime
def positions_list(nn): # positions of records of A402487(n) for 2 <= n <= nn
    v, r, out = [0]*(nn+1), 0, []
    for n in range(2, nn+1):
        v[n] = 1 if isprime(n) else v[n>>1] + v[n+1>>1]
        if v[n] > r:
            r = v[n]
            out.append(n)
    return out
```

#### CROSSREFS

```text
Cf. A000079, A402487, A402786.
```

REFERENCES, MAPLE, MATHEMATICA and EXTENSIONS stay empty.

---

## A402487: your edit #28

Draft: <https://oeis.org/draft/A402487>. DATA: leave it as it is.

### FORMULA (add the signatures)

```text
a(2*n) = 2*a(n) for n >= 2. - _Jason [surname]_, [date]
a(2^k) = 2^(k-1) for k >= 1. - _[Name]_, [date]
a(n) = 2^A007814(n)*a(A000265(n)) if n is not a power of 2. - _[Name]_, [date]
a(n) <= n/2, with equality if and only if n is a power of 2. - _[Name]_, [date]
a(2^k-1) = a(2^(k-1)-1) + 2^(k-2) if 2^k-1 is composite. - _[Name]_, [date]
a(2^k-1) = 2^(k-1) - 2^(m-1) + 1 for k >= 2, where m is the largest term of A000043 that is <= k. - _[Name]_, [date]
```

The six lines are already in your edit, unsigned. Each signature names whoever found that line. Line 1 is Jason's. An underscored name has to be a registered OEIS user, so ask Jason how they want to be credited. Proofs are under [Proofs of the A402487 formulas](#proofs-of-the-a402487-formulas).

### CROSSREFS (add the final period)

```text
Cf. A000043, A094521, A402786, A402787.
```

Your edit has `Cf. A000043, A094521, A402786, A402787`, with no period at the end.

### COMMENTS (suggested points, no box)

Sign material from the SeqFan list with the name of whoever posted it. Two points from this work that would also fit here:

- **`a(n) = 1` iff `n` is prime.** A composite `n >= 4` splits into two parts `>= 2`, each with at least one prime leaf. Checked for n <= 10^5: the 1's sit at exactly the 9592 primes.
- **Two values per level.** Level `i` of the tree of `n` holds only `floor(n/2^i)` and `floor(n/2^i)+1`, so `a(n)` needs at most two primality tests per level. That's how `f(n)` in A402787 works.

---

## A402786: Records in A402487 (approved)

Live: <https://oeis.org/A402786>. You don't need to paste anything. If you edit it later:

- The draft's second FORMULA line didn't go in. If you want it:

  ```text
  a(n) <= A402787(n)/2, with equality if and only if A402787(n) is a power of 2.
  ```

- Points not yet in its comments: R1 (`x` is a term iff `2x` is, the values' version of Jason's halving) and R5 (the term just before `2^k` is the largest value of A402487 on `[2^k, 2^(k+1))`, for example 193 just before 256).
- Its current comment is my notes R2 and R3, word for word. You may want to reword it yourself in an edit.

---

## Notes for writing the comments (not for pasting)

These notes write `b(n)` for `A402487(n)` (`n >= 2`). In an entry, write `A402487(n)`, since `b` isn't defined there. "`n` is a record" means `b(n) > b(m)` for all `2 <= m < n`.

### Basic identities

- **(I1)** `b(2j) = 2*b(j)` for `j >= 2`: `2j` is composite and splits into `j` and `j`.
- **(I2)** `b(2j+1) = b(j) + b(j+1)` when `2j+1` is composite.
- **(I3)** `b(m) <= m/2`, with equality iff `m` is a power of 2.
  - The leaves are primes `>= 2` that add up to `m`, so equality means every leaf is 2.
  - Then every node is a power of 2, by induction upward. A node splits into two powers of 2 that are `>= 2` and differ by at most 1, so the two are equal and the node is a power of 2.
- **(I4)** `b(n) == n (mod 2)` for `n >= 3`. This is already a comment in A402487.

### Proofs of the A402487 formulas

- **Lines 1 to 4.**
  - Line 1 is (I1).
  - Line 2 follows from (I1) and `b(2) = 1`.
  - Line 3 applies (I1) `A007814(n)` times, each time to an argument `>= 3`.
  - Line 4 is (I3).
- **Line 5.** A composite `2^k-1` splits into `2^(k-1)-1` and `2^(k-1)`, and `b(2^(k-1)) = 2^(k-2)` by line 2.
- **Line 6.** By induction on `k`, starting from `b(3) = 1`.
  - If `2^k-1` is prime, then `m = k` and the formula gives 1.
  - If not, `k` is not in A000043, so `m` is the same for `k` and `k-1`, and line 5 adds `2^(k-2)` to `2^(k-2) - 2^(m-1) + 1`.
  - OEIS has no sequence for "the largest term of A000043 that is <= k" (searched Nov 27 2026), so line 6 cites A000043 directly.

### Facts about A402787 (positions)

- **P1.** Every power of 2 is a term. Proof: `b(2^k) = 2^(k-1)`, and `b(m) <= m/2 < 2^(k-1)` for `m < 2^k` by (I3).
- **P2, Jason's observation.** For `k >= 2`: `k` is a term iff `2k` is a term, and then `b(2k) = 2*b(k)`. Equivalently, the even terms divided by 2 are 1 followed by all the terms; the extra 1 comes from the term 2. Jason's note gives the same proof.
  - *If `k` is a term, so is `2k`.* Take any `2 <= m < 2k`:
    - `m = 2`: `b(2) = 1 < 2*b(k)`.
    - `m = 2j`, `j >= 2`: `j < k`, so `b(m) = 2*b(j) < 2*b(k)`.
    - `m` an odd prime: `b(m) = 1 < 2*b(k)`.
    - `m = 2j+1` composite: `j < k` and `j+1 <= k`, so `b(m) = b(j) + b(j+1) < 2*b(k)`.
  - *If `2k` is a term, so is `k`.* If `b(j) >= b(k)` for some `2 <= j < k`, then `b(2j) = 2*b(j) >= 2*b(k) = b(2k)` with `2j < 2k`, a contradiction.
- **P3.** If `k > 2` is a term, so is `ceiling(k/2)`. In particular every odd term is composite.
  - Even `k` follows from P2.
  - Odd `k = 2m+1`: a prime has `b = 1 = b(2)`, so `k` is composite and `b(k) = b(m) + b(m+1)`.
  - Let `M = max{b(i): 2 <= i <= m}`, reached at `i = j`. If `m+1` were not a term, then `b(m+1) <= M`, so `b(k) <= 2M = b(2j)` with `2j < k`, a contradiction.
- **P4.** Consequences of P2 and P3:
  - Every term is a power of 2 or `2^j` times an odd term.
  - The terms form a binary tree with root 2 under `k -> ceiling(k/2)`. Each term `t` has the child `2t` (always) and sometimes `2t-1`.
  - The terms in `[2^k, 2^(k+1))` are among `2t` and `2t-1` for terms `t` in `[2^(k-1), 2^k)`, plus `2^(k+1)-1` (whose parent is `2^k`). The faster PARI program uses this.
- **P5.** `a(n+1) <= 2*a(n)`, since `2*a(n)` is a term (P2) and is larger than `a(n)`. This is FORMULA line 2.
- **P6.** The number of terms in `[2^k, 2^(k+1))` is 1 + the number of odd terms below `2^(k+1)`. That's because the even terms of each block are exactly twice the terms of the previous block (P2).
  - Counts for k = 1..31: 1, 1, 2, 2, 2, 2, 2, 3, 4, 6, 9, 14, 21, 33, 54, 84, 131, 210, 337, 552, 929, 1575, 2698, 4666, 8151, 14325, 25329, 45006, 80266, 143847, 258953.
  - k <= 30 is by brute force over every n <= 2^31, and k = 31 is by the faster program.
  - The ratio of successive counts rises slowly and is 1.80 at k = 31.
  - There are 587215 terms below 2^32.
- **P7.** 143846 of the 328263 terms up to 2^31 are odd (43.8%), so dividing the terms by 2 does not give integers. The even terms divided by 2 give back the earlier terms (P2).
- **P8. The last term below each power of 2.** For `k >= 1` let `M_k = max{b(n): 2^k <= n < 2^(k+1)}`, and let `L_k` be the first `n` in that range with `b(n) = M_k`. `L_k` is the last term below `2^(k+1)`, because `2^k` beats every smaller `n` (P1). We have `M_1 = 1` and `L_1 = 2`, and for `k >= 2`:
  - `M_k = max(2*M_(k-1), b(2^(k+1)-1))`;
  - `L_k = 2^(k+1)-1` if `b(2^(k+1)-1) > 2*M_(k-1)`, otherwise `L_k = 2*L_(k-1)`.

  So `L_k = 2^(k+1) - 2^j` for some `j >= 0`.

  *Proof.* Take any `n` in the range with `n < 2^(k+1)-1`:
  - `n = 2t`: `t` is in `[2^(k-1), 2^k)`, so `b(n) = 2*b(t) <= 2*M_(k-1)`.
  - `n` an odd prime: `b(n) = 1`.
  - `n = 2t+1` composite: `t` and `t+1` are in `[2^(k-1), 2^k)`, so `b(n) = b(t) + b(t+1) <= 2*M_(k-1)`.

  The value `2*M_(k-1) = b(2*L_(k-1))` is reached, which gives the formula for `M_k`. There is no tie, because `b(2^(k+1)-1)` is odd and `2*M_(k-1)` is even (I4). When `M_k = 2*M_(k-1)`, it is first reached at `2*L_(k-1)`:
  - an even `n = 2t` before it would need `b(t) = M_(k-1)` with `t < L_(k-1)`;
  - an odd composite `n` would need `b(t) = b(t+1) = M_(k-1)`, which (I4) rules out;
  - an odd prime has `b = 1 < M_k`.

  Values:
  - `M_k` for k = 1..20: 1, 2, 5, 10, 20, 40, 80, 193, 449, 961, 1985, 3970, 7940, 15880, 31760, 63520, 127040, 254080, 508160, 1016320.
  - `j` for k = 1..31: 1, 2, 0, 1, 2, 3, 4, 0, 0, 0, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 0, 0, 0, 0, 0, 0, 1, 2.
- **P9. Which `2^k-1` are terms.** For `k >= 3`, `2^k-1` is a term iff `b(2^k-1) > 2*M_(k-2)` (P8 for the range below `2^k`). Line 6 of the A402487 formulas gives `b(2^k-1) = 2^(k-1) - 2^(m-1) + 1`.
  - Below 2^32, the terms of this form are `2^k-1` for k = 4, 9, 10, 11, 12, 25, 26, 27, 28, 29, 30. That is 15, 511, 1023, 2047, 4095, and 2^25-1 through 2^30-1.
  - Their `b` values are 5, 193, 449, 961, 1985, 16515073, 33292289, 66846721, 133955585, 268173313, 536608769.
  - Beyond 2^32, P8 and line 6 (not the data) give k = 43..60, and no k with 61 <= k <= 139.
  - Each run of such k follows a long gap between Mersenne exponents: 3 to 5, 7 to 13, 19 to 31, 31 to 61.

### Facts about A402786 (records)

- **R1.** `x` is a term iff `2x` is a term. Proof: P2, plus the fact that by (I4) an even record value occurs only at an even position `n >= 4`.
- **R2.** Every power of 2 is a term: the record at position `2^k` is `2^(k-1)` (P1).
- **R3.** The odd terms > 1 are exactly the record values at odd positions (I4).
- **R4.** `a(n) <= A402787(n)/2`, with equality iff `A402787(n)` is a power of 2 (I3).
- **R5.** For `k >= 1`, the term just before `2^k` is `M_k` from P8, the largest value of A402487 on `[2^k, 2^(k+1))`. For example, 193 = `b(511)` comes just before 256.

---

## How the programs work

**`lista(nn)` (PARI, in both entries) and `records_list` / `positions_list` (Python)**
- **Method:** fill `v[n] = A402487(n)` for `n = 2..nn` in increasing order: `v[n] = 1` if `n` is prime, else `v[floor(n/2)] + v[ceiling(n/2)]`. Both halves are smaller than `n`, so they are already filled.
- **Output:** `r` is the largest value so far, and each new maximum is printed. A402786 prints the value; A402787 prints the position `n`.
- **Cost:** one primality test and one vector entry per `n`.
- **Limit:** with GP's default 8 MB stack this works for `nn` up to about `5*10^5`, and `lista(10^6)` overflows. For more, first run `default(parisizemax, 10^9)`.

**`f(n)` (PARI; computes A402487(n))**
- Walks the tree of `n` one level at a time. Every node on a level equals `q` or `q+1`, where `q = floor(n/2^level)`, and `c` and `d` count the nodes equal to `q` and `q+1`.
- Prime nodes are added to `s` and dropped. The rest split as follows:
  - if `q` is even: `q -> q/2, q/2` and `q+1 -> q/2, q/2+1`;
  - if `q` is odd: `q -> (q-1)/2, (q+1)/2` and `q+1 -> (q+1)/2, (q+1)/2`.
- That gives the update `if(q%2, d+=c+d, c+=c+d); q\=2`, with at most two primality tests per level.

**`list_below(K)` (PARI, A402787)**
- Builds the terms block by block using P4. `S` holds the previous block's terms with their values.
- The candidates for the next block are:
  - `2t`, with value `2*b(t)`;
  - `2t-1`, for every `t` in `S` except the first, with value 1 if prime, else `f(t-1) + b(t)`;
  - `2^(k+1)-1`, with value 1 if prime, else `f(2^k-1) + 2^(k-1)` (line 5 of the A402487 formulas).
- Sorted by position, a candidate is a term exactly when its value beats every earlier candidate of the same block. This works for three reasons:
  - every term is a candidate (P4);
  - the block's first number `2^k` beats everything before the block (P1);
  - on any initial stretch of a block, the maximum is first reached at a term, so at a candidate.
- **Limits:** `K <= 28` works with the default stack (59143 terms). `K = 32` (587215 terms) takes about 5 s after `default(parisizemax, 10^9)`.

---

## What has been verified

- **Terms:** brute force over every n <= 2^31 (`records_brute.c`) and the faster method (`records.gp`) gave identical lists of 328263 records.
  - The DATA lines and both b-files come from that list.
  - The b-files have 10000 terms each, with consecutive indices from 1, single spaces and a trailing newline.
- **PARI programs**, tested with PARI/GP 2.19.0:
  - `lista` (both versions) up to `nn = 10^6`;
  - `list_below(25)` against all 10000 terms of `b-record-positions.txt`;
  - `f(n)` against `b402487.txt` for `n <= 10^5`.
- **Python programs:** tested up to `nn = 10^5`, but only with a stand-in for `sympy.isprime`, because sympy isn't installed on this machine. Both are now in A402786 and the A402787 draft, so run them once with real sympy.
- **The six A402487 formulas:** lines 1-4 on every n <= 100000 (`b402487.txt`), and lines 5-6 for k = 2..160 (PARI, with proven primality).
- **P2 in Jason's form**, on all 587215 terms below 2^32: the even terms halved are 1 followed by the terms below 2^31, and the even record values halved are the record values in order.
- **P8 and P9:** P8 against the last term of every block for k <= 31, and P9's list for k <= 32.
  - The block from 2^31 to 2^32 comes from the faster program only.
  - P9's k = 43..60 comes from P8 and line 6, not from data.
- **Proofs:** written out for you to check; they were not machine-checked. The data agree with every stated fact up to 2^31.
