# A209933 — OEIS submission notes

Live entry checked Nov 09 2026: revision #27 (approved Sep 29 2024). It has 24 terms, no b-file,
the author's conjecture a(25) = R19, and Lucas A. Brown's "Any further terms are > 10^11". Nothing
from us has been submitted yet.

One edit covers everything. The text blocks below are ready to paste into the edit form (no
`%C A......` prefixes). Change the signature date to the day you submit.

| field | action |
|---|---|
| DATA | add a(25)-a(33) (244 characters without spaces) |
| COMMENTS | keep the 3 existing lines; add 3 lines (theorem, proof, consequence); optional notes on the old lines below |
| FORMULA | add 1 line |
| EXAMPLE | add 1 line |
| LINKS | add b-file (first) + program link |
| PROG | add 2 Python programs (optional) |
| CROSSREFS | add A002275, A004023 |
| KEYWORD | drop `more` (suggested) |
| EXTENSIONS | add 1 line |
| b-file | upload `b209933.txt` (n = 1..57; longest line 321 characters) |

## DATA — replace with

```
1, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12, 15, 22, 24, 33, 44, 48, 55, 66, 77, 88, 99, 132, 264, 1111111111111111111, 2222222222222222222, 3333333333333333333, 4444444444444444444, 5555555555555555555, 6666666666666666666, 7777777777777777777, 8888888888888888888, 9999999999999999999
```

(Adding a(34) = 13333333333333333332 would bring it to 265 characters, just over the usual
limit of about 260.)

## COMMENTS — add after the existing lines

```
Theorem: k is a term if and only if k = 15, k = 48, or k = c*R_j, where c is one of 1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24 and R_j = (10^j-1)/9 = A002275(j) is 1 or a prime repunit (A004022). - _Jeff Sponaugle_, Nov 09 2026
Proof: let D be the set of digits 1..9 that divide k, and L = lcm(D), so L | k. A term cannot be divisible by 10 (10 would be a divisor with a 0 digit), so there are 30 possible sets D. Write k = L*m. For each divisor d of L, d*m = k/(L/d) is a divisor of k, so all digits of every d*m lie in D. Reading m from its last digit, the carries floor(d*(m mod 10^i)/10^i), d | L, form the state of a finite automaton. A short computation for each of the 30 sets D (the number of strings of each length reaching each state is constant from length 3 on) shows that m is a repunit and L is one of 1, ..., 9, 12, 24, apart from m = 1, L = 15 (k = 15) and m = 2, L = 24 (k = 48). So every other term is c*R_j with c = L. If D is a divisor of R_j, then d*D divides k for every d | c, so D is a repunit R_t, and t | j. For composite j, R_j/R_t (1 < t < j) has a 0 digit; so j is prime and R_j has no divisors other than 1 and itself. Conversely, if R_j is prime, the divisors of c*R_j are d and d*R_j for d | c. These are repdigits, 12*R_j = 133..32 and 24*R_j = 266..64, and their digits all divide c. - _Jeff Sponaugle_, Nov 09 2026
Consequently a(25)-a(35) are c*R_19, a(36)-a(46) are c*R_23 and a(47)-a(57) are c*R_317, with c = 1, 2, ..., 9, 12, 24 in that order, and a(58) = R_1031. - _Jeff Sponaugle_, Nov 09 2026
```

Optional, about the existing lines (editors often handle this themselves):

* Line 1 ends "Conjecture: next term a(25) = prime repunit with 19 digits 1." You could append
  `[This is true; see the theorem below. - _Jeff Sponaugle_, Nov 09 2026]`.
* Brown's "Any further terms are > 10^11" is out of date once a(25) is in DATA. An editor may
  reword it as "There are no terms between 264 and 10^11". It is his signed line, so it is best
  to just mention it in the discussion note.

## FORMULA — add

```
For n >= 25, a(n) = c(1 + ((n-25) mod 11)) * A004022(2 + floor((n-25)/11)), where c = (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24). - _Jeff Sponaugle_, Nov 09 2026
```

## EXAMPLE — add after the existing line

```
a(34) = 12*R_19 = 13333333333333333332. Since R_19 is prime, its divisors are 1, 2, 3, 4, 6, 12 and R_19 = 111..1, 2*R_19 = 222..2, 3*R_19 = 333..3, 4*R_19 = 444..4, 6*R_19 = 666..6, 12*R_19 = 133..32, whose digits 1, 2, 3, 4, 6 all divide 12*R_19.
```

## LINKS — add (b-file line first, before Brown's link)

```
Jeff Sponaugle, <a href="/A209933/b209933.txt">Table of n, a(n) for n = 1..57</a>
Jeff Sponaugle, <a href="https://github.com/jeffsponaugle/Mathpub/tree/main/A209933">C program and proof verification</a>
```

The GitHub link needs the A209933 folder pushed to the Mathpub repo first.

## PROG — add (optional; both tested, with a sympy stand-in)

```
(Python)
from sympy import divisors
def ok(k): return all(c != '0' and k % int(c) == 0 for d in divisors(k) for c in str(d))
print([k for k in range(1, 10**4) if ok(k)]) # _Jeff Sponaugle_, Nov 09 2026
(Python) # terms with at most maxdigits digits, using the theorem in Comments
from sympy import isprime
def A209933_list(maxdigits):
    R = [1]+[r for r in ((10**j-1)//9 for j in range(2, maxdigits+1)) if isprime(r)]
    return sorted(k for k in [15, 48]+[c*r for r in R for c in (1, 2, 3, 4, 5, 6, 7, 8, 9, 12, 24)] if len(str(k)) <= maxdigits)
print(A209933_list(25)) # _Jeff Sponaugle_, Nov 09 2026
```

## CROSSREFS — replace the first line with

```
Cf. A002275, A004022, A004023, A034838, A037278.
```

(Keep the second line, `Cf. A027750.`)

## KEYWORD

Live: `nonn,base,more,hard`. Suggest `nonn,base,hard`. Every term that fits in a b-file is now
known; the next one, a(58) = R_1031, has 1031 digits. Whether to keep `hard` is the editors' call.

## EXTENSIONS — add

```
a(25)-a(33) and b-file from _Jeff Sponaugle_, Nov 09 2026
```

## Discussion note

```
New terms a(25)-a(33), a b-file to n = 57, and a theorem that settles the sequence: the terms are 15, 48 and c*R_j with c in {1..9, 12, 24} and R_j = 1 or a prime repunit. The author's conjecture a(25) = R_19 follows. The computer step of the proof (a carry automaton for each of 30 digit sets) was done twice, by a C program and by an independent Python script. As further checks, an explicit search lists all terms below 10^70 with full divisor checks (exactly the 46 predicted), and brute force to 10^10 gives the 24 known terms. Lucas Brown's "Any further terms are > 10^11" might now read "There are no terms between 264 and 10^11".
```

## Checks behind this (all in `results/`)

* `a209933 theorem`: automaton fixed point for all 30 digit sets.
* `a209933 dfs 70`: 46 terms < 10^70 = theorem; 772 candidates fully factored, 0 undecided.
* `a209933 brute 10000000000`: 24 terms.
* `a209933 bfile`: 57 terms, each checked against the definition.
* `verify.py`: independent Python check, PASSED.
