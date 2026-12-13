# A122717 — proposed additions

Proposed on top of the current draft (Arnav Garg, Nov 04 2026, terms through a(18)).
Replace `_Your Name_` with your OEIS signature before submitting.

## DATA

```
0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 111696081881, 1061169181691, 0, 106999008890801, 1006089809099981, 10008018816981191, 100161686888168861, 1000101081088161161, 10000611811901001881, 100000619600981818181, 1000000008806698000091, 10000000608119196811691
```

(252 characters, a(1)-a(23). Terms a(24)-a(30) go in the b-file.)

## LINKS

```
_Your Name_, <a href="/A122717/b122717.txt">Table of n, a(n) for n = 1..30</a>
```

Upload `b122717.txt` (in this directory) as the b-file.

## COMMENTS

```
Every member of a twin bemirp group must end in 1 (bemirps begin and end with 1, see A048895), so a(n) has digits in {0,1,6,8,9} with first and last digit 1. The digit sum is unchanged by reversal and by swapping 6 and 9, so all four members are congruent mod 3; for each member and its +2 partner to be prime, the digit sum of a(n) must be 2 (mod 3). - _Your Name_, Nov 05 2026
a(n) > 0 for 15 <= n <= 30; a(n) = 0 for n <= 11 and n = 14 (exhaustive search). - _Your Name_, Nov 05 2026
```

## EXAMPLE

```
a(19) = 1000101081088161161: 1000101081088161161, 1000101081088191191, 1611618801801010001 and 1911918801801010001 are bemirps and each plus 2 is prime.
a(20) = 10000611811901001881: 10000611811901001881, 10000911811601001881, 18810010611811900001 and 18810010911811600001 are bemirps and each plus 2 is prime.
```

(The draft already has examples for a(15)-a(18); two more are enough. Others, if wanted:
a(21): 100000619600981818181, 100000916900681818181, 181818186009619000001, 181818189006916000001;
a(22): 1000000008806698000091, 1000000008809968000061, 1600008699088000000001, 1900008966088000000001;
a(23): 10000000608119196811691, 10000000908116169811961, 16911896161180900000001, 19611869191180600000001.)

## PROGRAM

```
(PARI) \\ checks whether P is a term (P must also be the least such n-digit number)
isok(P) = my(v=digits(P), sw(w)=apply(d->if(d==6, 9, if(d==9, 6, d)), w), g=[P, fromdigits(sw(v)), fromdigits(Vecrev(v)), fromdigits(Vecrev(sw(v)))]); #Set(g)==4 && #setminus(Set(v), [0, 1, 6, 8, 9])==0 && vecmin(apply(x->isprime(x) && isprime(x+2), g)); \\ _Your Name_, Nov 05 2026
```

## KEYWORD

Remove `more` (if the b-file is accepted; the sequence is now extended well beyond the draft).

```
base,nonn
```

## EXTENSIONS

Keep the existing lines and add:

```
a(19)-a(30) from _Your Name_, Nov 05 2026
```

## Discussion comment (for the edit history)

> Extended to a(30). Search: n-digit numbers with digits {0,1,6,8,9}, first and last digit 1, tested in increasing order; candidates sieved by primes 3..101 (all four members and their +2 partners), survivors tested with GMP, first full hit taken as a(n). The search reproduces all draft terms a(1)-a(18), including the zeros for n <= 11 and n = 14 and the corrected a(15). All 8 primes for each term a(12)-a(30) were proved with PARI/GP isprime.
