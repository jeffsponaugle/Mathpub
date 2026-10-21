# OEIS update text — submitted and accepted 2026-10-12

(A232865 rev. #53 and A125826 rev. #67 now include a(20). The accepted A232865 comment gives
a(21) > 4.93×10^16; the search has since reached a(21) > 50769746973296171, see README.)

## A232865 — append a(20)

New data (append to %S/%T/%U):

    ...,6152744788157173,47008163075851819,47717057359853137

    %E A232865 a(20) from _Your Name_, Oct 12 2026

Optional comment, once the search has passed a point X with no further hit:

    %C A232865 a(21) > X. - _Your Name_, <date>

## A125826 — append a(20)

    ...,174172511353413,1258223430425543,1276685852889135

    %E A125826 a(20) from _Your Name_, Oct 12 2026

## Notes for the editors (submission comment, not sequence data)

p = 47717057359853137 is prime (PARI/GP isprime). pi(p) = 1276685852889135 = m, and m divides
Sum_{k=1..m} prime(k)^7. Both were computed independently of the search with a Lucy_Hedgehog
prime-sum computation modulo eight 62-bit primes plus 2^64, combined by CRT. That computation also
confirms pi(p-1) = m-1. The quotient (the integer average of the 7th powers) is
68747756933871369973884471275845771301684443778802641755841156962440157914854953876860486497855858648435481028504554.

There is no term between a(19) and p. A segmented-sieve search, starting from the exact state at a(19),
tested every odd m. Even m cannot divide the sum, because Sum_{k<=m} prime(k)^7 == m-1 (mod 2). The
interval was then re-scanned with independent CPU arithmetic, and that run ended exactly on the Lucy
state at p.
