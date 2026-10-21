\\ verify.gp -- independent PARI/GP checker for A383505
\\ ====================================================
\\
\\ A383505(n) = least k >= 0 with binomial(k*n, k+1) == -1 (mod n), or -1.
\\
\\ This file shares no code or formula with the search programs.  Residues
\\ of binomial coefficients modulo prime powers are computed with Granville's
\\ theorem (A. Granville, "Arithmetic properties of binomial coefficients I",
\\ 1997, Theorem 1), where the search programs use the factorial method.
\\
\\ Granville's theorem, in the case needed here: if adding r and m-r in base
\\ p produces no carries, then
\\     binomial(m, r) == prod_{j >= 0} (N_j!)_p / ((M_j!)_p (R_j!)_p)  (mod p^q),
\\ where N_j = floor(m/p^j) mod p^q, M_j = floor(r/p^j) mod p^q,
\\ R_j = floor((m-r)/p^j) mod p^q, and (x!)_p is the product of the
\\ integers in [1, x] that are not divisible by p.  If there is a carry, p
\\ divides binomial(m, r) (Kummer), so it cannot be == -1 mod p^q.
\\
\\ Usage:   gp -q verify.gp   then e.g.   isok(6, 341)   or   brute(6, 400)
\\ Used by verify_all.py, which writes a script that read()s this file.

\\ Cache of the tables built by fptab(), keyed by [p, q].
FPTAB = Map();

\\ fptab(p, q): table of p-free partial factorials modulo p^q.
\\   Inputs:  prime p, exponent q >= 1
\\   Returns: vector t of length p^q + 1 with t[x+1] = (x!)_p mod p^q for
\\            x = 0 .. p^q (GP vectors are 1-based).  Cached in FPTAB.
\\   Failure: time and memory grow like p^q (fine for the prime powers that
\\            divide the n of interest).
fptab(p, q) = {
  my(t);
  if (mapisdefined(FPTAB, [p, q], &t), return(t));
  my(pq = p^q); t = vector(pq + 1); t[1] = 1;
  for (x = 1, pq, t[x + 1] = t[x] * if (x % p, x, 1) % pq);
  mapput(FPTAB, [p, q], t); t;
}

\\ binomunit(m, r, p, q): binomial(m, r) mod p^q when it is a unit.
\\   Inputs:  integers 0 <= r <= m, prime p, exponent q >= 1
\\   Returns: binomial(m, r) mod p^q (an integer in [0, p^q)) if p does not
\\            divide binomial(m, r); -1 if it does (some carry when adding r
\\            and m-r in base p).  -1 is a sentinel, never a residue.
\\   Method:  first the carry test, then the product in Granville's theorem.
\\   Failure: r > m makes m-r negative and the result meaningless.
binomunit(m, r, p, q) = {
  my(pq = p^q, t = fptab(p, q), s = m - r, x = r, y = s, c = 0, res = Mod(1, pq));
  while (x || y || c, c = (x % p + y % p + c >= p); if (c, return(-1)); x \= p; y \= p);
  x = m; y = r;
  while (x, res *= Mod(t[x % pq + 1], pq) / (Mod(t[y % pq + 1], pq) * Mod(t[s % pq + 1], pq));
         x \= p; y \= p; s \= p);
  lift(res);
}

\\ isok(n, k): is binomial(k*n, k+1) == -1 (mod n) ?
\\   Inputs:  n >= 1, k >= 0
\\   Returns: 1 if binomial(k*n, k+1) == p^q - 1 (mod p^q) for every prime
\\            power p^q || n (equivalently == -1 mod n, by CRT); else 0.
\\            isok(1, k) = 1 since every integer is == -1 (mod 1).
\\   Note:    k = 0 gives binomial(0, 1) = 0, which is -1 mod n only for n = 1;
\\            binomunit(0, 1, ...) would see r > m, so k = 0 is answered first.
isok(n, k) = {
  my(f = factor(n));
  if (n == 1, return(1));
  if (k == 0, return(0));
  for (i = 1, #f~, my(p = f[i, 1], q = f[i, 2]);
    if (binomunit(k * n, k + 1, p, q) != p^q - 1, return(0)));
  1;
}

\\ brute(n, kmax): least solution below kmax, by testing every k.
\\   Inputs:  n >= 1, kmax >= 0
\\   Returns: the least k in [0, kmax) with isok(n, k), or -1 if none.
\\            Does not use the reduction k == -1 (mod n), so it also checks
\\            that reduction.
\\   Cost:    kmax calls of isok -- only for small kmax.
brute(n, kmax) = for (k = 0, kmax - 1, if (isok(n, k), return(k))); -1;
