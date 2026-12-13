\\ =====================================================================
\\  a400935.gp -- compute / extend OEIS A400935 (and A116294) with PARI/GP
\\ =====================================================================
\\
\\  A400935: numbers N whose decimal digits are a followed by a+1 and that
\\           are also N = b*(b+1).   A116294 lists the b's.
\\
\\  If a+1 has d digits, N = a*10^d + (a+1) = a*M + 1 with M = 10^d + 1, so
\\      N = b(b+1)  <=>  b^2 + b - 1 = a*M.
\\  N < M^2 forces 0 < b < M, so each root of x^2 + x - 1 (mod M) in [0, M)
\\  is exactly one candidate b, and it is a term iff a = (b^2+b-1)/M has
\\  10^(d-1) <= a+1 < 10^d.  The roots are (-1 +- sqrt(5))/2 modulo each
\\  prime power of M, glued by CRT: they exist iff kronecker(5, p) = 1 for
\\  every prime p | M, and then there are exactly 2^omega(M) of them.
\\
\\  So the whole problem is factoring 10^d + 1 = prod_{k | 2d, k !| d} Phi_k(10).
\\  Every prime factor of Phi_k(10) with 5 | k is 1 (mod 5), hence whether d
\\  has any terms depends only on m = d / 5^v5(d), and a cheap Jacobi symbol
\\  kronecker(5, C) = -1 on an unfactored cofactor C already proves "no terms".
\\  Factorizations of the Phi_k(10) are cached in CACHE so runs can resume.
\\
\\  Usage (from this directory):
\\     gp -q a400935.gp
\\     ? run(93)            \\ all d <= 93, 60 s per factoring attempt
\\     ? run(120, 600)      \\ allow 10 minutes per attempt
\\     ? survey(150)        \\ what still blocks each undecided d (no factoring)
\\     ? verify()           \\ independent checks of the output files
\\     ? proveall()         \\ prove every cached prime factor prime
\\  Long factorizations can run as separate processes, in parallel:
\\     gp -q a400935.gp <<< 'work(188, 86400)' > work188.out &
\\  Outputs: b400935.txt (n, A400935(n)), b116294.txt (n, A116294(n)),
\\           a400935.log (what happened for each d), cyclo10.cache.
\\ =====================================================================

default(parisizemax, 2^34);
default(factor_add_primes, 1);   \\ primes found by an aborted factor() are kept

CACHE = "cyclo10.cache";   \\ lines [k, primes, exponents, cofactor]; most complete wins
LOG   = "a400935.log";
CF = Map();                 \\ k -> [P, E, C]:  Phi_k(10) = prod P[i]^E[i] * C

Klist(d) = select(k -> d % k, divisors(2*d));   \\ 10^d+1 = prod Phi_k(10), k in Klist(d)
core5(d) = d / 5^valuation(d, 5);

\\ ---------------- factorization cache ----------------

\\ fold a factorization matrix F of the current cofactor into state st
absorb(st, F) = {
  my(P = st[1], E = st[2], C = 1, j, o);
  for (i = 1, #F~,
    my(q = F[i, 1], e = F[i, 2]);
    if (q == 1, next);
    if (!ispseudoprime(q), C *= q^e; next);
    j = 0; for (t = 1, #P, if (P[t] == q, j = t; break));
    if (j, E[j] += e, P = concat(P, q); E = concat(E, e)));
  o = vecsort(P,, 1);
  [vector(#o, i, P[o[i]]), vector(#o, i, E[o[i]]), C]
};

checkcomp(k, st) = {
  my(P = st[1], E = st[2], C = st[3]);
  if (prod(i = 1, #P, P[i]^E[i]) * C != polcyclo(k, 10),
    error("cache: product mismatch for Phi_", k, "(10)"));
  for (i = 1, #P, if (!ispseudoprime(P[i]),
    error("cache: composite listed as prime for Phi_", k, "(10)")));
  if (C > 1 && ispseudoprime(C), error("cache: prime cofactor for Phi_", k, "(10)"));
};

loadcache() = {
  my(v = iferr(readvec(CACHE), err, []), T);
  CF = Map();
  for (i = 1, #v, my(k = v[i][1], st = [v[i][2], v[i][3], v[i][4]], old);
    \\ keep the most complete entry (smallest cofactor), whatever the line order
    if (!mapisdefined(CF, k, &old) || st[3] <= old[3], mapput(CF, k, st)));
  T = Mat(CF);
  for (i = 1, #T~, checkcomp(T[i, 1], T[i, 2]));
  #T~
};

savecomp(k, st) = mapput(CF, k, st); write(CACHE, [k, st[1], st[2], st[3]]);

\\ state of Phi_k(10); trial division the first time it is seen
comp(k) = {
  my(st);
  if (mapisdefined(CF, k, &st), return(st));
  st = absorb([[], [], 1], factor(polcyclo(k, 10), 2^20));
  savecomp(k, st);
  st
};

\\ try to finish factoring Phi_k(10) within T seconds (keeps partial progress)
tryfactor(k, T) = {
  my(st = comp(k), C = st[3], F, found = List());
  if (C == 1 || T <= 0, return(st));
  F = alarm(T, factor(C));
  if (type(F) != "t_ERROR", st = absorb(st, F); savecomp(k, st); return(st));
  \\ timed out: harvest primes that factor() found before the alarm
  my(A = addprimes());
  for (i = 1, #A, while (C % A[i] == 0, C /= A[i]; listput(found, A[i])));
  if (#found,
    F = matrix(#found + 1, 2, i, j, if (j == 2, 1, if (i <= #found, found[i], C)));
    st = absorb(st, F); savecomp(k, st));
  st
};

\\ ---------------- deciding a given d ----------------

\\ witness that Phi_k(10) contains a prime p with (5/p) = -1, else 0
badwitness(st) = {
  for (i = 1, #st[1], if (kronecker(5, st[1][i]) == -1, return(st[1][i])));
  if (st[3] > 1 && kronecker(5, st[3]) == -1, return(-1));   \\ -1: Jacobi on cofactor
  0
};

\\ [1] = d has terms (10^d+1 fully factored);  [-1, k, w] = no terms, witness w
\\ in Phi_k(10);  [0, ks] = undecided, Phi_k(10) for k in ks still needs factoring
dstatus(d, T) = {
  my(K = Klist(core5(d)), w, unk = List());
  for (i = 1, #K, w = badwitness(comp(K[i])); if (w, return([-1, K[i], w])));
  K = vecsort(K, k -> comp(k)[3]);                \\ cheapest cofactors first
  for (i = 1, #K,
    my(st = tryfactor(K[i], T));
    w = badwitness(st); if (w, return([-1, K[i], w]));
    if (st[3] > 1, listput(unk, K[i])));
  if (#unk, return([0, Vec(unk)]));
  \\ the rest (5 | k) cannot hurt, but must be factored to list the roots
  K = vecsort(select(k -> k % 5 == 0, Klist(d)), k -> comp(k)[3]);
  for (i = 1, #K, if (tryfactor(K[i], T)[3] > 1, listput(unk, K[i])));
  if (#unk, [0, Vec(unk)], [1])
};

\\ ---------------- the roots ----------------

\\ factorization matrix of 10^d + 1 from the cached components
fac10(d) = {
  my(K = Klist(d), PE = Map(), e0, F);
  for (i = 1, #K,
    my(st = comp(K[i]));
    if (st[3] > 1, error("Phi_", K[i], "(10) is not fully factored"));
    for (j = 1, #st[1],
      my(p = st[1][j], e = st[2][j]);
      mapput(PE, p, if (mapisdefined(PE, p, &e0), e0 + e, e))));
  F = Mat(PE);
  if (factorback(F) != 10^d + 1, error("fac10: product check failed for d = ", d));
  F
};

\\ lift a root z of x^2+x-1 mod p to mod p^e (Newton; 2z+1 is a unit since p != 5)
hensel(z, p, e) = {
  my(Z = Mod(z, p^e));
  while (Z^2 + Z - 1 != 0, Z -= (Z^2 + Z - 1) / (2*Z + 1));
  lift(Z)
};

\\ sorted list of all b (terms of A116294) whose a+1 has d digits; d must be good
broots(d) = {
  my(M = 10^d + 1, F = fac10(d), w = #F~, Q, R, Eb, D, r, lo, hi, c, rlo, rhi, s,
     out = List());
  Q = vector(w, i, F[i, 1]^F[i, 2]);
  R = vector(w, i, my(z = polrootsmod('x^2 + 'x - 1, F[i, 1]));
                   if (#z != 2, error("no square root of 5 mod ", F[i, 1]));
                   hensel(lift(z[1]), F[i, 1], F[i, 2]));
  Eb = vector(w, i, my(t = M / Q[i]); t * lift(Mod(t, Q[i])^-1));  \\ CRT idempotents
  r = sum(i = 1, w, R[i] * Eb[i]) % M;
  D = vector(w, i, ((-1 - 2*R[i]) * Eb[i]) % M);     \\ effect of R[i] -> -1-R[i]
  \\ need max(1, 10^(d-1)-1) <= a <= 10^d-2, i.e. lo <= b(b+1) <= hi
  lo = max(1, 10^(d-1) - 1) * M + 1;  hi = (10^d - 2) * M + 1;
  c = sqrtint(4*lo + 1); if (c^2 < 4*lo + 1, c++); rlo = c \ 2;
  rhi = (sqrtint(4*hi + 1) - 1) \ 2;
  s = vectorsmall(w);
  if (r >= rlo && r <= rhi, listput(out, r));
  for (t = 1, 2^w - 1,                                  \\ Gray-code walk over all 2^w roots
    my(i = valuation(t, 2) + 1);
    if (s[i], r -= D[i]; if (r < 0, r += M); s[i] = 0,
              r += D[i]; if (r >= M, r -= M); s[i] = 1);
    if (r >= rlo && r <= rhi, listput(out, r)));
  vecsort(Vec(out))
};

\\ ---------------- driver ----------------

logline(s) = print(s); write(LOG, s);

\\ Decide every d = 1..dmax (d = number of digits of a+1), spending at most
\\ T seconds per factoring attempt (T = 0: only use the cache, trial division
\\ and Jacobi symbols).  An undecided d does not stop the run, but terms are
\\ written only for d below the first undecided one, so the b-files are always
\\ complete and in order.  At most maxn terms are written.  Returns
\\ [first undecided d (or dmax+1), number of terms in the complete range].
run(dmax, T = 60, maxn = 10000) = {
  my(n = 0, fb, fr, res, B, t0, dstop = dmax + 1, nall = 0, und = List());
  loadcache();
  fb = fileopen("b400935.txt", "w"); fr = fileopen("b116294.txt", "w");
  write(LOG, "---- run(", dmax, ", ", T, ", ", maxn, ")");
  for (d = 1, dmax,
    t0 = getwalltime();
    res = dstatus(d, T);
    if (res[1] == 0,
      listput(und, d); dstop = min(dstop, d);
      logline(Strprintf("d=%d UNDECIDED: need Phi_k(10) for k = %s (cofactors of %s digits)",
                        d, res[2], apply(k -> #digits(comp(k)[3]), res[2])));
      next);
    if (res[1] == -1,
      logline(Strprintf("d=%d none: Phi_%d(10) has %s", d, res[2],
                        if (res[3] == -1, "an unfactored cofactor C with (5/C) = -1",
                            Str("the prime ", res[3], ", (5/p) = -1"))));
      next);
    B = broots(d);
    if (d < dstop, nall += #B;
      for (i = 1, #B, if (n < maxn, n++;
        filewrite(fb, Str(n, " ", B[i] * (B[i] + 1)));
        filewrite(fr, Str(n, " ", B[i])))));
    logline(Strprintf("d=%d %d terms (omega(10^d+1) = %d)%s  [%d ms]", d, #B, #fac10(d)~,
                      if (d < dstop, Str("  total ", nall), "  (after an undecided d)"),
                      getwalltime() - t0)));
  fileclose(fb); fileclose(fr);
  logline(Strprintf("complete for all d < %d: %d terms, %d written to b400935.txt; undecided d: %s",
                    dstop, nall, n, Vec(und)));
  [dstop, nall]
};

\\ Look ahead without factoring or writing files: for every undecided d <= dmax,
\\ which Phi_k(10) still blocks it.  Returns [k, cofactor digits, first d blocked]
\\ sorted by d -- the to-do list for work() below.
survey(dmax) = {
  my(R = Map(), res, v);
  loadcache();
  for (d = 1, dmax, res = dstatus(d, 0);
    if (res[1] == 0, for (i = 1, #res[2],
      if (!mapisdefined(R, res[2][i]), mapput(R, res[2][i], d)))));
  v = Mat(R);
  v = vector(#v~, i, [v[i, 1], #digits(comp(v[i, 1])[3]), v[i, 2]]);
  vecsort(v, 3)
};

\\ Factor one component in its own process, e.g. in parallel from the shell:
\\     gp -q a400935.gp <<< 'work(188, 86400)' &
\\ Results go to the shared cache, which every later run() picks up.
work(k, T) = {
  my(st, t0 = getwalltime());
  loadcache();
  st = tryfactor(k, T);
  printf("Phi_%d(10): %s after %d s\n", k,
         if (st[3] == 1, Str("fully factored, ", #st[1], " primes"),
                         Str("a ", #digits(st[3]), "-digit cofactor remains")),
         (getwalltime() - t0) \ 1000);
};

\\ ---------------- independent checks ----------------

\\ the cache holds BPSW probable primes; prove every one of them (APR-CL/ECPP)
proveall() = {
  my(T, n = 0, t0 = getwalltime());
  loadcache(); T = Mat(CF);
  for (i = 1, #T~, my(P = T[i, 2][1]);
    for (j = 1, #P, if (!isprime(P[j]), error("not prime: ", P[j])); n++));
  printf("proveall: all %d cached prime factors proved prime [%d s]\n", n, (getwalltime() - t0) \ 1000);
};

\\ does N's decimal expansion split as a, a+1 (no leading zeros)?
isconcat(N) = {
  my(L = #digits(N));
  for (j = 1, L - 1, my(t = 10^j, a = N \ t, c = N % t);
    if (a >= 1 && c == a + 1 && c >= t / 10, return(1)));
  0
};
ispronic(N) = issquare(4*N + 1);

\\ every line of the b-file must be a term, strictly increasing, and b(b+1) = N;
\\ plus brute force over all a for d <= dbrute must reproduce the same terms
verify(dbrute = 6) = {
  my(A = readvec_pairs("b400935.txt"), B = readvec_pairs("b116294.txt"), bf = List());
  if (#A != #B, error("b-files have different lengths"));
  for (i = 1, #A,
    if (A[i] != B[i] * (B[i] + 1), error("n=", i, ": A400935 != b(b+1)"));
    if (!ispronic(A[i]) || !isconcat(A[i]), error("n=", i, ": not a term"));
    if (i > 1 && A[i] <= A[i-1], error("n=", i, ": not increasing")));
  for (d = 1, dbrute, my(M = 10^d + 1);
    for (a = max(1, 10^(d-1) - 1), 10^d - 2, if (ispronic(a*M + 1), listput(bf, a*M + 1))));
  bf = Vec(bf);
  for (i = 1, #bf, if (i > #A || A[i] != bf[i], error("brute force disagrees at n=", i)));
  if (#A > #bf && A[#bf + 1] < 10^(2*dbrute), error("brute force missed a term"));
  printf("verify: %d terms OK (strictly increasing, each = b(b+1) and a||a+1); brute force for d <= %d matches %d terms\n",
         #A, dbrute, #bf);
};

\\ read "n value" lines into a vector of values (checks n = 1, 2, 3, ...)
readvec_pairs(file) = {
  my(L = readstr(file), v = vector(#L));
  for (i = 1, #L, my(w = strsplit(L[i], " "));
    if (eval(w[1]) != i, error(file, ": bad index on line ", i));
    v[i] = eval(w[2]));
  v
};
