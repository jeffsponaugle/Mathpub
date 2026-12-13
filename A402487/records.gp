\\ records.gp -- records of OEIS A402487 and where they occur, for n < 2^K.
\\ Usage:  K=40 gp -q -f records.gp > records.txt   (prints "n a(n)" per record)
default(parisizemax, 8*10^9);

\\ a402487(n): the nodes on each level of the partition tree take only two
\\ consecutive values q and q+1, with multiplicities c0 and c1.
a402487(n) =
{
  my(q = n, c0 = 1, c1 = 0, m = 0);
  while(c0 || c1,
    if(c0 && isprime(q), m += c0; c0 = 0);
    if(c1 && isprime(q+1), m += c1; c1 = 0);
    if(q % 2, c1 += c0 + c1, c0 += c0 + c1);
    q \= 2);
  m;
}

\\ Every a(n) with n < 2^k is < 2^(k-1) = a(2^k), so the records in the block
\\ 2^k <= n < 2^(k+1) are its left-to-right maxima.  Since a(2m) = 2a(m) and
\\ a(2m+1) = a(m) + a(m+1) for composite 2m+1, those can only sit at 2p or
\\ 2p-1 for a record p of the previous block (p > 2^(k-1) for 2p-1), or at
\\ 2^(k+1)-1.  The records are the left-to-right maxima of these candidates.
A402487_records(K) =
{
  my(S = [[2, 1]], R = List([[2, 1]]), C, T, best, p, v, c);
  for(k = 2, K-1,
    C = List();
    for(i = 1, #S,
      p = S[i][1]; v = S[i][2];
      listput(C, [2*p, 2*v]);
      if(i > 1,
        c = 2*p - 1;
        listput(C, [c, if(isprime(c), 1, a402487(p-1) + v)])));
    c = 2^(k+1) - 1;
    listput(C, [c, if(isprime(c), 1, a402487(2^k-1) + 2^(k-1))]);
    C = vecsort(Vec(C), 1);
    T = List(); best = 0;
    for(i = 1, #C, if(C[i][2] > best, best = C[i][2]; listput(T, C[i])));
    S = Vec(T);
    for(i = 1, #S, listput(R, S[i])));
  Vec(R);
}

{
  my(R = A402487_records(eval(getenv("K"))));
  for(i = 1, #R, print(R[i][1], " ", R[i][2]));
}
quit;
