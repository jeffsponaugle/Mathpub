\\ Independent brute-force check of single steps of A398436 from a b-file.
\\ usage: gp -q verify_step.gp  (set BF and NS below via -D or edit)
checkstep(v, n) = {
  my(P = prod(i=1, n-1, v[i]), lo = v[n-1], t = v[n], bad = 0, ncand = 0);
  for (c = lo+1, t-1, if (!isprime(c) && gcd(c, P) == 1, ncand++; if (ispseudoprime(P+c), bad++; print("  !! smaller valid c = ", c))));
  if (isprime(t) || gcd(t, P) != 1 || !ispseudoprime(P+t), bad++; print("  !! a(n) itself fails"));
  printf("n=%d a(n)=%d: %d coprime composites below it all give composite P+c; P+a(n) BPSW-prime (%d digits): %s\n",
         n, t, ncand, #digits(P+t), if(bad, "FAIL", "OK"));
}
v = apply(s -> eval(strsplit(s, " ")[2]), readstr(BF));
foreach(NS, n, checkstep(v, n));
