\\ For each open n: the least k with p = 2^(k+1)-1-n prime (proved by isprime), and a check that sigma(2^k*p) = 2*2^k*p + n.
v = [3342, 4362, 4498, 4942, 5466, 5470, 5878, 6310, 7750, 8326, 9362, 9922, 9982];
{
for (i = 1, #v,
  n = v[i]; k = 1;
  while (2^(k+1)-1-n < 2 || !ispseudoprime(2^(k+1)-1-n), k++);
  p = 2^(k+1)-1-n; x = 2^k*p;
  print(n, "  k=", k, "  p digits=", #digits(p), "  isprime(p)=", isprime(p), "  sigma(x)-2x=", sigma(2^k)*(p+1) - 2*x)
);
}
