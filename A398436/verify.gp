\\ brute force: smallest composite c > last with gcd(c,P)=1 (necessary) and P+c BPSW-prime
P=1; last=0;
for(n=1,120, c=last+1; while(!(c>1 && !isprime(c) && gcd(c,P)==1 && ispseudoprime(P+c)), c++); print(n," ",c); P*=c; last=c)
