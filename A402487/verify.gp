\\ verify.gp -- independent check of b402487.txt for OEIS A402487.
\\ Uses M. F. Hasler's memoized PARI program from the entry (proven isprime).
\\ Usage:  gp -q -f verify.gp > pari_b.txt ; cmp pari_b.txt b402487.txt
{M402487=Map(); A402487(n)=if(isprime(n), 1, mapisdefined(M402487,n,&n),n, mapput(M402487, n, n=A402487(n\2)+A402487(n\/2));n)}
N = 100000;
for(n=2, N, print(n, " ", A402487(n)));
quit;
