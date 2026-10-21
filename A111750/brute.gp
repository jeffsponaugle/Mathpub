f(k)=k^3-k^2+1;
L=List(); forprime(p=2,2*10^8, if(isprime(f(p)) && isprime(f(p+1)) && isprime(f(p+2)) && isprime(f(p+3)), listput(L,p))); print(#L); writevec=0; L=Vec(L); for(i=1,#L, write("brute.txt",L[i]));
