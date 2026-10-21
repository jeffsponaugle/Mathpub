f(k)=k^3-k^2+1;
ok(p)=isprime(p) && isprime(f(p)) && isprime(f(p+1)) && isprime(f(p+2)) && isprime(f(p+3));
v=readvec("terms_only.txt"); bad=0; for(i=1,#v, if(!ok(v[i]), bad++; print("BAD ",i," ",v[i]))); print("checked ",#v," bad=",bad);
for(i=2,#v, if(v[i]<=v[i-1], print("ORDER ",i)));
