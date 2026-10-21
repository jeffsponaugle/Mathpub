is(k)=if(k%2, !isprimepower(k) && !isprimepower(k-1) && !isprimepower(k+1), omega(k-1)>2 && omega(k+1)>2);
v=select(is,[1..700]); write("pari700.txt", strjoin(apply(x->Str(x),v),"\n"));
n=0; k=0; while(n<10000, k++; if(is(k), n++; write("b216467.txt", n, " ", k)));
