#!/bin/sh
# run.sh n k N parts  -> runs q3g in parallel parts, appends summary to results.txt
n=$1; k=$2; N=$3; P=$4
d=runs/k${k}_n${n}_N${N}
mkdir -p $d
start=$(date +%s)
seq 0 $((P-1)) | xargs -P 14 -I{} sh -c "[ -s $d/{}.txt ] || ./q3g $n $k $N $P {} > $d/{}.txt.tmp && mv $d/{}.txt.tmp $d/{}.txt"
end=$(date +%s)
cat $d/*.txt | awk -v n=$n -v k=$k -v N=$N -v P=$P -v s=$((end-start)) '{for(i=1;i<=NF;i++){split($i,a,"=");if(a[1]=="orbits")o+=a[2]}; c++} END{printf "k=%d n=%d N=%d parts=%d/%d orbits=%d wall=%ds\n",k,n,N,c,P,o,s}' >> results.txt
