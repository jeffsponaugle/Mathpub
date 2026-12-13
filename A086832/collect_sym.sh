#!/bin/bash
# merge the up-to-symmetry results from all machines into symmetry_counts.txt and b_symmetry.txt
cd "$(dirname "$0")"
mkdir -p remote
scp -o BatchMode=yes -q jeffsponauglejbs@10.1.10.6:a086832/symmetry_counts.txt remote/sym_studio.txt
scp -o BatchMode=yes -q jbs@math2.local:a086832/symmetry_counts.txt remote/sym_math2.txt
scp -o BatchMode=yes -q jbs@math3.local:a086832/symmetry_counts.txt remote/sym_math3.txt
scp -o BatchMode=yes -q jbs@10.1.30.2:a086832/symmetry_counts.txt remote/sym_math1.txt
cat symmetry_counts.txt remote/sym_*.txt 2>/dev/null | sort -n -k1,1 -u > symmetry_counts.merged && mv symmetry_counts.merged symmetry_counts.txt
awk '{print $1, $2}' symmetry_counts.txt > b_symmetry.txt
n=0; while read k rest; do [ "$k" -eq $((n + 1)) ] && n=$k || break; done < b_symmetry.txt
sed -i '' "s/for n = 1..[0-9A-Z]*<\/a>/for n = 1..$n<\/a>/" new_sequence_draft.txt
echo "b_symmetry.txt: n = 1..$n"
