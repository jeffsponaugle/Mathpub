#!/bin/sh
# Build on macOS with Homebrew primesieve, primecount and libomp (Apple clang).
cd "$(dirname "$0")"
OMP=${OMP:-/opt/homebrew/opt/libomp}
HB=${HB:-/opt/homebrew}
CF="-O3 -mcpu=native -Xpreprocessor -fopenmp -I$OMP/include -I$HB/include"
LF="-L$OMP/lib -L$HB/lib -lomp -lm"
{
clang $CF -o a400290 a400290.c $LF -lprimesieve
clang $CF -o ref ref.c $LF -lprimesieve
clang $CF -o ref_stream ref_stream.c $LF -lprimesieve
clang $CF -o verify verify.c $LF -lprimecount
} 2>&1 | grep -v "built for newer"
exit 0
