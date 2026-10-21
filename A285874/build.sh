#!/bin/bash
# Builds perft and naive for this machine, stamping perft with the source hash, compiler
# and architecture (printed at the top of every run log).
#
# Usage:   ./build.sh                  (or CXX=g++ CC=gcc ./build.sh to pick compilers)
# Inputs:  perft.cpp and naive.c in this directory. CXX and CC default to clang++/clang if
#          installed, else g++/gcc.
# Output:  ./perft and ./naive, then "built: <id>". The id is the first 12 hex digits of
#          perft.cpp's SHA-1, the compiler's name and version, and the CPU architecture.
# Flags:   -O3, -mcpu=native on ARM and -march=native elsewhere, so a binary is tuned to the
#          machine that built it and may not run on an older CPU. Build on each machine.
# Failure modes: exits 1 if either compile fails. The id covers perft.cpp only, not
#          naive.c or the flags, and any edit changes it, comments included.
cd "$(dirname "$0")" || exit 1
if [ "$(uname -m)" = arm64 ] || [ "$(uname -m)" = aarch64 ]; then ARCH=-mcpu=native; else ARCH=-march=native; fi
CXX=${CXX:-$(command -v clang++ || command -v g++)}
CC=${CC:-$(command -v clang || command -v gcc)}
SRC=$( (shasum perft.cpp 2>/dev/null || sha1sum perft.cpp) | cut -c1-12)
ID="$SRC $(basename "$CXX") $("$CXX" -dumpversion) $(uname -m)"
"$CXX" -O3 -std=c++20 $ARCH -pthread -Wall -Wextra -DBUILD_ID="\"$ID\"" -o perft perft.cpp || exit 1
"$CC" -O3 $ARCH -pthread -Wall -o naive naive.c || exit 1
echo "built: $ID"
