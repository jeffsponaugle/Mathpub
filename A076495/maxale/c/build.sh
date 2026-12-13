#!/bin/bash
# Build sle (C version of Max Alekseyev's search, see sle.c).  Needs GMP and PARI (headers + library).
#   ./build.sh            macOS laptop with Homebrew gmp and pari (dynamic):          ./sle
#   ./build.sh mac ENV    portable macOS binary: PARI from a conda env ENV (libpari.a + include/pari),
#                         GMP from Homebrew's libgmp.a; links only libSystem:          ./sle-mac
#   ./build.sh linux ENV  Linux (the Sparks): PARI and GMP from the conda env ENV:   ./sle-linux
set -e
cd "$(dirname "$0")"
case "${1:-brew}" in
  brew)
    clang -O2 -Wall -I/opt/homebrew/include -o sle sle.c -L/opt/homebrew/lib -lpari -lgmp -lpthread ;;
  mac)
    ENV=$2; INC=$(mktemp -d); cp -r "$ENV/include/pari" "$INC/"; cp /opt/homebrew/include/gmp.h "$INC/"
    clang -O2 -Wall -Wno-gnu-statement-expression -mmacosx-version-min=27.0 -I"$INC" -o sle-mac sle.c "$ENV/lib/libpari.a" \
      /opt/homebrew/opt/gmp/lib/libgmp.a -lpthread 2>&1 | grep -v "object file" || true
    rm -rf "$INC" ;;
  linux)
    ENV=$2
    gcc -O2 -Wall -I"$ENV/include" -o sle-linux sle.c "$ENV/lib/libpari.a" -L"$ENV/lib" -lgmp -lpthread -lm \
      -Wl,-rpath,"$ENV/lib" ;;
  *) echo "usage: build.sh [brew | mac ENV | linux ENV]"; exit 1 ;;
esac
