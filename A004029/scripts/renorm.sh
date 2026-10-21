#!/bin/sh
# renorm.sh -- normalizer cross-check for 6-dimensional Z-classes.
#
# usage: CARAT_DIR=<project>/carat renorm.sh SRCDIR DSTDIR ZFILE...
#
# For each Z-class file SRCDIR/ZFILE (written by `enantio -k`), recompute the
# normalizer from scratch with CARAT's standalone Normalizer program -- a
# different code path from the q2z normalizers in the file -- writing the
# result to DSTDIR/ZFILE, and count again with zverify.  Used on the 969
# Z-classes that contribute enantiomorphic pairs in dimension 6: an incomplete
# normalizer could create spurious pairs, and the recount (identical) rules
# that out for them.
# Output: zverify lines on stdout; "NORMFAIL <file>" on stderr if Normalizer
# fails (that Z-class is skipped).
src=$1; dst=$2; shift 2
for f in "$@"; do
  "$CARAT_DIR/bin/Normalizer" "$src/$f" > "$dst/$f" 2>/dev/null || { echo "NORMFAIL $f" >&2; continue; }
  (cd "$dst" && "$CARAT_DIR/../zverify" "$f")
done
