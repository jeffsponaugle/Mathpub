#!/bin/bash
# recv2.sh DIR NAME -- runs on mathb, fed by ship.sh over ssh with a gzip stream of one chunk.
# gzip -dc checks the stream's CRC; the raw data are stored as DIR/NAME.zst (zstd -12 --long=30),
# the archive is tested, and the MD5 of the raw data is kept in DIR/NAME.md5 and printed.
set -o pipefail
d=$1; b=$2
rm -f "$d/$b.md5.tmp"
gzip -dc | tee >(md5sum | cut -d' ' -f1 > "$d/$b.md5.tmp") | zstd -q -T6 -12 --long=30 -f -o "$d/$b.zst.tmp" || exit 1
for k in $(seq 1 600); do [ -s "$d/$b.md5.tmp" ] && break; sleep 0.1; done
zstd -q -t --long=30 "$d/$b.zst.tmp" || exit 1
mv "$d/$b.zst.tmp" "$d/$b.zst" && mv "$d/$b.md5.tmp" "$d/$b.md5" && cat "$d/$b.md5"
