#!/bin/bash
# recv_chunk.sh DIR NAME -- runs on mathb, fed by ship.sh over ssh.
# Stores stdin as DIR/NAME.zst (zstd -19 --long=30), tests the archive, keeps the SHA-256 of
# the raw data in DIR/NAME.sha256 and prints it so the sender can compare.
set -o pipefail
d=$1; b=$2
rm -f "$d/$b.sha256.tmp"
tee >(sha256sum | cut -d' ' -f1 > "$d/$b.sha256.tmp") | zstd -q -T16 -19 --long=30 -f -o "$d/$b.zst.tmp" || exit 1
for k in $(seq 1 600); do [ -s "$d/$b.sha256.tmp" ] && break; sleep 0.1; done
zstd -q -t --long=30 "$d/$b.zst.tmp" || exit 1
mv "$d/$b.zst.tmp" "$d/$b.zst" && mv "$d/$b.sha256.tmp" "$d/$b.sha256" && cat "$d/$b.sha256"
