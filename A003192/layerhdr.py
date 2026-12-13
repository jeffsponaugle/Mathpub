#!/usr/bin/env python3
"""Print the headers of the layer files (-cache) in a directory: width, kind,
depth, number of patterns and the order-independent checksum of the contents.
Two runs have produced the same layer exactly when number and checksum agree,
so this is how layers computed on different machines are compared (cmpcache.py
does the same for two directories on one machine).

usage: layerhdr.py DIR [DIR ...]
"""
import glob, os, struct, sys

for d in sys.argv[1:]:
    for fn in sorted(glob.glob(os.path.join(d, "*_F*.bin"))):
        magic, m, closed, sym, depth, n, check, _ = struct.unpack("<8s7Q", open(fn, "rb").read(64))
        if magic != b"UKLAYER1":
            print("%s: not a layer file" % fn)
            continue
        print("w%d %s %s F%d  n=%d  check=%016x" % (m, "closed" if closed else "open", "sym" if sym else "nosym", depth, n, check))
