import struct, sys, glob, os
# compare the layer files of two cache directories: number of patterns and order-independent checksum
a, b = sys.argv[1], sys.argv[2]
bad = 0
for fa in sorted(glob.glob(os.path.join(a, "*.bin"))):
    fb = os.path.join(b, os.path.basename(fa))
    if not os.path.exists(fb):
        print("missing", fb); bad += 1; continue
    ha = struct.unpack("<8s7Q", open(fa, "rb").read(64)); hb = struct.unpack("<8s7Q", open(fb, "rb").read(64))
    same = ha[5] == hb[5] and ha[6] == hb[6]
    bad += not same
    print("%-28s n=%-12d %s" % (os.path.basename(fa), ha[5], "identical" if same else "DIFFERENT (n=%d)" % hb[5]))
sys.exit(1 if bad else 0)
