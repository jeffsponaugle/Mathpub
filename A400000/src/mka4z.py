#!/usr/bin/env python3
"""mka4z.py -- build the single-file A4Z archive of A400000 from the production chunks.

usage: mka4z.py --seq DIR --progress progress.log --n N --out FILE.a4z
                (--ckpt CHECKPOINT_AT_N | --stats STATS_FILE) [--note TEXT]

  --seq       directory with seq_<first n>.u8.zst chunks (2^31 terms each, zstd frames)
  --progress  the generator's progress.log: hash= and sum= at every chunk end (multiples of 2^31, and N)
  --ckpt      the generator's checkpoint at N (its height counts and first indices give the heights table)
  --stats     or a statistics file from A400000_1T -S (for test archives)
The chunk bytes are copied unchanged.  Prints the SHA-256 of the archive.  Layout: see A400000_view.c.
"""
import argparse, hashlib, os, re, struct, sys, time

C = 1 << 31
ap = argparse.ArgumentParser()
ap.add_argument('--seq', required=True); ap.add_argument('--progress', required=True)
ap.add_argument('--n', required=True, type=lambda s: int(float(s)) if 'e' in s else int(s))
ap.add_argument('--out', required=True); ap.add_argument('--ckpt'); ap.add_argument('--stats')
ap.add_argument('--note', default='')
a = ap.parse_args()
N = a.n
nch = (N + C - 1) // C

# ---- chunks: one file per 2^31 terms, contiguous from n = 1
files = {}
for f in os.listdir(a.seq):
    m = re.fullmatch(r'seq_(\d{15})\.u8\.zst', f)
    if m: files[int(m.group(1))] = os.path.join(a.seq, f)
chunks = []
for k in range(nch):
    first = k * C + 1
    if first not in files: sys.exit(f'missing chunk starting at {first}')
    chunks.append((first, min(C, N - first + 1), files[first], os.path.getsize(files[first])))

# ---- running hash and sum at every chunk end, from the progress log
need = {f + t - 1 for f, t, _, _ in chunks}
at = {}
pat = re.compile(r' n=(\d+) .*?hash=([0-9a-f]{16}) sum=(\d+) max=(\d+)')
for line in open(a.progress):
    m = pat.search(line)
    if m and int(m.group(1)) in need:
        v = (int(m.group(2), 16), int(m.group(3)), int(m.group(4)))
        n = int(m.group(1))
        if n in at and at[n] != v: sys.exit(f'progress log disagrees with itself at n = {n}')
        at[n] = v
missing = sorted(need - set(at))
if missing: sys.exit(f'progress log has no line for chunk ends {missing[:5]} ...')

# ---- heights table: (height, first index, count) for every height that occurs
heights = []
if a.ckpt:
    with open(a.ckpt, 'rb') as f:
        magic, hmax, nextn, h, s, mx, nslow = struct.unpack('<QQQQQQQ', f.read(56))
        if nextn != N + 1: sys.exit(f'checkpoint is at n = {nextn - 1}, not N')
        if (h, s) != at[N][:2]: sys.exit('checkpoint hash/sum differ from the progress log')
        cnt = struct.unpack(f'<{hmax + 1}q', f.read(8 * (hmax + 1)))
        fst = struct.unpack(f'<{hmax + 1}q', f.read(8 * (hmax + 1)))
    heights = [(v, fst[v], cnt[v]) for v in range(hmax + 1) if cnt[v]]
else:
    for line in open(a.stats):
        p = line.split()
        if p and p[0] == 'height': heights.append((int(p[1]), int(p[2]), int(p[3])))
        if p and p[0] == 'terms' and int(p[1]) != N: sys.exit('stats file is for a different N')
if sum(c for _, _, c in heights) != N: sys.exit('height counts do not add up to N')
if sum(v * c for v, _, c in heights) != at[N][1]: sys.exit('height counts disagree with the sum')
# records: in order of first appearance, each height taller than everything before it
records, top = [], -1
for v, f0, _ in sorted(heights, key=lambda x: x[1]):
    if v > top: records.append((v, f0)); top = v
if top != at[N][2]: sys.exit('largest height disagrees with the progress log')

# ---- layout
HDR = 4096
index_off = HDR + 256
heights_off = index_off + 48 * nch
records_off = heights_off + 24 * len(heights)
data_off = (records_off + 16 * len(records) + 4095) // 4096 * 4096
data_bytes = sum(sz for _, _, _, sz in chunks)
maxh, maxi = records[-1]
now = int(time.time())

text = f"""A400000 SEQUENCE ARCHIVE (A4Z format, version 1)

OEIS A400000, the city-building sequence: a(n) is the least h such that a building of height h at
position n sees exactly h of the earlier buildings (collinear rooftops count as visible).

This file holds a(1), ..., a({N}): {nch} chunks of up to 2^31 consecutive terms, {data_bytes} bytes of
compressed data in all.  sum = {at[N][1]}, FNV-1a hash = {at[N][0]:016x}, max = {maxh} = a({maxi}).

Read it with A400000_view (source A400000_view.c, published with this file), for example
    A400000_view {os.path.basename(a.out)} 1 100
    A400000_view {os.path.basename(a.out)} 1e13 +20 -f c
The viewer also works on a URL of this file, downloading only the parts it needs.

Layout (all integers little-endian):
  bytes 0..4095        this text
  bytes 4096..4351     header: "A4ZHDR01", then version, N, terms per chunk, number of chunks, index
                       offset, index entry size, heights offset, number of heights, records offset,
                       number of records, data offset, data size, sum, hash, max, index of max, time
  index                48 bytes per chunk: data offset, compressed size, first n, number of terms, and the
                       FNV-1a hash and the sum of a(1..last n of the chunk)
  heights table        24 bytes per height that occurs: height, first index, number of occurrences
  records table        16 bytes per record: height, index
  data                 the chunks, one zstd frame each (window 2^30 bytes).  A chunk stores one byte per
                       term; a term >= 255 is stored as 255 + 2 bytes, or as 255 FF FF + 4 bytes.
The hash: h = 0xcbf29ce484222325; h = (h XOR a(n)) * 0x100000001b3 mod 2^64 for n = 1, 2, ...
{a.note}
"""
pre = text.encode('ascii')
if len(pre) > HDR - 1: sys.exit(f'preamble too long ({len(pre)} bytes)')
pre = pre + b' ' * (HDR - 1 - len(pre)) + b'\n'

hdr = b'A4ZHDR01' + struct.pack('<17Q', 1, N, C, nch, index_off, 48, heights_off, len(heights), records_off,
                                len(records), data_off, data_bytes, at[N][1], at[N][0], maxh, maxi, now)
hdr += b'\0' * (256 - len(hdr))
idx, off = bytearray(), data_off
for first, nt, _, sz in chunks:
    h, s, _ = at[first + nt - 1]
    idx += struct.pack('<6Q', off, sz, first, nt, h, s)
    off += sz
tables = b''.join(struct.pack('<3Q', *t) for t in heights) + b''.join(struct.pack('<2Q', *r) for r in records)

sha = hashlib.sha256()
tmp = a.out + '.tmp'
with open(tmp, 'wb') as o:
    def put(b):
        sha.update(b); o.write(b)
    put(pre); put(hdr); put(bytes(idx)); put(tables)
    put(b'\0' * (data_off - (records_off + 16 * len(records))))
    for k, (first, nt, path, sz) in enumerate(chunks):
        with open(path, 'rb') as f: b = f.read()
        if len(b) != sz: sys.exit(f'{path} changed size while copying')
        put(b)
        if k % 4096 == 4095: print(f'  {k + 1} chunks written', file=sys.stderr)
os.replace(tmp, a.out)
total = data_off + data_bytes
print(f'{a.out}: {total} bytes, {nch} chunks, {len(heights)} heights, {len(records)} records')
print(f'sha256 {sha.hexdigest()}')
