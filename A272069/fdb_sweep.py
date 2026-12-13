"""Fetch FactorDB factorizations of 3^n+1 for candidate n and decide SOS status.
Usage: python3 -I fdb_sweep.py <workdir_with_cun3plus> <cache_dir> <n1> <n2> ...
"""
import json, os, sys, time, urllib.request, urllib.parse
from math import gcd
sys.path.insert(0, sys.argv[1])
from cun3plus import is_prp

cache = sys.argv[2]
ns = [int(x) for x in sys.argv[3:]]

def fetch(n):
    path = os.path.join(cache, '%d.json' % n)
    if os.path.exists(path):
        return json.load(open(path))
    url = 'http://factordb.com/api?query=' + urllib.parse.quote('3^%d+1' % n)
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0 (generic-client)'})
    for attempt in range(4):
        try:
            data = urllib.request.urlopen(req, timeout=60).read()
            d = json.loads(data)
            json.dump(d, open(path, 'w'))
            time.sleep(1.5)
            return d
        except Exception as e:
            print('retry', n, e, file=sys.stderr); time.sleep(10)
    raise RuntimeError('fetch failed for %d' % n)

def decide(n, d):
    N = 3**n + 1
    facs = [(int(f), int(e)) for f, e in d['factors']]
    prod = 1
    for f, e in facs: prod *= f**e
    assert prod == N, (n, 'product mismatch')
    comps, bad = [], []
    for f, e in facs:
        if f == 2: continue
        if is_prp(f):
            if f % 4 == 3 and e % 2 == 1: bad.append(f)
        else:
            comps.append((f, e))
    for i in range(len(comps)):
        for j in range(i + 1, len(comps)):
            assert gcd(comps[i][0], comps[j][0]) == 1
    if bad:
        b = min(bad)
        return 'NO', 'factor %s (p%d) = 3 mod 4' % (str(b) if b < 10**12 else str(b)[:8] + '...', len(str(b)))
    if not comps:
        big = max(f for f, e in facs)
        return 'YES', 'fully factored (largest factor p%d, %s)' % (len(str(big)), 'PRP' if len(str(big)) > 300 else 'prime/PRP')
    cp = 1
    for f, e in comps: cp = cp * pow(f, e, 4) % 4
    if cp == 3:
        return 'NO', 'composite part = 3 mod 4'
    return 'OPEN', 'unfactored ' + ', '.join('C%d' % len(str(f)) + ('^%d' % e if e > 1 else '') for f, e in comps) + \
        ' (known factors all OK; status %s)' % d.get('status')

for n in ns:
    d = fetch(n)
    v, info = decide(n, d)
    print('%5d %-4s %s' % (n, v, info), flush=True)
