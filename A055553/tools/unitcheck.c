// unitcheck.c -- completeness check of a (partial or finished) distributed run against a known list.
//
// Input: a COMPLETE list of the Carmichael numbers below a smaller bound 10^e (the result blocks of an
// earlier validated run), and the unit file, block list and result directory of the current run.
//
// For every number of the list this program works out, from the definition of the units alone, which
// unit of the current run has to find it.  If the block of that unit is finished, the number must be in
// that block's result file.  Conversely every number below 10^e in a finished block must be on the list.
// So a systematic loss shows up as soon as a few blocks are done, not only in the final count.
//
// This program shares no code with the search engine (own factoring, own unit lookup).
//
// usage: unitcheck -units units.bin -blocks blocks.json -results DIR -e 21 [-t N] ref_block.bin ...
//        unitcheck -units units.bin -blocks blocks.json -results DIR -e 24 [-t N] -reftxt table.txt
//
// The reference list is either a set of result blocks of an earlier run (the numbers are factored here)
// or a text table with one line "n p1 p2 ... pk" per number, sorted by n (the format of the published
// table of Shallue and Webster); the factorisations of a text table are checked, not trusted.
// -dumptxt FILE writes a block reference in that text format.
//
// Units (see carm.c):  B = 10^bexp, BMAX = B-1, A(P) = floor(BMAX/P), primes[0] = 2, primes[1] = 3, ...
//   type 0: roots p1 = primes[i], ia <= i < ib (p1 >= X0)
//   type 1: tiny node T (T < X0): numbers T*r (r prime) and T*q*r with q > cbrt A(T)
//   type 2: tiny node T: numbers whose next prime q = primes[i], ia <= i < ib, has q <= cbrt A(T) and T*q >= X0
//   type 3: both
// A number T*q*... whose next prime q <= cbrt A(T) gives T*q < X0 belongs to the tiny node T*q instead.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <ctype.h>
#include <pthread.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/mman.h>
#include <sys/stat.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef uint32_t u32;
typedef uint8_t u8;

typedef struct { u8 type, k; uint16_t pad; u32 pr[6]; u32 ia, ib; float cost; } unit_t;
typedef struct { char magic[8]; u32 bexp, pad; double x0; u64 nunits; } unit_hdr_t;

static void die(const char *m) { fprintf(stderr, "unitcheck: %s\n", m); exit(2); }
static void pr128(FILE *f, u128 x) { char b[48]; int i = 47; b[i] = 0; if (!x) b[--i] = '0'; while (x) { b[--i] = '0' + (int)(x % 10); x /= 10; } fputs(b + i, f); }

// ---- arithmetic (as in tally.c)
static inline u64 mulmod64(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod64(u64 b, u64 e, u64 m) { u64 r = 1; b %= m; while (e) { if (e & 1) r = mulmod64(r, b, m); b = mulmod64(b, b, m); e >>= 1; } return r; }
static int isprime64(u64 n) {
    if (n < 2) return 0;
    static const u64 bs[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) { if (n == bs[i]) return 1; if (n % bs[i] == 0) return 0; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    int nb = n < 3474749660383ull ? 6 : 12; // the bases 2..13 are a proof below 3474749660383
    for (int i = 0; i < nb; i++) {
        u64 x = powmod64(bs[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int c = 1;
        for (int j = 1; j < s; j++) { x = mulmod64(x, x, n); if (x == n - 1) { c = 0; break; } }
        if (c) return 0;
    }
    return 1;
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static u64 rho64(u64 n) {
    for (u64 c = 1;; c++) {
        u64 x = 2, y = 2, d = 1; int cyc = 0;
        while (d == 1 && !cyc) {
            u64 prod = 1;
            for (int i = 0; i < 64; i++) { x = (mulmod64(x, x, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; u64 df = x > y ? x - y : y - x; if (!df) { cyc = 1; break; } prod = mulmod64(prod, df, n); }
            d = gcd64(prod, n);
        }
        if (d != n && d != 1) return d;
        if (d == 1) continue;
        x = 2; y = 2; d = 1;
        while (d == 1) { x = (mulmod64(x, x, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; y = (mulmod64(y, y, n) + c) % n; d = gcd64(x > y ? x - y : y - x, n); }
        if (d != n) return d;
    }
}
static u128 mulmod128(u128 a, u128 b, u128 m) { // m < 2^100
    a %= m; b %= m;
    u128 r = 0;
    for (int sh = 84; sh >= 0; sh -= 28) { r = (r << 28) % m; u64 dg = (u64)(b >> sh) & 0xFFFFFFF; r = (r + a * dg % m) % m; }
    return r;
}
static u128 powmod128(u128 b, u128 e, u128 m) { u128 r = 1; b %= m; while (e) { if (e & 1) r = mulmod128(r, b, m); b = mulmod128(b, b, m); e >>= 1; } return r; }
static int isprime128(u128 n) {
    if (!(n >> 64)) return isprime64((u64)n);
    static const u64 bs[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41};
    for (int i = 0; i < 13; i++) if (n % bs[i] == 0) return 0;
    u128 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 13; i++) {
        u128 x = powmod128(bs[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int c = 1;
        for (int j = 1; j < s; j++) { x = mulmod128(x, x, n); if (x == n - 1) { c = 0; break; } }
        if (c) return 0;
    }
    return 1;
}
static u128 gcd128(u128 a, u128 b) { while (b) { u128 t = a % b; a = b; b = t; } return a; }
static u128 rho128(u128 n) {
    for (u64 c = 1;; c++) {
        u128 x = 2, y = 2, d = 1; int cyc = 0;
        while (d == 1 && !cyc) {
            u128 prod = 1;
            for (int i = 0; i < 32; i++) { x = (mulmod128(x, x, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; u128 df = x > y ? x - y : y - x; if (!df) { cyc = 1; break; } prod = mulmod128(prod, df, n); }
            d = gcd128(prod, n);
        }
        if (d != n && d != 1) return d;
        if (d == 1) continue;
        x = 2; y = 2; d = 1;
        while (d == 1) { x = (mulmod128(x, x, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; y = (mulmod128(y, y, n) + c) % n; d = gcd128(x > y ? x - y : y - x, n); }
        if (d != n) return d;
    }
}
static u64 icbrt128(u128 x) {
    u64 r = (u64)cbrtl((long double)x);
    while ((u128)r * r * r > x) r--;
    while ((u128)(r + 1) * (r + 1) * (r + 1) <= x) r++;
    return r;
}

// ---- prime table: primes[0] = 2, primes[1] = 3, ... up to PLIM
static u32 *primes; static size_t nprimes; static u64 PLIM;
static void sieve(u64 lim) {
    PLIM = lim;
    size_t half = (size_t)(lim / 2 + 1);
    u8 *c = calloc(half, 1); if (!c) die("oom");
    for (u64 i = 3; i * i <= lim; i += 2) if (!c[i / 2]) for (u64 j = i * i; j <= lim; j += 2 * i) c[j / 2] = 1;
    size_t cnt = 1; for (u64 i = 3; i <= lim; i += 2) if (!c[i / 2]) cnt++;
    primes = malloc(cnt * sizeof(u32)); if (!primes) die("oom");
    primes[0] = 2; nprimes = 1;
    for (u64 i = 3; i <= lim; i += 2) if (!c[i / 2]) primes[nprimes++] = (u32)i;
    free(c);
}
// number of primes <= x (x <= PLIM)  ==  index of the first prime > x
static size_t pidx_gt(u64 x) { size_t lo = 0, hi = nprimes; while (lo < hi) { size_t m = (lo + hi) / 2; if (primes[m] <= x) lo = m + 1; else hi = m; } return lo; }
// index of the prime q, or -1 if q is beyond the table
static long pindex(u64 q) { if (q > PLIM) return -1; size_t i = pidx_gt(q); if (!i || primes[i - 1] != q) die("pindex: not a prime"); return (long)i - 1; }

// complete factorisation, ascending; returns the number of prime factors if n is a Carmichael number, else 0
static int carmichael_factors(u128 n, u64 *out) {
    if (!(n & 1) || n < 561) return 0;
    u128 f[128]; int nf = 0; u128 x = n;
    for (size_t i = 0; i < nprimes && primes[i] < 65536 && x > 1; i++) {
        u32 p = primes[i];
        if ((u128)p * p > x) break;
        if (x % p == 0) { x /= p; if (x % p == 0) return 0; f[nf++] = p; }
    }
    u128 st[64]; int sp = 0; if (x > 1) st[sp++] = x;
    while (sp) {
        u128 m = st[--sp];
        if (m == 1) continue;
        if (m < (u128)65537 * 65537 || isprime128(m)) { f[nf++] = m; continue; }
        u128 d = (m >> 64) ? rho128(m) : (u128)rho64((u64)m);
        st[sp++] = d; st[sp++] = m / d;
    }
    if (nf < 3 || nf > 30) return 0;
    for (int i = 0; i < nf; i++) for (int j = i + 1; j < nf; j++) if (f[j] < f[i]) { u128 t = f[i]; f[i] = f[j]; f[j] = t; }
    for (int i = 0; i < nf; i++) {
        if (i && f[i] == f[i - 1]) return 0;
        if ((n - 1) % (f[i] - 1) != 0) return 0;
        if (f[i] >> 64) return 0;
        out[i] = (u64)f[i];
    }
    return nf;
}

// ---- units
static unit_t *units; static u64 nunits; static u128 BMAX; static double X0; static int BEXP;
typedef struct { u32 key[7]; u32 ia, ib, id; u32 type; } tent_t;
static tent_t *tiny; static size_t ntiny;
typedef struct { u32 ia, ib, id; } rent_t;
static rent_t *roots; static size_t nrootu;
static int cmp_key(const u32 *a, const u32 *b) { for (int i = 0; i < 7; i++) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1; return 0; }
static int cmp_tent(const void *a, const void *b) { const tent_t *x = a, *y = b; int c = cmp_key(x->key, y->key); if (c) return c; return x->ia < y->ia ? -1 : x->ia > y->ia; }
static int cmp_rent(const void *a, const void *b) { const rent_t *x = a, *y = b; return x->ia < y->ia ? -1 : x->ia > y->ia; }
static size_t tiny_lower(const u32 *key) { size_t lo = 0, hi = ntiny; while (lo < hi) { size_t m = (lo + hi) / 2; if (cmp_key(tiny[m].key, key) < 0) lo = m + 1; else hi = m; } return lo; }
static void make_key(u32 *key, const u64 *p, int k) { memset(key, 0, 7 * sizeof(u32)); key[0] = (u32)k; for (int i = 0; i < k; i++) key[1 + i] = (u32)p[i]; }
// return codes below zero: -1 no unit covers the number (hole), -2 more than one unit does, -4 inconsistent walk
static long self_lookup(const u64 *p, int k) {
    if (k > 6) return -1;
    u32 key[7]; make_key(key, p, k); long r = -1;
    for (size_t i = tiny_lower(key); i < ntiny && !cmp_key(tiny[i].key, key); i++) if (tiny[i].type & 1) { if (r >= 0) return -2; r = tiny[i].id; }
    return r;
}
static long child_lookup(const u64 *p, int k, long qi) {
    if (k > 6 || qi < 0) return -1;
    u32 key[7]; make_key(key, p, k); long r = -1;
    for (size_t i = tiny_lower(key); i < ntiny && !cmp_key(tiny[i].key, key); i++) if ((tiny[i].type & 2) && tiny[i].ia <= (u64)qi && (u64)qi < tiny[i].ib) { if (r >= 0) return -2; r = tiny[i].id; }
    return r;
}
static long root_lookup(long qi) {
    if (qi < 0) return -1;
    size_t lo = 0, hi = nrootu;
    while (lo < hi) { size_t m = (lo + hi) / 2; if (roots[m].ia <= (u64)qi) lo = m + 1; else hi = m; }
    if (!lo) return -1;
    return (u64)qi < roots[lo - 1].ib ? (long)roots[lo - 1].id : -1;
}
// the unit that has to find n = p[0] * ... * p[d-1]
static long find_unit(const u64 *p, int d) {
    if ((double)p[0] >= X0) return root_lookup(pindex(p[0]));
    u128 P = p[0]; int k = 1;
    for (;;) {
        int m = d - k;
        u64 cbA = icbrt128(BMAX / P);
        if (m == 1 || (m == 2 && p[k] > cbA)) return self_lookup(p, k);
        u64 q = p[k];
        if (q > cbA) return -4;
        if ((double)P * (double)q < X0) { P *= q; k++; continue; }
        return child_lookup(p, k, pindex(q));
    }
}

static void load_units(const char *fn) {
    FILE *f = fopen(fn, "rb"); if (!f) die("cannot read the unit file");
    unit_hdr_t h; if (fread(&h, sizeof h, 1, f) != 1 || memcmp(h.magic, "CARMUNIT", 8)) die("bad unit file");
    nunits = h.nunits; BEXP = (int)h.bexp; X0 = h.x0;
    units = malloc(nunits * sizeof(unit_t)); if (!units || fread(units, sizeof(unit_t), nunits, f) != nunits) die("short unit file");
    fclose(f);
    u128 B = 1; for (int i = 0; i < BEXP; i++) B *= 10;
    BMAX = B - 1;
}
// structural checks of the unit list that need no reference numbers; returns the number of problems
static size_t index_units(void) {
    size_t problems = 0;
    tiny = malloc((nunits + 1) * sizeof(tent_t)); roots = malloc((nunits + 1) * sizeof(rent_t));
    for (u64 u = 0; u < nunits; u++) {
        const unit_t *x = &units[u];
        if (x->type == 0) { roots[nrootu].ia = x->ia; roots[nrootu].ib = x->ib; roots[nrootu].id = (u32)u; nrootu++; continue; }
        if (x->type > 3 || x->k < 1 || x->k > 6) die("unit with bad type or prefix length");
        tent_t *t = &tiny[ntiny++]; memset(t, 0, sizeof *t);
        t->key[0] = x->k; for (int i = 0; i < x->k; i++) t->key[1 + i] = x->pr[i];
        t->ia = x->ia; t->ib = x->ib; t->id = (u32)u; t->type = x->type;
    }
    qsort(tiny, ntiny, sizeof(tent_t), cmp_tent); qsort(roots, nrootu, sizeof(rent_t), cmp_rent);
    // roots: one contiguous run from the first prime >= X0 up to cbrt(BMAX)
    size_t first = 1; while (first < nprimes && (double)primes[first] < X0) first++;
    size_t nroot = pidx_gt(icbrt128(BMAX));
    size_t at = first;
    for (size_t i = 0; i < nrootu; i++) { if (roots[i].ia != at || roots[i].ib <= roots[i].ia) { problems++; fprintf(stderr, "root units are not contiguous at prime index %zu\n", at); } at = roots[i].ib; }
    if (at != nroot && !(nrootu == 0 && first >= nroot)) { problems++; fprintf(stderr, "root units end at prime index %zu, expected %zu\n", at, nroot); }
    // tiny nodes: exactly one self unit; child ranges contiguous from the first non-tiny child to pi(cbrt A)
    for (size_t i = 0; i < ntiny;) {
        size_t j = i; while (j < ntiny && !cmp_key(tiny[j].key, tiny[i].key)) j++;
        int k = (int)tiny[i].key[0]; u128 P = 1; for (int c = 0; c < k; c++) P *= tiny[i].key[1 + c];
        u32 pk = tiny[i].key[k];
        int bad = 0, selfs = 0;
        if (!((double)P < X0)) bad = 1;
        for (int c = 1; c < k; c++) if (tiny[i].key[1 + c] <= tiny[i].key[c]) bad = 1;
        size_t i0 = pidx_gt(pk), ic = pidx_gt(icbrt128(BMAX / P)); if (ic < i0) ic = i0;
        size_t s = i0; while (s < ic && (double)P * (double)primes[s] < X0) s++;
        size_t pos = s;
        for (size_t c = i; c < j; c++) {
            if (tiny[c].type & 1) selfs++;
            if (tiny[c].type & 2) { if (tiny[c].ia != pos || tiny[c].ib <= tiny[c].ia) bad = 1; pos = tiny[c].ib; }
        }
        if (selfs != 1 || pos != ic) bad = 1;
        if (bad) { problems++; if (problems < 10) { fprintf(stderr, "inconsistent units for the tiny node"); for (int c = 0; c < k; c++) fprintf(stderr, " %u", tiny[i].key[1 + c]); fprintf(stderr, " (self units %d, child ranges end at %zu, expected %zu..%zu)\n", selfs, pos, s, ic); } }
        i = j;
    }
    return problems;
}

static u32 *block_of; static u32 nblocks;
static void load_blocks(const char *fn) {
    FILE *f = fopen(fn, "rb"); if (!f) die("cannot read the block list");
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    char *buf = malloc((size_t)sz + 1); if (!buf || fread(buf, 1, (size_t)sz, f) != (size_t)sz) die("cannot read the block list");
    buf[sz] = 0; fclose(f);
    block_of = malloc(nunits * sizeof(u32)); memset(block_of, 0xFF, nunits * sizeof(u32));
    int depth = 0; u32 b = 0;
    for (char *p = buf; *p;) {
        if (*p == '[') { depth++; p++; }
        else if (*p == ']') { if (depth == 2) b++; depth--; p++; }
        else if (isdigit((unsigned char)*p)) {
            u64 v = strtoull(p, &p, 10);
            if (depth != 2 || v >= nunits) die("block list does not fit the unit file");
            if (block_of[v] != 0xFFFFFFFFu) die("a unit occurs in two blocks");
            block_of[v] = b;
        } else p++;
    }
    nblocks = b; free(buf);
    for (u64 u = 0; u < nunits; u++) if (block_of[u] == 0xFFFFFFFFu) die("a unit is in no block");
}

// ---- result blocks
typedef struct { u128 n; u32 block; } prec_t;
static prec_t *prod; static size_t nprod, capprod;
static u128 *ref; static size_t nref, capref;
static u128 REFB;
static int cmp_prec(const void *a, const void *b) { u128 x = ((const prec_t *)a)->n, y = ((const prec_t *)b)->n; return x < y ? -1 : x > y; }
static int cmp_u128(const void *a, const void *b) { u128 x = *(const u128 *)a, y = *(const u128 *)b; return x < y ? -1 : x > y; }
// returns 0 if the file does not exist; records below REFB go to prod (block >= 0) or to ref (block < 0)
static int load_res(const char *fn, long block, u64 *total, int need_bexp) {
    FILE *f = fopen(fn, "rb"); if (!f) return 0;
    char mg[8]; u32 hdr[2]; u64 nf;
    if (fread(mg, 8, 1, f) != 1 || memcmp(mg, "CARMRES1", 8) || fread(hdr, 4, 2, f) != 2) { fprintf(stderr, "bad block %s\n", fn); exit(2); }
    if (need_bexp && (int)hdr[0] != need_bexp) { fprintf(stderr, "%s was made for 10^%u\n", fn, hdr[0]); exit(2); }
    if (block >= 0) { // the unit ids recorded in the file must be exactly the units of this block
        for (u32 i = 0; i < hdr[1]; i++) { u32 id; if (fread(&id, 4, 1, f) != 1 || id >= nunits || block_of[id] != (u32)block) { fprintf(stderr, "%s: unit list does not match block %ld\n", fn, block); exit(2); } }
    } else fseek(f, (long)hdr[1] * 4, SEEK_CUR);
    if (fread(&nf, 8, 1, f) != 1) { fprintf(stderr, "bad block %s\n", fn); exit(2); }
    u8 *buf = malloc((size_t)nf * 17 + 1); if (!buf || fread(buf, 17, (size_t)nf, f) != (size_t)nf) { fprintf(stderr, "short block %s\n", fn); exit(2); }
    fclose(f);
    for (u64 i = 0; i < nf; i++) {
        u64 lo, hi; memcpy(&lo, buf + 17 * i, 8); memcpy(&hi, buf + 17 * i + 8, 8);
        u128 n = ((u128)hi << 64) | lo;
        if (block < 0) {
            if (n >= REFB) continue;
            if (nref == capref) { capref = capref ? 2 * capref : 1 << 20; ref = realloc(ref, capref * sizeof(u128)); if (!ref) die("oom"); }
            ref[nref++] = n;
        } else if (n < REFB) {
            if (nprod == capprod) { capprod = capprod ? 2 * capprod : 1 << 20; prod = realloc(prod, capprod * sizeof(prec_t)); if (!prod) die("oom"); }
            prod[nprod].n = n; prod[nprod].block = (u32)block; nprod++;
        }
    }
    free(buf); *total += nf;
    return 1;
}

static int NT = 4;
static int32_t *unit_of; // per reference number: unit id, or -1 no unit, -2 several units, -3 not Carmichael, -4 inconsistent
static const u64 KNOWN[25] = {0, 0, 0, 1, 7, 16, 43, 105, 255, 646, 1547, 3605, 8241, 19279, 44706, 105212, 246683, 585355, 1401644,
                              3381806, 8220777, 20138200, 49679870, 123381982, 308279939}; // A055553

// ---- reference from result blocks: factor here
static void *fworker(void *arg) {
    size_t id = (size_t)arg;
    for (size_t i = id; i < nref; i += (size_t)NT) {
        u64 p[32]; int d = carmichael_factors(ref[i], p);
        unit_of[i] = d ? (int32_t)find_unit(p, d) : -3;
    }
    return NULL;
}
static void ref_from_blocks(char **files, int nfiles) {
    u64 tot = 0;
    for (int a = 0; a < nfiles; a++) if (!load_res(files[a], -1, &tot, 0)) { fprintf(stderr, "cannot open %s\n", files[a]); exit(2); }
    qsort(ref, nref, sizeof(u128), cmp_u128);
    size_t w = 0; for (size_t i = 0; i < nref; i++) if (!w || ref[i] != ref[w - 1]) ref[w++] = ref[i];
    if (w != nref) fprintf(stderr, "note: %zu duplicate entries in the reference list dropped\n", nref - w);
    nref = w;
    unit_of = malloc((nref + 1) * sizeof(int32_t)); if (!unit_of) die("oom");
    pthread_t th[256];
    for (size_t t = 0; t < (size_t)NT; t++) pthread_create(&th[t], NULL, fworker, (void *)t);
    for (size_t t = 0; t < (size_t)NT; t++) pthread_join(th[t], NULL);
}

// ---- reference from a text table "n p1 ... pk": the listed factorisation is checked (product, order,
// primality, Korselt) and then used
static int isprime_tab(u64 f) {
    if (f <= PLIM) { size_t i = pidx_gt(f); return i && primes[i - 1] == f; }
    return isprime64(f);
}
static int valid_carmichael(u128 n, const u64 *f, int k) {
    if (k < 3) return 0;
    u128 prod = 1;
    for (int i = 0; i < k; i++) {
        if (f[i] < 3 || (i && f[i] <= f[i - 1])) return 0;
        if (prod > n / f[i]) return 0;
        prod *= f[i];
        if ((n - 1) % (f[i] - 1) != 0) return 0;
    }
    if (prod != n) return 0;
    for (int i = 0; i < k; i++) if (!isprime_tab(f[i])) return 0;
    return 1;
}
typedef struct { const char *s, *e; u128 *n; int32_t *u; size_t cnt, cap; u64 lines; } tparse_t;
static void *tworker(void *arg) {
    tparse_t *t = arg; const char *p = t->s, *e = t->e;
    while (p < e) {
        while (p < e && (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n')) p++;
        if (p >= e) break;
        u128 n = 0; int nd = 0;
        while (p < e && *p >= '0' && *p <= '9') { n = n * 10 + (unsigned)(*p - '0'); p++; nd++; }
        u64 f[40]; int k = 0, ok = nd > 0 && nd <= 38;
        for (;;) {
            while (p < e && (*p == ' ' || *p == '\t' || *p == '\r')) p++;
            if (p >= e || *p == '\n') break;
            if (*p < '0' || *p > '9') { ok = 0; while (p < e && *p != '\n') p++; break; }
            u64 v = 0; int fd = 0;
            while (p < e && *p >= '0' && *p <= '9') { v = v * 10 + (u64)(*p - '0'); p++; fd++; }
            if (fd > 19) ok = 0;
            if (k < 40) f[k++] = v; else ok = 0;
        }
        t->lines++;
        if (ok && n >= REFB) continue;
        if (t->cnt == t->cap) { t->cap = t->cap ? 2 * t->cap : 1 << 16; t->n = realloc(t->n, t->cap * sizeof(u128)); t->u = realloc(t->u, t->cap * sizeof(int32_t)); if (!t->n || !t->u) die("oom"); }
        t->n[t->cnt] = n;
        t->u[t->cnt] = ok && valid_carmichael(n, f, k) ? (int32_t)find_unit(f, k) : -3;
        t->cnt++;
    }
    return NULL;
}
static void ref_from_text(const char *fn) {
    int fd = open(fn, O_RDONLY); if (fd < 0) die("cannot open the reference table");
    struct stat st; if (fstat(fd, &st) || st.st_size <= 0) die("cannot stat the reference table");
    size_t size = (size_t)st.st_size;
    const char *d = mmap(NULL, size, PROT_READ, MAP_PRIVATE, fd, 0); if (d == MAP_FAILED) die("cannot map the reference table");
    tparse_t tp[256]; memset(tp, 0, sizeof tp);
    size_t cut[257];
    for (int t = 0; t <= NT; t++) {
        size_t b = (size_t)((u128)size * (u64)t / (u64)NT);
        if (t == NT) b = size;
        else if (b) { b--; while (b < size && d[b] != '\n') b++; if (b < size) b++; } // start of the next line
        cut[t] = b;
    }
    pthread_t th[256];
    for (int t = 0; t < NT; t++) { tp[t].s = d + cut[t]; tp[t].e = d + cut[t + 1]; pthread_create(&th[t], NULL, tworker, &tp[t]); }
    u64 lines = 0;
    for (int t = 0; t < NT; t++) { pthread_join(th[t], NULL); nref += tp[t].cnt; lines += tp[t].lines; }
    ref = malloc((nref + 1) * sizeof(u128)); unit_of = malloc((nref + 1) * sizeof(int32_t)); if (!ref || !unit_of) die("oom");
    size_t at = 0;
    for (int t = 0; t < NT; t++) { memcpy(ref + at, tp[t].n, tp[t].cnt * sizeof(u128)); memcpy(unit_of + at, tp[t].u, tp[t].cnt * sizeof(int32_t)); at += tp[t].cnt; free(tp[t].n); free(tp[t].u); }
    for (size_t i = 1; i < nref; i++) if (ref[i] <= ref[i - 1]) die("the reference table is not strictly increasing");
    munmap((void *)d, size); close(fd);
    fprintf(stderr, "reference table: %llu lines read\n", (unsigned long long)lines);
}

static void describe(u128 n) {
    u64 p[32]; int d = carmichael_factors(n, p);
    fputs("    ", stderr); pr128(stderr, n); fputs(" =", stderr);
    for (int i = 0; i < d; i++) fprintf(stderr, " %llu", (unsigned long long)p[i]);
    if (d) { long u = find_unit(p, d); if (u >= 0) fprintf(stderr, "   [unit %ld, type %d, block %u]", u, units[u].type, block_of[u]); else fprintf(stderr, "   [no unit: code %ld]", u); }
    else fputs(" (not a Carmichael number)", stderr);
    fputc('\n', stderr);
}

int main(int argc, char **argv) {
    const char *ufile = NULL, *bfile = NULL, *rdir = NULL, *reftxt = NULL, *dumptxt = NULL; int eref = 0, a = 1;
    for (; a < argc; a++) {
        if (!strcmp(argv[a], "-units") && a + 1 < argc) ufile = argv[++a];
        else if (!strcmp(argv[a], "-blocks") && a + 1 < argc) bfile = argv[++a];
        else if (!strcmp(argv[a], "-results") && a + 1 < argc) rdir = argv[++a];
        else if (!strcmp(argv[a], "-reftxt") && a + 1 < argc) reftxt = argv[++a];
        else if (!strcmp(argv[a], "-dumptxt") && a + 1 < argc) dumptxt = argv[++a];
        else if (!strcmp(argv[a], "-e") && a + 1 < argc) eref = atoi(argv[++a]);
        else if (!strcmp(argv[a], "-t") && a + 1 < argc) NT = atoi(argv[++a]);
        else break;
    }
    if (!ufile || !bfile || !rdir || eref < 3 || eref > 30 || NT < 1 || NT > 256 || (reftxt ? a < argc : a >= argc)) {
        fprintf(stderr, "usage: unitcheck -units units.bin -blocks blocks.json -results DIR -e EREF [-t N] [-dumptxt out.txt] ref_block.bin ...\n"
                        "       unitcheck -units units.bin -blocks blocks.json -results DIR -e EREF [-t N] -reftxt table.txt\n");
        return 2;
    }
    REFB = 1; for (int i = 0; i < eref; i++) REFB *= 10;
    load_units(ufile);
    if (eref > BEXP) die("the reference bound exceeds the bound of the run");
    sieve(icbrt128(BMAX) + 1000);
    load_blocks(bfile);
    size_t problems = index_units();
    fprintf(stderr, "run: 10^%d, X0 = %.3f, %llu units (%zu root ranges, %zu tiny-node units) in %u blocks; unit list structure: %s\n", BEXP, X0, (unsigned long long)nunits, nrootu, ntiny, nblocks, problems ? "PROBLEMS" : "consistent");

    // reference list and the unit of each of its numbers
    if (reftxt) ref_from_text(reftxt); else ref_from_blocks(argv + a, argc - a);
    int count_ok = eref > 24 || nref == KNOWN[eref];
    fprintf(stderr, "reference: %zu numbers below 10^%d", nref, eref);
    if (eref <= 24) fprintf(stderr, " (published count %llu: %s)", (unsigned long long)KNOWN[eref], count_ok ? "agrees" : "DIFFERENT");
    fputc('\n', stderr);
    if (dumptxt) {
        FILE *f = fopen(dumptxt, "w"); if (!f) die("cannot write the text table");
        for (size_t i = 0; i < nref; i++) { u64 p[32]; int d = carmichael_factors(ref[i], p); pr128(f, ref[i]); for (int c = 0; c < d; c++) fprintf(f, " %llu", (unsigned long long)p[c]); fputc('\n', f); }
        fclose(f);
    }

    // finished blocks of the run
    u8 *finished = calloc(nblocks, 1); u32 nfin = 0; u64 ptot = 0;
    for (u32 b = 0; b < nblocks; b++) {
        char fn[4096]; snprintf(fn, sizeof fn, "%s/block_%06u.bin", rdir, b);
        if (load_res(fn, (long)b, &ptot, BEXP)) { finished[b] = 1; nfin++; }
    }
    qsort(prod, nprod, sizeof(prec_t), cmp_prec);
    size_t dups = 0; for (size_t i = 1; i < nprod; i++) if (prod[i].n == prod[i - 1].n) dups++;
    fprintf(stderr, "run: %u of %u blocks finished, %llu numbers, %zu of them below 10^%d, duplicates among those: %zu\n", nfin, nblocks, (unsigned long long)ptot, nprod, eref, dups);

    // both lists are sorted: one pass
    size_t notcarm = 0, holes = 0, expected = 0, found = 0, missing = 0, wrongblock = 0, pending = 0, early = 0, extra = 0, bytype[4] = {0}, shown = 0, j = 0;
    for (size_t i = 0; i < nref; i++) {
        while (j < nprod && prod[j].n < ref[i]) { extra++; if (shown++ < 10) { fprintf(stderr, "  in block %u but NOT on the reference list:\n", prod[j].block); describe(prod[j].n); } j++; }
        int have = j < nprod && prod[j].n == ref[i]; u32 hb = have ? prod[j].block : 0;
        while (j < nprod && prod[j].n == ref[i]) j++;
        long u = unit_of[i];
        if (u == -3) { notcarm++; if (shown++ < 10) { fprintf(stderr, "  reference entry is not a Carmichael number (or its listed factors are wrong):\n"); describe(ref[i]); } continue; }
        if (u < 0) { holes++; if (shown++ < 10) { fprintf(stderr, "  NO UNIT covers:\n"); describe(ref[i]); } continue; }
        bytype[units[u].type]++;
        u32 b = block_of[u];
        if (finished[b]) {
            expected++;
            if (!have) { missing++; if (shown++ < 10) { fprintf(stderr, "  MISSING from finished block %u:\n", b); describe(ref[i]); } }
            else if (hb != b) { wrongblock++; if (shown++ < 10) { fprintf(stderr, "  found in block %u instead of block %u:\n", hb, b); describe(ref[i]); } }
            else found++;
        } else {
            pending++;
            if (have) { early++; if (shown++ < 10) { fprintf(stderr, "  found in block %u although its unit is in the unfinished block %u:\n", hb, b); describe(ref[i]); } }
        }
    }
    for (; j < nprod; j++) { extra++; if (shown++ < 10) { fprintf(stderr, "  in block %u but NOT on the reference list:\n", prod[j].block); describe(prod[j].n); } }
    printf("reference numbers by unit type: roots %zu, tiny self %zu, tiny children %zu, tiny self+children %zu\n", bytype[0], bytype[1], bytype[2], bytype[3]);
    printf("expected in finished blocks: %zu   found there: %zu   missing: %zu   in another block: %zu\n", expected, found, missing, wrongblock);
    printf("belonging to unfinished blocks: %zu   (already present elsewhere: %zu)\n", pending, early);
    printf("numbers below 10^%d in finished blocks: %zu   not on the reference list: %zu   duplicates: %zu\n", eref, nprod, extra, dups);
    printf("reference entries without a unit: %zu   not Carmichael: %zu   unit list problems: %zu   reference count: %s\n", holes, notcarm, problems, count_ok ? "ok" : "WRONG");
    int ok = !missing && !wrongblock && !early && !extra && !dups && !holes && !notcarm && !problems && count_ok && found == expected && found == nprod;
    printf("%s\n", ok ? (nfin == nblocks ? "COMPLETE RUN: OK" : "PARTIAL RUN: OK so far") : "CHECK FAILED");
    return ok ? 0 : 1;
}
