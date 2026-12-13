// pairscan.c -- one pass over chunks K0..K1 of an A4Z archive: adjacent equal terms a(k) = a(k+1) = v >= VMIN (4).
// (Pairs of 1s, 2s and 3s first occur at k = 2, 18, 1264 and are very common, so they are not tracked.)
//   OUT.pairs  text: "v first_k count" for every v with at least one pair inside the range, then lines
//              "edge first_n a(first_n)" and "edge last_n a(last_n)" so that pairs across range boundaries
//              can be added when the parts are merged (pairscan_merge.py).
// usage: pairscan ARCHIVE K0 K1 OUT
// build: cc -O3 -o pairscan pairscan.c -lzstd
#define _POSIX_C_SOURCE 200809L
#define _FILE_OFFSET_BITS 64
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zstd.h>
typedef uint64_t u64;
__attribute__((noreturn)) static void die(const char *m) { fprintf(stderr, "pairscan: %s\n", m); exit(1); }
static u64 le64(const unsigned char *p) { u64 v = 0; for (int k = 7; k >= 0; k--) v = v << 8 | p[k]; return v; }
static FILE *A;
static void rd(u64 off, u64 len, void *buf) { if (fseeko(A, (off_t)off, SEEK_SET) || fread(buf, 1, len, A) != len) die("read"); }
#define DBUF (1 << 22)
typedef struct { ZSTD_DCtx *dctx; ZSTD_inBuffer in; unsigned char *src, *buf; size_t len, pos; int ended; } Dec;
static void dec_open(Dec *d, u64 off, u64 csize) {
    d->src = malloc(csize); d->buf = malloc(DBUF + 64); if (!d->src || !d->buf) die("memory");
    rd(off, csize, d->src);
    d->dctx = ZSTD_createDCtx(); ZSTD_DCtx_setParameter(d->dctx, ZSTD_d_windowLogMax, 31);
    d->in = (ZSTD_inBuffer){d->src, csize, 0}; d->len = d->pos = 0; d->ended = 0;
}
static int dec_fill(Dec *d) {
    d->pos = 0; d->len = 0;
    while (d->len == 0) {
        if (d->ended) return 0;
        ZSTD_outBuffer out = {d->buf, DBUF, 0};
        size_t r = ZSTD_decompressStream(d->dctx, &out, &d->in);
        if (ZSTD_isError(r)) die(ZSTD_getErrorName(r));
        d->len = out.pos; if (r == 0) d->ended = 1;
        else if (d->in.pos == d->in.size && out.pos == 0) die("truncated chunk");
    }
    return 1;
}
static void dec_close(Dec *d) { ZSTD_freeDCtx(d->dctx); free(d->src); free(d->buf); }
static int dec_byte(Dec *d, unsigned *b) { if (d->pos == d->len && !dec_fill(d)) return 0; *b = d->buf[d->pos++]; return 1; }
static u64 dec_escaped(Dec *d) {
    unsigned lo = 0, hi = 0, b = 0; if (!dec_byte(d, &lo) || !dec_byte(d, &hi)) die("bad escape");
    u64 x = lo | (u64)hi << 8; if (x < 65535) return x;
    x = 0; for (int k = 0; k < 4; k++) { if (!dec_byte(d, &b)) die("bad escape"); x |= (u64)b << (8 * k); }
    return x;
}
#define VMAX (1u << 20)
#define VMIN 4
static u64 firstk[VMAX], cnt[VMAX];
static FILE *allpairs;                                   /* every pair of height >= 5, as "k v" */
static inline void pair(u64 v, u64 k) { if (v >= VMAX) die("value too large"); if (!cnt[v]++) firstk[v] = k; if (v >= 5) fprintf(allpairs, "%llu %llu\n", (unsigned long long)k, (unsigned long long)v); }

int main(int argc, char **argv) {
    if (argc != 5) die("usage: pairscan ARCHIVE K0 K1 OUT");
    u64 k0 = strtoull(argv[2], 0, 10), k1 = strtoull(argv[3], 0, 10);
    if (!(A = fopen(argv[1], "rb"))) die("cannot open archive");
    { char q[4096]; snprintf(q, sizeof q, "%s.p5", argv[4]); if (!(allpairs = fopen(q, "w"))) die("cannot write output"); }
    unsigned char h[256]; rd(4096, 256, h);
    if (memcmp(h, "A4ZHDR01", 8)) die("not an A4Z archive");
    u64 nch = le64(h + 32), iof = le64(h + 40);
    if (k1 >= nch) k1 = nch - 1;
    u64 prev = UINT64_MAX, prevn = 0, firstn = 0, firstv = 0;   /* prev = a(prevn), the last term seen */
    for (u64 k = k0; k <= k1; k++) {
        unsigned char e[48]; rd(iof + 48 * k, 48, e);
        u64 off = le64(e), cs = le64(e + 8), first = le64(e + 16), nt = le64(e + 24), n = first;
        Dec d; dec_open(&d, off, cs);
        for (;;) {
            if (d.pos == d.len && !dec_fill(&d)) break;
            const unsigned char *b = d.buf; size_t j = d.pos, en = d.len;
            /* plain one-byte terms: a(n) = b[j].  A pair inside the buffer is b[j] == b[j+1]. */
            size_t run = j; while (run < en && b[run] != 255) run++;          /* [j, run) are plain terms */
            if (run > j) {
                if (prev == b[j] && prevn + 1 == n && prev >= VMIN) pair(prev, prevn);   /* pair across a buffer or chunk edge */
                if (k == k0 && n == first && firstn == 0) { firstn = n; firstv = b[j]; }
                size_t t = j;
                while (t + 64 < run) {                                           /* 64 at a time: any equal neighbours? */
                    unsigned hit = 0;
                    for (int q = 0; q < 64; q++) hit |= (b[t + q] == b[t + q + 1]) & (b[t + q] >= VMIN);
                    if (hit) for (int q = 0; q < 64; q++) if (b[t + q] == b[t + q + 1] && b[t + q] >= VMIN) pair(b[t + q], n + (t + q - j));
                    t += 64;
                }
                for (; t + 1 < run; t++) if (b[t] == b[t + 1] && b[t] >= VMIN) pair(b[t], n + (t - j));
                n += run - j; prev = b[run - 1]; prevn = n - 1;
            }
            d.pos = run;
            if (run < en) {                                                       /* an escaped term >= 255 */
                d.pos++; u64 v = dec_escaped(&d);
                if (k == k0 && n == first && firstn == 0) { firstn = n; firstv = v; }
                if (prev == v && prevn + 1 == n) pair(v, prevn);
                prev = v; prevn = n; n++;
            }
        }
        dec_close(&d);
        if (n != first + nt) die("chunk length differs from the index");
        if ((k - k0) % 256 == 255) fprintf(stderr, "%s: chunk %llu\n", argv[4], (unsigned long long)k);
    }
    char p[4096]; snprintf(p, sizeof p, "%s.pairs", argv[4]); FILE *f = fopen(p, "w"); if (!f) die("cannot write output");
    for (u64 v = 0; v < VMAX; v++) if (cnt[v]) fprintf(f, "%llu %llu %llu\n", (unsigned long long)v, (unsigned long long)firstk[v], (unsigned long long)cnt[v]);
    fprintf(f, "edge %llu %llu\nedge %llu %llu\n", (unsigned long long)firstn, (unsigned long long)firstv, (unsigned long long)prevn, (unsigned long long)prev);
    if (fclose(f) || fclose(allpairs)) die("write error");
    return 0;
}
