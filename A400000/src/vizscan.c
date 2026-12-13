// vizscan.c -- one pass over chunks K0..K1 of an A4Z archive (A400000_view.c format), for the pictures:
//   OUT.blocks  binary records {u64 block, u64 max, u64 n} : the tallest term of each block of B terms
//               (block b = terms b*B+1 .. (b+1)*B; n = the first index where the maximum occurs).  A block
//               cut by the range ends appears partially; merge by taking the max (smallest n on ties).
//   OUT.tall    text lines "n h" for every term h >= TALL
// usage: vizscan ARCHIVE K0 K1 OUT [B=1e8] [TALL=20000]
// build: cc -O3 -o vizscan vizscan.c -lzstd
#define _POSIX_C_SOURCE 200809L
#define _FILE_OFFSET_BITS 64
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <zstd.h>
typedef uint64_t u64;
__attribute__((noreturn)) static void die(const char *m) { fprintf(stderr, "vizscan: %s\n", m); exit(1); }
static u64 le64(const unsigned char *p) { u64 v = 0; for (int k = 7; k >= 0; k--) v = v << 8 | p[k]; return v; }
static FILE *A;
static void rd(u64 off, u64 len, void *buf) { if (fseeko(A, (off_t)off, SEEK_SET) || fread(buf, 1, len, A) != len) die("read"); }

#define DBUF (1 << 22)
typedef struct { ZSTD_DCtx *dctx; ZSTD_inBuffer in; unsigned char *src, *buf; size_t len, pos; int ended; } Dec;
static void dec_open(Dec *d, u64 off, u64 csize) {
    d->src = malloc(csize); d->buf = malloc(DBUF); if (!d->src || !d->buf) die("memory");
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
static u64 dec_escaped(Dec *d) {            // the byte 255 was just consumed
    unsigned lo, hi, b; if (!dec_byte(d, &lo) || !dec_byte(d, &hi)) die("bad escape");
    u64 x = lo | (u64)hi << 8; if (x < 65535) return x;
    x = 0; for (int k = 0; k < 4; k++) { if (!dec_byte(d, &b)) die("bad escape"); x |= (u64)b << (8 * k); }
    return x;
}
static unsigned maxbytes(const unsigned char *p, size_t n) { unsigned char m = 0; for (size_t i = 0; i < n; i++) m = p[i] > m ? p[i] : m; return m; }

int main(int argc, char **argv) {
    if (argc < 5) die("usage: vizscan ARCHIVE K0 K1 OUT [B] [TALL]");
    u64 k0 = strtoull(argv[2], 0, 10), k1 = strtoull(argv[3], 0, 10);
    u64 B = argc > 5 ? (u64)strtod(argv[5], 0) : 100000000ULL, TALL = argc > 6 ? strtoull(argv[6], 0, 10) : 20000;
    if (!(A = fopen(argv[1], "rb"))) die("cannot open archive");
    unsigned char h[256]; rd(4096, 256, h);
    if (memcmp(h, "A4ZHDR01", 8)) die("not an A4Z archive");
    u64 nch = le64(h + 32), iof = le64(h + 40);       /* header: number of chunks, index offset */
    if (k1 >= nch) k1 = nch - 1;
    char p[4096]; snprintf(p, sizeof p, "%s.blocks", argv[4]); FILE *fb = fopen(p, "wb");
    snprintf(p, sizeof p, "%s.tall", argv[4]); FILE *ft = fopen(p, "w");
    if (!fb || !ft) die("cannot write output");
    for (u64 k = k0; k <= k1; k++) {
        unsigned char e[48]; rd(iof + 48 * k, 48, e);
        u64 off = le64(e), cs = le64(e + 8), first = le64(e + 16), nt = le64(e + 24);
        u64 n = first, blk = (n - 1) / B, bend = (blk + 1) * B, bmax = 0, barg = n, started = 0;
#define EMIT() do { u64 r_[3] = {blk, bmax, barg}; fwrite(r_, 8, 3, fb); blk++; bend += B; bmax = 0; barg = n; started = 0; } while (0)
        Dec d; dec_open(&d, off, cs);
        for (;;) {
            if (d.pos == d.len && !dec_fill(&d)) break;
            const unsigned char *b = d.buf; size_t j = d.pos, en = d.len;
            while (j < en && b[j] != 255) {                       // a run of plain one-byte terms
                u64 tob = bend - n + 1; size_t lim = en - j; if (lim > tob) lim = (size_t)tob;
                const unsigned char *q = memchr(b + j, 255, lim);
                size_t run = q ? (size_t)(q - (b + j)) : lim;
                unsigned m = maxbytes(b + j, run);
                if (!started || m > bmax) { bmax = m; barg = n + (u64)((const unsigned char *)memchr(b + j, (int)m, run) - (b + j)); }
                started = 1; n += run; j += run;
                if (n > bend) EMIT();
            }
            d.pos = j;
            if (j < en) {                                          // an escaped term (it may straddle buffers)
                d.pos++; u64 v = dec_escaped(&d);
                if (!started || v > bmax) { bmax = v; barg = n; }
                started = 1;
                if (v >= TALL) fprintf(ft, "%llu %llu\n", (unsigned long long)n, (unsigned long long)v);
                n++;
                if (n > bend) EMIT();
            }
        }
        dec_close(&d);
        if (n != first + nt) die("chunk length differs from the index");
        if (started) EMIT();                                       // a block cut by the chunk end (merged later)
        if ((k - k0) % 256 == 255) { fflush(fb); fflush(ft); fprintf(stderr, "%s: chunk %llu\n", argv[4], (unsigned long long)k); }
    }
    if (fclose(fb) || fclose(ft)) die("write error");
    return 0;
}
