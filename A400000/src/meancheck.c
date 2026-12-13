// meancheck.c -- exact running mean S(n)/n = (a(1)+...+a(n))/n over one stored chunk of A400000.
// usage: meancheck RUN_DIR CHUNK   (chunk c covers n = c*2^31+1 .. (c+1)*2^31; S at its start is read from
// the checkpoint there).  Prints the largest S(n)/n in the chunk and, for chunk 0, the largest over n >= 10^k.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef int64_t i64;
#define SEG (1LL << 31)
int main(int argc, char **argv) {
    const char *run = argv[1]; int c = atoi(argv[2]); i64 start = (i64)c * SEG + 1, S = 0;
    if (c > 0) {
        char p[4096]; snprintf(p, sizeof p, "%s/ckpt/ck_%015lld.bin", run, (long long)(start - 1));
        FILE *f = fopen(p, "rb"); i64 h[7]; if (!f || fread(h, 8, 7, f) != 7 || h[2] != start) { fprintf(stderr, "bad checkpoint\n"); return 2; }
        S = h[4]; fclose(f);
    }
    char cmd[4096]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s/seq/seq_%015lld.u8.zst'", run, (long long)start);
    FILE *p = popen(cmd, "r");
    static unsigned char buf[1 << 22]; size_t have = 0, pos = 0; i64 n = start; int sm = 0, need = 0, nb = 0; uint32_t acc = 0;
    long double best = -1; i64 bestn = 0; long double bk[12]; i64 bkn[12]; for (int k = 0; k < 12; k++) { bk[k] = -1; bkn[k] = 0; }
    for (;;) {
        if (pos == have) { have = fread(buf, 1, sizeof buf, p); pos = 0; if (!have) break; }
        unsigned b = buf[pos++]; i64 v = -1;
        if (sm == 0) { if (b < 255) v = b; else { sm = 1; need = 2; nb = 0; acc = 0; } }
        else { acc |= (uint32_t)b << (8 * nb++); if (nb == need) { if (sm == 1 && acc == 65535) { sm = 2; need = 4; nb = 0; acc = 0; } else { v = acc; sm = 0; } } }
        if (v < 0) continue;
        S += v;
        long double m = (long double)S / n;
        if (m > best) { best = m; bestn = n; }
        if (c == 0) { i64 t = 1; for (int k = 0; k < 10; k++, t *= 10) if (n >= t && m > bk[k]) { bk[k] = m; bkn[k] = n; } }
        n++;
    }
    pclose(p);
    if (n != start + SEG) { fprintf(stderr, "chunk length\n"); return 2; }
    printf("chunk %d max %.9Lf at n=%lld end S=%lld\n", c, best, (long long)bestn, (long long)S);
    if (c == 0) for (int k = 0; k < 10; k++) printf("  n >= 10^%d: max %.9Lf at n=%lld\n", k, bk[k], (long long)bkn[k]);
    return 0;
}
