// seqtool.c -- query the stored A400000 sequence (zstd chunks seq_<start>.u8.zst in DIR/seq).
//
//   seqtool DIR get N [M]          print "n a(n)" for n = N..M (b-file format)
//   seqtool DIR find H [K] [FROM]  print the first K (default 10) indices n >= FROM with a(n) = H
//   seqtool DIR count H [N1] [N2]  number of n in [N1, N2] with a(n) = H
//
// Terms are stored 1 byte each; 255 + uint16 LE for 255..65534; 255 + 0xFFFF + uint32 LE above.

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <dirent.h>

typedef int64_t i64;
typedef struct { i64 start; char name[256]; } Chunk;
static Chunk *ch; static int nch;
static const char *dir;

static int cmpc(const void *a, const void *b) { i64 x = ((const Chunk *)a)->start, y = ((const Chunk *)b)->start; return x < y ? -1 : x > y; }
static void die(const char *m) { fprintf(stderr, "seqtool: %s\n", m); exit(2); }
static void list_chunks(void) {
    char p[4096]; snprintf(p, sizeof p, "%s/seq", dir);
    DIR *d = opendir(p); if (!d) die("cannot open DIR/seq");
    struct dirent *e;
    while ((e = readdir(d))) {
        long long s; size_t L = strlen(e->d_name);
        if (L > 7 && strcmp(e->d_name + L - 7, ".u8.zst") == 0 && sscanf(e->d_name, "seq_%lld", &s) == 1) {
            ch = realloc(ch, (nch + 1) * sizeof(Chunk));
            ch[nch].start = s; snprintf(ch[nch].name, sizeof ch[nch].name, "%s", e->d_name); nch++;
        }
    }
    closedir(d);
    if (!nch) die("no chunks");
    qsort(ch, nch, sizeof(Chunk), cmpc);
    if (ch[0].start != 1) die("first chunk does not start at 1");
}
// Stream terms n = from.. through cb(n, value); cb returns 0 to stop.
static void stream(i64 from, int (*cb)(i64, i64)) {
    int k = 0; while (k + 1 < nch && ch[k + 1].start <= from) k++;
    for (; k < nch; k++) {
        if (k + 1 < nch && ch[k + 1].start <= from) continue;
        char cmd[8192]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s/seq/%s'", dir, ch[k].name);
        FILE *f = popen(cmd, "r"); if (!f) die("cannot run zstd");
        i64 n = ch[k].start; int c;
        while ((c = getc(f)) != EOF) {
            i64 v = c;
            if (c == 255) {
                int lo = getc(f), hi = getc(f); if (lo < 0 || hi < 0) die("truncated chunk");
                v = lo | (hi << 8);
                if (v == 65535) { v = 0; for (int q = 0; q < 4; q++) { int b = getc(f); if (b < 0) die("truncated chunk"); v |= (i64)b << (8 * q); } }
            }
            if (n >= from && !cb(n, v)) { pclose(f); return; }
            n++;
        }
        pclose(f);
        if (k + 1 < nch && n != ch[k + 1].start) die("chunks are not contiguous");
    }
}
static i64 g_to, g_h, g_k, g_cnt, g_last;
static int cb_get(i64 n, i64 v) { if (n > g_to) return 0; printf("%lld %lld\n", (long long)n, (long long)v); return n < g_to; }
static int cb_find(i64 n, i64 v) { if (v == g_h) { printf("%lld\n", (long long)n); fflush(stdout); if (++g_cnt >= g_k) return 0; } return 1; }
static int cb_count(i64 n, i64 v) { if (n > g_to) return 0; g_cnt += v == g_h; g_last = n; return 1; }

int main(int argc, char **argv) {
    if (argc < 4) die("usage: seqtool DIR get N [M] | find H [K] [FROM] | count H [N1] [N2]");
    dir = argv[1]; list_chunks();
    if (!strcmp(argv[2], "get")) { i64 a = atoll(argv[3]); g_to = argc > 4 ? atoll(argv[4]) : a; stream(a, cb_get); }
    else if (!strcmp(argv[2], "find")) { g_h = atoll(argv[3]); g_k = argc > 4 ? atoll(argv[4]) : 10; stream(argc > 5 ? atoll(argv[5]) : 1, cb_find); }
    else if (!strcmp(argv[2], "count")) {
        g_h = atoll(argv[3]); i64 a = argc > 4 ? atoll(argv[4]) : 1; g_to = argc > 5 ? atoll(argv[5]) : INT64_MAX;
        stream(a, cb_count); printf("%lld occurrences of %lld in [%lld, %lld]\n", (long long)g_cnt, (long long)g_h, (long long)a, (long long)g_last);
    } else die("unknown command");
    return 0;
}
