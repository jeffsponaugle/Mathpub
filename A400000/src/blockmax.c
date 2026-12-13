// blockmax.c -- tallest term in every block of B consecutive terms of A400000 (blocks b = 0, 1, ...: terms
// b*B+1 .. (b+1)*B), with the first n where it occurs, over the first NB*B terms.  Chunks are scanned in
// parallel; a block split between two chunks is merged (larger value, then smaller n).
// usage: blockmax -B block -K nblocks [-P threads] RUN_DIR OUT.bin     OUT: NB records {int64 n; int64 a(n)}
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <unistd.h>
#include <pthread.h>
typedef int64_t i64;
#define SEG (1LL << 31)
static const char *RUN; static i64 B, NB, NEND; static int nchunks, next_chunk;
static i64 *bv, *bn; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static void die(const char *m) { fprintf(stderr, "blockmax: %s\n", m); exit(2); }
static void merge(i64 b, i64 v, i64 n) {
    pthread_mutex_lock(&mu);
    if (v > bv[b] || (v == bv[b] && n < bn[b])) { bv[b] = v; bn[b] = n; }
    pthread_mutex_unlock(&mu);
}
static void *worker(void *arg) {
    (void)arg;
    unsigned char *buf = malloc(1 << 22);
    for (;;) {
        pthread_mutex_lock(&mu); int c = next_chunk++; pthread_mutex_unlock(&mu);
        if (c >= nchunks) break;
        i64 start = (i64)c * SEG + 1, n = start;
        char cmd[4096]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s/seq/seq_%015lld.u8.zst'", RUN, (long long)start);
        FILE *p = popen(cmd, "r"); if (!p) die("cannot run zstd");
        size_t have = 0, pos = 0; int sm = 0, need = 0, nb = 0; uint32_t acc = 0;
        i64 b = (n - 1) / B, left = (b + 1) * B - (n - 1), mv = -1, mn = 0;   // left: terms until the block ends
        for (;;) {
            if (pos == have) { have = fread(buf, 1, 1 << 22, p); pos = 0; if (!have) break; }
            unsigned x = buf[pos++]; i64 v;
            if (sm == 0) { if (x < 255) v = x; else { sm = 1; need = 2; nb = 0; acc = 0; continue; } }
            else { acc |= (uint32_t)x << (8 * nb++); if (nb < need) continue;
                   if (sm == 1 && acc == 65535) { sm = 2; need = 4; nb = 0; acc = 0; continue; }
                   v = acc; sm = 0; }
            if (n > NEND) break;
            if (v > mv) { mv = v; mn = n; }
            n++;
            if (--left == 0) { merge(b, mv, mn); b++; left = B; mv = -1; }
        }
        pclose(p);
        if (mv >= 0 && b < NB) merge(b, mv, mn);              // a block continuing into the next chunk
        if (n <= NEND && n != start + SEG) die("chunk length is not 2^31");
        fprintf(stderr, "chunk %d done\n", c);
    }
    free(buf);
    return NULL;
}
int main(int argc, char **argv) {
    int P = 16, opt;
    while ((opt = getopt(argc, argv, "B:K:P:")) != -1) {
        if (opt == 'B') B = atoll(optarg); else if (opt == 'K') NB = atoll(optarg); else if (opt == 'P') P = atoi(optarg);
        else die("usage: blockmax -B block -K nblocks [-P threads] RUN_DIR OUT.bin");
    }
    if (B < 1 || NB < 1 || optind + 2 != argc) die("usage: blockmax -B block -K nblocks [-P threads] RUN_DIR OUT.bin");
    RUN = argv[optind]; NEND = B * NB; nchunks = (int)((NEND - 1) / SEG + 1);
    bv = malloc(NB * 8); bn = malloc(NB * 8);
    for (i64 k = 0; k < NB; k++) { bv[k] = -1; bn[k] = 0; }
    pthread_t *th = malloc(P * sizeof *th);
    for (int k = 0; k < P; k++) pthread_create(&th[k], NULL, worker, NULL);
    for (int k = 0; k < P; k++) pthread_join(th[k], NULL);
    FILE *f = fopen(argv[optind + 1], "wb"); if (!f) die("cannot write output");
    for (i64 k = 0; k < NB; k++) {
        if (bv[k] < 0 || bn[k] <= k * B || bn[k] > (k + 1) * B) die("a block was not covered");
        i64 r[2] = {bn[k], bv[k]}; fwrite(r, 8, 2, f);
    }
    fclose(f);
    fprintf(stderr, "wrote %lld blocks of %lld terms (n <= %lld)\n", (long long)NB, (long long)B, (long long)NEND);
    return 0;
}
