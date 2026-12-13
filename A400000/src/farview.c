// farview.c -- for every building n of A400000, the farthest earlier building visible from its top
// (collinear counts as visible): the earliest j maximizing (a_j - a_n)/(n - j).  That is the point where
// the tangent from (n, a_n) touches the upper convex hull of the earlier tops, and the monotone-chain
// stack yields it for free: after popping for the new point, the top of the stack is the tangent point.
//
// Chunks are independent.  Each starts from the upper hull of the buildings whose sight lines are live
// in the checkpoint at its start: a building visible from any later point at height <= HMAX still has a
// live line there, so the tangent point of every later viewer is among them.
//
// usage: farview -o out.json [-P threads] [-C chunks] [-B brute_n] RUN_DIR
//   -C  number of 2^31-term chunks to process (from the start)   -B  check chunk 1 against brute force up to n

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>
#include <pthread.h>

typedef int64_t i64; typedef uint64_t u64; typedef __int128 i128;
#define HMAX 1048575
#define SEG (1LL << 31)
#define VH 33          // viewer heights 0..31, 32 = taller
#define FH 4098        // farthest-building heights 0..4096, 4097 = taller
#define TOPK 64
typedef struct { i64 x, y; } Pt;
typedef struct { i64 d, n, h, t, ht; } Far;
typedef struct { u64 *farh; u64 (*joint)[FH]; u64 (*dlog)[48]; Far top[TOPK]; int ntop; i64 topmin; u64 viewers; } Stats;

static const char *RUN; static int nchunks, next_chunk, stride = 1; static i64 brute_n;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static Stats total;
static int64_t *bres_n;   // brute-force check results for chunk 1

static void die(const char *m) { fprintf(stderr, "farview: %s\n", m); exit(2); }
static void stats_init(Stats *s) {
    s->farh = calloc(HMAX + 2, 8); s->joint = calloc(VH, sizeof *s->joint); s->dlog = calloc(VH, sizeof *s->dlog);
    if (!s->farh || !s->joint || !s->dlog) die("out of memory");
    s->ntop = 0; s->topmin = 0; s->viewers = 0;
}
static void top_add(Stats *s, Far f) {          // keep the TOPK largest distances; topmin = smallest kept once full
    if (s->ntop < TOPK) s->top[s->ntop++] = f;
    else {
        int m = 0; for (int k = 1; k < TOPK; k++) if (s->top[k].d < s->top[m].d) m = k;
        if (f.d <= s->top[m].d) return;
        s->top[m] = f;
    }
    if (s->ntop == TOPK) { i64 mn = s->top[0].d; for (int k = 1; k < TOPK; k++) if (s->top[k].d < mn) mn = s->top[k].d; s->topmin = mn; }
}
static inline int lg2(i64 d) { return 63 - __builtin_clzll((u64)d); }
// cross >= 0: b is on or below the segment a -> q (pop it).  Heights < 2^19 and positions < 2^44, so the
// products fit in 64 bits (checked in main).
static inline int below(Pt a, Pt b, Pt q) { return (b.y - a.y) * (q.x - a.x) <= (q.y - a.y) * (b.x - a.x); }

typedef struct { Pt *v; i64 n, cap; } Stack;
static inline void push(Stack *s, Pt q) {
    while (s->n >= 2 && below(s->v[s->n - 2], s->v[s->n - 1], q)) s->n--;
    if (s->n == s->cap) { s->cap = s->cap ? 2 * s->cap : 1024; s->v = realloc(s->v, s->cap * sizeof(Pt)); if (!s->v) die("out of memory"); }
    s->v[s->n++] = q;
}
static int cmp_pt(const void *a, const void *b) { const Pt *p = a, *q = b; return p->x < q->x ? -1 : p->x > q->x ? 1 : (p->y < q->y ? -1 : p->y > q->y); }

// upper hull of the live buildings in checkpoint ck_<start-1> (empty for start = 1)
static void prefix_hull(i64 start, Stack *s) {
    s->n = 0;
    if (start == 1) return;
    char p[4096]; snprintf(p, sizeof p, "%s/ckpt/ck_%015lld.bin", RUN, (long long)(start - 1));
    FILE *f = fopen(p, "rb"); if (!f) die("cannot open checkpoint");
    i64 hdr[7]; if (fread(hdr, 8, 7, f) != 7) die("short checkpoint");
    if (hdr[1] != HMAX || hdr[2] != start) die("checkpoint does not match the chunk");
    if (fseek(f, 16LL * (HMAX + 1), SEEK_CUR) != 0) die("seek");
    i64 nl; if (fread(&nl, 8, 1, f) != 1) die("short checkpoint");
    i64 (*L)[4] = malloc(nl * 32); if ((i64)fread(L, 32, nl, f) != nl) die("short checkpoint");
    fclose(f);
    Pt *pts = malloc(nl * sizeof(Pt)); for (i64 k = 0; k < nl; k++) pts[k] = (Pt){L[k][0], L[k][1]};
    free(L);
    qsort(pts, nl, sizeof(Pt), cmp_pt);
    for (i64 k = 0; k < nl; k++) { if (k + 1 < nl && pts[k + 1].x == pts[k].x) continue; push(s, pts[k]); }
    free(pts);
}

static void *worker(void *arg) {
    (void)arg;
    Stats S; stats_init(&S);
    Stack st = {0};
    unsigned char *buf = malloc(1 << 22);
    for (;;) {
        pthread_mutex_lock(&mu); int c = next_chunk; next_chunk += stride; pthread_mutex_unlock(&mu);
        if (c >= nchunks) break;
        i64 start = (i64)c * SEG + 1;
        prefix_hull(start, &st);
        char cmd[4096]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s/seq/seq_%015lld.u8.zst'", RUN, (long long)start);
        FILE *p = popen(cmd, "r"); if (!p) die("cannot run zstd");
        size_t have = 0, pos = 0; i64 n = start; int sm = 0, need = 0, nb = 0; uint32_t acc = 0;
        for (;;) {
            if (pos == have) { have = fread(buf, 1, 1 << 22, p); pos = 0; if (!have) break; }
            unsigned b = buf[pos++]; i64 h = -1;
            if (sm == 0) { if (b < 255) h = b; else { sm = 1; need = 2; nb = 0; acc = 0; } }
            else { acc |= (uint32_t)b << (8 * nb++); if (nb == need) { if (sm == 1 && acc == 65535) { sm = 2; need = 4; nb = 0; acc = 0; } else { h = acc; sm = 0; } } }
            if (h < 0) continue;
            Pt q = {n, h};
            while (st.n >= 2 && below(st.v[st.n - 2], st.v[st.n - 1], q)) st.n--;
            if (st.n >= 1) {                                       // tangent point = farthest visible building
                Pt t = st.v[st.n - 1]; i64 d = n - t.x;
                S.farh[t.y]++; S.viewers++;
                S.joint[h < 32 ? h : 32][t.y <= 4096 ? t.y : 4097]++;
                S.dlog[h < 32 ? h : 32][lg2(d)]++;
                if (S.ntop < TOPK || d > S.topmin) top_add(&S, (Far){d, n, h, t.x, t.y});
                if (c == 0 && n <= brute_n) { bres_n[n] = t.x; }
            }
            if (st.n == st.cap) { st.cap = st.cap ? 2 * st.cap : 1024; st.v = realloc(st.v, st.cap * sizeof(Pt)); }
            st.v[st.n++] = q;
            n++;
        }
        if (pclose(p) != 0) die("zstd failed");
        if (n != start + SEG) die("chunk length is not 2^31");
        fprintf(stderr, "chunk %d done\n", c);
    }
    pthread_mutex_lock(&mu);
    for (i64 v = 0; v <= HMAX; v++) total.farh[v] += S.farh[v];
    for (int a = 0; a < VH; a++) { for (int b = 0; b < FH; b++) total.joint[a][b] += S.joint[a][b]; for (int b = 0; b < 48; b++) total.dlog[a][b] += S.dlog[a][b]; }
    for (int k = 0; k < S.ntop; k++) top_add(&total, S.top[k]);
    total.viewers += S.viewers;
    pthread_mutex_unlock(&mu);
    free(S.farh); free(S.joint); free(S.dlog); free(st.v); free(buf);
    return NULL;
}
static int cmp_far(const void *a, const void *b) { const Far *p = a, *q = b; return p->d < q->d ? 1 : p->d > q->d ? -1 : 0; }

int main(int argc, char **argv) {
    int P = 16, opt; const char *out = NULL;
    while ((opt = getopt(argc, argv, "o:P:C:B:S:")) != -1) {
        if (opt == 'o') out = optarg; else if (opt == 'P') P = atoi(optarg);
        else if (opt == 'C') nchunks = atoi(optarg); else if (opt == 'B') brute_n = atoll(optarg);
        else if (opt == 'S') stride = atoi(optarg);
        else die("usage: farview -o out.json [-P threads] [-C chunks] [-B brute_n] RUN_DIR");
    }
    if (!out || optind >= argc || nchunks < 1) die("usage: farview -o out.json [-P threads] -C chunks [-B brute_n] RUN_DIR");
    RUN = argv[optind];
    if ((i64)nchunks * SEG >= (1LL << 44)) die("64-bit cross products need n < 2^44");
    if (stride < 1) stride = 1;
    stats_init(&total);
    if (brute_n) { bres_n = calloc(brute_n + 1, 8); }
    pthread_t *th = malloc(P * sizeof *th);
    for (int k = 0; k < P; k++) pthread_create(&th[k], NULL, worker, NULL);
    for (int k = 0; k < P; k++) pthread_join(th[k], NULL);
    if (brute_n) {                     // O(n^2) check: earliest j with the largest slope, by direct scan
        char cmd[4096]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s/seq/seq_%015lld.u8.zst' | head -c %lld", RUN, 1LL, (long long)brute_n);
        FILE *p = popen(cmd, "r"); i64 *a = calloc(brute_n + 1, 8);
        for (i64 k = 1; k <= brute_n; k++) { int b = getc(p); if (b < 0 || b == 255) die("brute check needs small terms"); a[k] = b; }
        pclose(p);
        i64 bad = 0;
        for (i64 m = 2; m <= brute_n; m++) {
            i64 bj = m - 1;            // compare slopes (a_j - a_m)/(m - j) exactly; earliest j wins ties
            for (i64 j = m - 2; j >= 1; j--) if ((a[j] - a[m]) * (m - bj) >= (a[bj] - a[m]) * (m - j)) bj = j;
            if (bj != bres_n[m]) { if (bad < 5) fprintf(stderr, "brute mismatch at n=%lld: hull %lld, brute %lld\n", (long long)m, (long long)bres_n[m], (long long)bj); bad++; }
        }
        fprintf(stderr, "brute-force check n <= %lld: %lld mismatches\n", (long long)brute_n, (long long)bad);
        if (bad) return 1;
    }
    FILE *f = fopen(out, "w"); if (!f) die("cannot write output");
    fprintf(f, "{\"chunks\":%d,\"stride\":%d,\"n_end\":%lld,\"viewers\":%llu,\n\"farh\":[", nchunks, stride, (long long)nchunks * SEG, (unsigned long long)total.viewers);
    int first = 1; for (i64 v = 0; v <= HMAX; v++) if (total.farh[v]) { fprintf(f, "%s[%lld,%llu]", first ? "" : ",", (long long)v, (unsigned long long)total.farh[v]); first = 0; }
    fprintf(f, "],\n\"joint\":[");
    for (int a = 0; a < VH; a++) { fprintf(f, "%s[", a ? ",\n" : ""); for (int b = 0; b < FH; b++) fprintf(f, "%s%llu", b ? "," : "", (unsigned long long)total.joint[a][b]); fprintf(f, "]"); }
    fprintf(f, "],\n\"dlog\":[");
    for (int a = 0; a < VH; a++) { fprintf(f, "%s[", a ? ",\n" : ""); for (int b = 0; b < 48; b++) fprintf(f, "%s%llu", b ? "," : "", (unsigned long long)total.dlog[a][b]); fprintf(f, "]"); }
    qsort(total.top, total.ntop, sizeof(Far), cmp_far);
    fprintf(f, "],\n\"top\":[");
    for (int k = 0; k < total.ntop; k++) { Far t = total.top[k]; fprintf(f, "%s[%lld,%lld,%lld,%lld,%lld]", k ? "," : "", (long long)t.d, (long long)t.n, (long long)t.h, (long long)t.t, (long long)t.ht); }
    fprintf(f, "]}\n"); fclose(f);
    return 0;
}
