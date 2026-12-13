// phullcheck.c -- parallel first-principles check of a(n) for OEIS A400000 from stored terms.
//
// As hullcheck.c: building j's steepest sight line to the right touches the upper convex hull of
// buildings j+1..n-1, which gives level_j(n) exactly, and a(n) = least h with
// #{j : level_j(n) <= h} <= h.  Here the scan is split by chunk:
//   pass 1 (parallel)   upper hull of each chunk;
//   pass 2 (sequential) suffix hull SH[c] = hull of everything right of chunk c (hulls are tiny);
//   pass 3 (parallel)   each chunk scanned right to left starting from SH[c], histogram of levels.
// Shares no code with the generator.
//
// usage: phullcheck -n N [-c claimed] [-H cap] [-P threads] chunk.zst ...   (chunks in order, seq_<start>...)

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>
#include <pthread.h>

typedef int64_t i64;
typedef __int128 i128;
typedef struct { i64 x, y; } Pt;
typedef struct { const char *path; i64 start, len; Pt *hull; i64 nh; Pt *sh; i64 nsh; } Chunk;

static Chunk *ch; static int nc; static i64 N, H = 1LL << 19;
static i64 *ghist; static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static int next_chunk; static int pass;

static void die(const char *m) { fprintf(stderr, "phullcheck: %s\n", m); exit(2); }

// Decode a chunk.  Values < 255 are kept as bytes in v (if v != NULL); larger ones are stored as
// 255 in v and listed in (bx, bv).  If hull != NULL the forward upper hull of the points
// (position, value) with position <= lim is built on the fly (stack bottom = leftmost).
typedef struct { i64 *x; uint32_t *v; i64 n, cap; } Big;
static i64 decode(const Chunk *c, unsigned char *v, Big *big, Pt **hull, i64 *nh, i64 lim) {
    char cmd[8192]; snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s'", c->path);
    FILE *p = popen(cmd, "r"); if (!p) die("cannot run zstd");
    unsigned char *buf = malloc(1 << 22); size_t have = 0, pos = 0;
    i64 n = 0, hcap = 0; int st = 0, need = 0, nb = 0; uint32_t acc = 0;
    for (;;) {
        if (pos == have) { have = fread(buf, 1, 1 << 22, p); pos = 0; if (!have) break; }
        unsigned b = buf[pos++]; i64 val = -1;
        if (st == 0) { if (b < 255) val = b; else { st = 1; need = 2; nb = 0; acc = 0; } }
        else { acc |= (uint32_t)b << (8 * nb++); if (nb == need) { if (st == 1 && acc == 65535) { st = 2; need = 4; nb = 0; acc = 0; } else { val = acc; st = 0; } } }
        if (val < 0) continue;
        if (val >= (1 << 20)) die("64-bit arithmetic needs heights < 2^20");
        i64 x = c->start + n;
        if (v) {
            v[n] = val < 255 ? (unsigned char)val : 255;
            if (val >= 255) {
                if (big->n == big->cap) { big->cap = big->cap ? 2 * big->cap : 1024; big->x = realloc(big->x, big->cap * 8); big->v = realloc(big->v, big->cap * 4); }
                big->x[big->n] = x; big->v[big->n++] = (uint32_t)val;
            }
        }
        if (hull && x <= lim) {                        // forward upper hull: pop while the top is on or below
            Pt q = {x, val};
            while (*nh >= 2) {
                Pt a = (*hull)[*nh - 1], b2 = (*hull)[*nh - 2];
                if ((a.y - b2.y) * (q.x - b2.x) <= (q.y - b2.y) * (a.x - b2.x)) (*nh)--; else break;
            }
            if (*nh == hcap) { hcap = hcap ? 2 * hcap : 64; *hull = realloc(*hull, hcap * sizeof(Pt)); }
            (*hull)[(*nh)++] = q;
        }
        n++;
    }
    if (pclose(p) != 0) die("zstd failed");
    free(buf); return n;
}
// push point q (to the left of everything on the stack) onto an upper hull stack (top = leftmost)
static inline void hull_add(Pt **s, i64 *ns, i64 *cap, Pt q) {
    while (*ns >= 2) {
        Pt a = (*s)[*ns - 1], b = (*s)[*ns - 2];          // a = current leftmost, b = next
        if ((i128)(a.y - q.y) * (b.x - q.x) <= (i128)(b.y - q.y) * (a.x - q.x)) (*ns)--; else break;
    }
    if (*ns == *cap) { *cap = *cap ? 2 * *cap : 64; *s = realloc(*s, *cap * sizeof(Pt)); }
    (*s)[(*ns)++] = q;
}
static void *worker(void *arg) {
    (void)arg;
    i64 *hist = pass == 3 ? calloc(H + 2, sizeof(i64)) : NULL;
    for (;;) {
        pthread_mutex_lock(&mu); int k = next_chunk++; pthread_mutex_unlock(&mu);
        if (k >= nc) break;
        Chunk *c = &ch[k];
        if (pass == 1) {
            Pt *f = NULL; i64 nf = 0;
            c->len = decode(c, NULL, NULL, &f, &nf, N - 1);
            c->hull = malloc((nf + 1) * sizeof(Pt)); c->nh = nf;     // stored right to left for pass 2
            for (i64 q = 0; q < nf; q++) c->hull[q] = f[nf - 1 - q];
            free(f);
        } else {
            static __thread unsigned char *v; static __thread i64 vcap;
            if (vcap < c->len + 16) { free(v); vcap = c->len + 16; v = malloc(vcap); if (!v) die("out of memory"); }
            Big big = {0}; Pt *nohull = NULL; i64 z = 0;
            i64 len = decode(c, v, &big, NULL, &z, 0);
            if (len != c->len) die("chunk length changed between passes");
            i64 hi = c->start + len - 1; if (hi > N - 1) hi = N - 1;
            i64 bi = big.n - 1; while (bi >= 0 && big.x[bi] > hi) bi--;
            (void)nohull;
            i64 cap = c->nsh + 64, ns = c->nsh; Pt *s = malloc(cap * sizeof(Pt));
            memcpy(s, c->sh, ns * sizeof(Pt));
            for (i64 j = hi; j >= c->start; j--) {
                i64 a = v[j - c->start], lev;
                if (a == 255) { if (bi < 0 || big.x[bi] != j) die("escape table out of step"); a = big.v[bi--]; }
                if (ns == 0) lev = 0;                      // j = n-1: always visible
                else {
                    while (ns >= 2) {
                        Pt p1 = s[ns - 1], p2 = s[ns - 2];
                        if ((p1.y - a) * (p2.x - j) <= (p2.y - a) * (p1.x - j)) ns--; else break;
                    }
                    i64 dx = s[ns - 1].x - j, dy = s[ns - 1].y - a;
                    i64 num = dy * (N - j);                    // level = a + ceil(num/dx)
                    if (num > (H - a) * dx) lev = H + 1;       // above the cap: no division needed
                    else { i64 q = num / dx; if (num % dx > 0) q++; i64 L = a + q; lev = L < 0 ? 0 : L > H ? H + 1 : L; }
                }
                hist[lev]++;
                if (ns == cap) { cap *= 2; s = realloc(s, cap * sizeof(Pt)); }
                s[ns++] = (Pt){j, a};
            }
            free(s); free(big.x); free(big.v);
        }
        fprintf(stderr, "pass %d chunk %d done\n", pass, k);
    }
    if (hist) { pthread_mutex_lock(&mu); for (i64 h = 0; h <= H + 1; h++) ghist[h] += hist[h]; pthread_mutex_unlock(&mu); free(hist); }
    return NULL;
}
static void run_pass(int p, int P) {
    pass = p; next_chunk = 0;
    pthread_t *t = malloc(P * sizeof(pthread_t));
    for (int k = 0; k < P; k++) pthread_create(&t[k], NULL, worker, NULL);
    for (int k = 0; k < P; k++) pthread_join(t[k], NULL);
    free(t);
}

int main(int argc, char **argv) {
    i64 claimed = -1; int P = 16, opt;
    while ((opt = getopt(argc, argv, "n:c:H:P:")) != -1) {
        if (opt == 'n') N = atoll(optarg); else if (opt == 'c') claimed = atoll(optarg);
        else if (opt == 'H') H = atoll(optarg); else if (opt == 'P') P = atoi(optarg);
        else die("usage: phullcheck -n N [-c claimed] [-H cap] [-P threads] chunk.zst ...");
    }
    nc = argc - optind; if (N < 2 || nc < 1) die("usage: phullcheck -n N [-c claimed] [-H cap] [-P threads] chunk.zst ...");
    ch = calloc(nc, sizeof(Chunk));
    for (int k = 0; k < nc; k++) {
        ch[k].path = argv[optind + k];
        const char *b = strrchr(ch[k].path, '/'); b = b ? b + 1 : ch[k].path;
        if (sscanf(b, "seq_%lld", (long long *)&ch[k].start) != 1) die("chunk names must be seq_<start>...");
        if (k && ch[k].start <= ch[k - 1].start) die("chunks must be in order");
    }
    if (ch[0].start != 1) die("first chunk must start at 1");
    if (N >= (1LL << 43)) die("64-bit arithmetic needs n < 2^43");
    if (H >= (1LL << 20)) die("64-bit arithmetic needs the cap -H below 2^20");
    if (ch[nc - 1].start > N - 1) die("last chunk starts after n-1");
    run_pass(1, P);
    for (int k = 0; k + 1 < nc; k++) if (ch[k].start + ch[k].len != ch[k + 1].start) die("chunks are not contiguous");
    if (ch[nc - 1].start + ch[nc - 1].len < N) die("chunks end before n-1");
    // pass 2: suffix hulls, right to left
    Pt *s = NULL; i64 ns = 0, cap = 0;
    for (int k = nc - 1; k >= 0; k--) {
        ch[k].nsh = ns; ch[k].sh = malloc((ns + 1) * sizeof(Pt)); memcpy(ch[k].sh, s, ns * sizeof(Pt));
        for (i64 q = 0; q < ch[k].nh; q++) hull_add(&s, &ns, &cap, ch[k].hull[q]);   // hull[] is ordered right to left
    }
    fprintf(stderr, "suffix hulls done (full hull %lld points)\n", (long long)ns);
    ghist = calloc(H + 2, sizeof(i64));
    run_pass(3, P);
    i64 c = 0, h, tot = 0;
    for (i64 j = 0; j <= H + 1; j++) tot += ghist[j];
    if (tot != N - 1) die("did not count every earlier building");
    for (h = 0; h <= H; h++) { c += ghist[h]; if (c <= h) break; }
    if (h > H) { printf("a(%lld) > %lld\n", (long long)N, (long long)H); return 1; }
    printf("recomputed a(%lld) = %lld   v(a)=%lld  v(a-1)=%lld  (%lld earlier buildings, %d chunks, %d threads)\n",
           (long long)N, (long long)h, (long long)c, (long long)(c - ghist[h]), (long long)tot, nc, P);
    if (claimed >= 0) printf("%s: claimed %lld\n", claimed == h ? "MATCH" : "MISMATCH", (long long)claimed);
    return claimed >= 0 && claimed != h;
}
