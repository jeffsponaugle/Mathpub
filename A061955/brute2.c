// brute2.c -- direct reference for the whole family of OEIS "concatenate 1..n" sequences.
// Computes V(n) mod n straight from the definition, word by word (O(n log n)).
//
//   brute2 FAM B LO HI             print "n residue" for every n in [LO, HI)
//   brute2 FAM B -v N [THREADS]    print "N residue" for one (large) N, using THREADS
//                                  threads (default: all CPUs); residue 0 means N is a term.
//                                  Splits 1..N into ranges; inside a range each word is
//                                  updated from the previous one (k runs down for left
//                                  concatenation, so each step appends a word on the right)
//                                  and reduced with a floating-point quotient estimate
//                                  (N < 2^43; larger N take the -V path). One step in 65536
//                                  is redone the plain way and compared; a difference
//                                  aborts (exit 2).
//   brute2 FAM B -V N [THREADS]    the same, the plain way: digits incremented in place,
//                                  each word rebuilt from its digits, % for every reduction
//   brute2 FAM B -r LO HI          the -v path (one thread) for every n in [LO, HI), to
//                                  compare with the LO HI mode (plain per-word conversion)
//   brute2 FAM B -w LO HI          compare the incremental words with word() for k in [LO, HI),
//                                  going up from LO and down from HI-1
//   brute2 -m COUNT                compare the multiply-add mod n of -v with % on COUNT cases
//
// FAM: Ln/Rn = normal digits (A029471+ / A029447+),
//      Lk/Rk = reversed digits, all zeros kept   (A061955+ / A029495+),
//      Ld/Rd = reversed digits, least significant zeros of k dropped (A029519+ / A061931+).
// L = left concatenation (n ... 2 1), R = right concatenation (1 2 ... n).
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

typedef unsigned __int128 u128;
typedef uint64_t u64;
typedef unsigned long long ull;

static int g_b, g_left, g_rev, g_drop;

// Word for k: its value mod n and its length in digits.
static u64 word(u64 k, u64 n, int *len)
{
    int dig[70], d = 0;
    for (u64 t = k; t; t /= g_b) dig[d++] = (int)(t % g_b);   // dig[0] = least significant
    u64 val = 0;
    if (!g_rev) {
        val = k % n;
        *len = d;
    } else {                                // word = dig[0] dig[1] ... dig[d-1]
        int s = 0;
        if (g_drop) while (s < d - 1 && dig[s] == 0) s++;
        for (int i = s; i < d; i++) val = (u64)(((u128)val * g_b + dig[i]) % n);
        *len = d - s;
    }
    return val;
}

// Same as word(), but the exact value (no reduction); for k < 2^58 it fits in 64 bits.
static u64 word_exact(u64 k, int *len)
{
    int dig[70], d = 0;
    for (u64 t = k; t; t /= g_b) dig[d++] = (int)(t % g_b);
    if (!g_rev) { *len = d; return k; }
    int s = 0;
    if (g_drop) while (s < d - 1 && dig[s] == 0) s++;
    u64 val = 0;
    for (int i = s; i < d; i++) val = val * g_b + dig[i];
    *len = d - s;
    return val;
}

// Words lo..hi (inclusive) in concatenation order, as (V, X) = (value, b^length) mod n.
typedef struct { u64 n, lo, hi, V, X; const u64 *bpow; } part_t;

// Same as word(), but for consecutive k: the digits of k are kept in dig[0..*d-1] and
// incremented in place (with carry), so no division is needed per word.  n < 2^58,
// so every word value (< b^d <= b k) fits in 64 bits before the final reduction.
static u64 next_word(int *dig, int *d, u64 n, int *len)
{
    u64 val = 0;
    if (!g_rev) {
        for (int i = *d - 1; i >= 0; i--) val = val * g_b + dig[i];
        *len = *d;
    } else {
        int s = 0;
        if (g_drop) while (s < *d - 1 && dig[s] == 0) s++;
        for (int i = s; i < *d; i++) val = val * g_b + dig[i];
        *len = *d - s;
    }
    int i = 0;                                // k -> k+1
    while (i < *d && dig[i] == g_b - 1) dig[i++] = 0;
    if (i == *d) dig[(*d)++] = 1; else dig[i]++;
    return val % n;
}

static void *run_part(void *arg)
{
    part_t *p = arg;
    u64 n = p->n, V = 0, X = 1 % n;
    int dig[70], d = 0;
    for (u64 t = p->lo; t; t /= g_b) dig[d++] = (int)(t % g_b);
    for (u64 k = p->lo; k <= p->hi; k++) {
        int len;
        u64 val = next_word(dig, &d, n, &len), bl = p->bpow[len];
        if (g_left) V = (u64)(((u128)val * X + V) % n);   // w(k) goes to the left
        else V = (u64)(((u128)V * bl + val) % n);          // w(k) goes to the right
        X = (u64)((u128)X * bl % n);
    }
    p->V = V; p->X = X;
    return 0;
}

// ---- the -v path

#define FAST_MAXN (1ull << 43)
#define CHECK_MASK 0xffffull

// (a*b + c) mod n for n < 2^43 and a, b, c < 2^48 with (a*b + c)/n < 2^48.  The quotient
// is estimated in double precision: at most four roundings of relative size 2^-53 put the
// estimate within 2^-3 of the true quotient, so q is floor((a*b + c)/n) or one off, and
// the remainder a*b + c - q*n, which lies in [-n, 2n), is exact in wrapping 64-bit
// arithmetic.
typedef struct { u64 n; double r; } modn_t;

static inline u64 mmad(u64 a, u64 b, double bd, u64 c, const modn_t *M)    // bd = (double)b
{
    u64 q = (u64)(int64_t)(((double)(int64_t)a * bd + (double)(int64_t)c) * M->r);
    int64_t t = (int64_t)(a * b + c - q * M->n);
    if (t < 0) t += (int64_t)M->n;
    else if ((u64)t >= M->n) t -= (int64_t)M->n;
    return (u64)t;
}

static inline u64 mma(u64 a, u64 b, u64 c, const modn_t *M) { return mmad(a, b, (double)(int64_t)b, c, M); }

// Incremental words: the digits of k (dig[0] least significant), their number d, the
// number s of trailing zero digits of k, and the word's exact value w: sum dig[i] b^(d-1-i)
// for the reversed families (the zeros that Ld/Rd drop are leading zeros of the word, so
// they change its length but not its value), or k itself for normal digits.
// w < b^d <= b k, so for k < 2^43 it stays below 2^48.
typedef struct { int dig[70], d, s; u64 k, w; } wstate_t;
static u64 g_pw[70];                          // b^j exactly, for j < g_npw
static int g_npw;

static void winit(wstate_t *st, u64 k)
{
    st->k = k; st->d = 0; st->w = 0;
    for (u64 t = k; t; t /= g_b) st->dig[st->d++] = (int)(t % g_b);
    st->s = 0;
    while (st->s < st->d - 1 && st->dig[st->s] == 0) st->s++;
    if (!g_rev) st->w = k;
    else for (int i = 0; i < st->d; i++) st->w = st->w * g_b + st->dig[i];
}

static inline int wlen(const wstate_t *st) { return g_rev && g_drop ? st->d - st->s : st->d; }

// k -> k+1: the c trailing digits equal to b-1 become 0 and digit c gains 1, so the
// reversed word loses (b-1)(b^(d-1) + ... + b^(d-c)) = b^d - b^(d-c) and gains b^(d-1-c).
static inline void wnext(wstate_t *st)
{
    int c = 0, d = st->d;
    while (c < d && st->dig[c] == g_b - 1) st->dig[c++] = 0;
    st->k++;
    if (c == d) {                             // k+1 = b^d: one digit more, word 0...01
        st->dig[st->d++] = 1;
        st->w = g_rev ? 1 : st->k;
        st->s = d;
    } else {
        st->dig[c]++;
        st->w = g_rev ? st->w - (g_pw[d] - g_pw[d - c]) + g_pw[d - 1 - c] : st->k;
        st->s = c;
    }
}

// k -> k-1 (k >= 2): the c trailing zero digits become b-1 and digit c loses 1, so the
// reversed word gains b^d - b^(d-c) and loses b^(d-1-c).  k = b^(d-1) becomes the d-1
// digits b-1 ... b-1, whose word is b^(d-1) - 1.
static inline void wprev(wstate_t *st)
{
    int c = 0, d = st->d;
    while (st->dig[c] == 0) st->dig[c++] = g_b - 1;      // k >= 1 has a nonzero digit
    st->k--;
    st->dig[c]--;
    if (c == d - 1 && st->dig[c] == 0) {                  // k was b^(d-1)
        st->d = d - 1;
        st->w = g_rev ? g_pw[d - 1] - 1 : st->k;
        st->s = 0;
    } else {
        st->w = g_rev ? st->w + (g_pw[d] - g_pw[d - c]) - g_pw[d - 1 - c] : st->k;
        int z = 0;                                        // trailing zeros of k-1
        if (c == 0) while (z < d - 1 && st->dig[z] == 0) z++;
        st->s = z;
    }
}

// One word of a lane: append w(k) on the right of the lane's string, V <- V b^len + w (mod n),
// redo the step the plain way where k is a multiple of 65536 and at the lane's ends
// (check), then move k one step along the lane (advance).
static inline void step(wstate_t *st, u64 *V, u64 *L, const u64 *bpow, const double *bpowd,
                        const modn_t *M, int check, int advance)
{
    int len = wlen(st);
    u64 V1 = mmad(*V, bpow[len], bpowd[len], st->w, M);
    if (check || !(st->k & CHECK_MASK)) {
        int l2;
        u64 w2 = word_exact(st->k, &l2);
        if (w2 != st->w || l2 != len || (u64)(((u128)*V * bpow[l2] + w2) % M->n) != V1) {
            fprintf(stderr, "self-check failed at k = %llu (n = %llu)\n", (ull)st->k, (ull)M->n);
            exit(2);
        }
    }
    *V = V1; *L += (u64)len;
    if (advance) { if (g_left) wprev(st); else wnext(st); }
}

// The part's string is w(lo) ... w(hi) for right concatenation and w(hi) ... w(lo) for left
// concatenation, so k runs up or down and each step appends one word on the right.  The
// part is cut into LANES consecutive ranges of k, evaluated side by side so that their
// independent reductions overlap; each lane's X = b^(its length) comes from its length
// count, and the lanes are joined in string order.
#define LANES 4

static void *run_part_fast(void *arg)
{
    part_t *p = arg;
    const u64 n = p->n, cnt = p->hi - p->lo + 1;
    const modn_t M = { n, 1.0 / (double)n };
    double bpowd[70];
    for (int i = 0; i < 70; i++) bpowd[i] = (double)(int64_t)p->bpow[i];
    wstate_t st[LANES];
    u64 V[LANES], L[LANES], m[LANES], mmin = cnt;
    for (int j = 0; j < LANES; j++) {          // lane j: k in [a, z), lane 0 lowest
        u64 a = p->lo + (u64)((u128)cnt * j / LANES), z = p->lo + (u64)((u128)cnt * (j + 1) / LANES);
        m[j] = z - a; V[j] = 0; L[j] = 0;
        if (m[j]) winit(&st[j], g_left ? z - 1 : a);
        if (m[j] < mmin) mmin = m[j];
    }
    for (u64 i = 0; i < mmin; i++)
        for (int j = 0; j < LANES; j++)
            step(&st[j], &V[j], &L[j], p->bpow, bpowd, &M, i == 0 || i + 1 == m[j], i + 1 < m[j]);
    for (int j = 0; j < LANES; j++)            // lanes one word longer than the shortest
        for (u64 i = mmin; i < m[j]; i++)
            step(&st[j], &V[j], &L[j], p->bpow, bpowd, &M, i == 0 || i + 1 == m[j], i + 1 < m[j]);
    u64 VP = 0, XP = 1 % n;
    for (int jj = 0; jj < LANES; jj++) {
        int j = g_left ? LANES - 1 - jj : jj;  // string order
        u64 X = 1 % n, a = g_b % n;            // b^L[j] mod n
        for (u64 e = L[j]; e; e >>= 1, a = (u64)((u128)a * a % n))
            if (e & 1) X = (u64)((u128)X * a % n);
        VP = (u64)(((u128)VP * X + V[j]) % n);
        XP = (u64)((u128)XP * X % n);
    }
    p->V = VP; p->X = XP;
    return 0;
}

static int fast_ok(u64 n)
{
    int d = 0;
    for (u64 t = n; t; t /= g_b) d++;
    return n >= 1 && n < FAST_MAXN && d + 1 < g_npw;
}

static u64 residue(u64 n, int nth, void *(*part)(void *))
{
    u64 bpow[70];
    bpow[0] = 1 % n;
    for (int i = 1; i < 70; i++) bpow[i] = (u64)((u128)bpow[i - 1] * g_b % n);
    if ((u64)nth > n) nth = (int)n;
    part_t *P = calloc(nth, sizeof *P);
    pthread_t *th = calloc(nth, sizeof *th);
    for (int i = 0; i < nth; i++) {
        P[i].n = n; P[i].bpow = bpow;
        P[i].lo = 1 + (u64)((u128)n * i / nth);
        P[i].hi = (u64)((u128)n * (i + 1) / nth);
        if (nth > 1) pthread_create(&th[i], 0, part, &P[i]);
        else part(&P[i]);
    }
    if (nth > 1) for (int i = 0; i < nth; i++) pthread_join(th[i], 0);
    u64 V = 0, X = 1 % n;                   // join the parts in string order
    for (int i = 0; i < nth; i++) {
        if (g_left) V = (u64)(((u128)P[i].V * X + V) % n);
        else V = (u64)(((u128)V * P[i].X + P[i].V) % n);
        X = (u64)((u128)X * P[i].X % n);
    }
    free(P); free(th);
    return V;
}

// ---- self-tests

static u64 rng(u64 *s)                        // splitmix64
{
    u64 z = (*s += 0x9e3779b97f4a7c15ull);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
    return z ^ (z >> 31);
}

static int test_mma(u64 count)               // the ranges -v uses: a, c < 25n, b < n
{
    u64 s = 20261102, bad = 0;
    for (u64 i = 0; i < count; i++) {
        int bits = 1 + (int)(rng(&s) % 43);
        u64 n = (1ull << (bits - 1)) | (rng(&s) & ((1ull << (bits - 1)) - 1));
        if (i % 8 == 1) n = FAST_MAXN - 1 - (rng(&s) & 0xffff);
        u64 a = rng(&s) % (25 * n), b = rng(&s) % n, c = rng(&s) % (25 * n);
        if (i % 4 == 2) { a = 25 * n - 1 - (a & 3); b = n - 1; c = 25 * n - 1; }
        const modn_t M = { n, 1.0 / (double)n };
        u64 want = (u64)(((u128)a * b + c) % n), got = mma(a, b, c, &M);
        if (got != want && bad++ < 5)
            printf("mma mismatch: n=%llu a=%llu b=%llu c=%llu: %llu, want %llu\n",
                   (ull)n, (ull)a, (ull)b, (ull)c, (ull)got, (ull)want);
    }
    printf("mma: %llu cases, %llu mismatches\n", (ull)count, (ull)bad);
    return bad != 0;
}

static int test_words(const char *fam, u64 lo, u64 hi)   // k up from lo, then down from hi-1
{
    wstate_t st;
    u64 bad = 0;
    for (int down = 0; down < 2; down++) {
        winit(&st, down ? hi - 1 : lo);
        for (u64 i = lo; i < hi; i++) {
            u64 k = down ? hi - 1 - (i - lo) : i;
            int len;
            u64 w = word_exact(k, &len);
            if ((w != st.w || len != wlen(&st) || st.k != k) && bad++ < 5)
                printf("word mismatch k=%llu (%s): %llu/%d, want %llu/%d\n", (ull)k, down ? "down" : "up",
                       (ull)st.w, wlen(&st), (ull)w, len);
            if (i + 1 < hi) { if (down) wprev(&st); else wnext(&st); }
        }
    }
    printf("words %s base %d [%llu, %llu): %llu mismatches\n", fam, g_b, (ull)lo, (ull)hi, (ull)bad);
    return bad != 0;
}

int main(int argc, char **argv)
{
    if (argc == 3 && !strcmp(argv[1], "-m")) return test_mma(strtoull(argv[2], 0, 0));
    if (argc < 5 || strlen(argv[1]) != 2 || !strchr("LR", argv[1][0]) || !strchr("nkd", argv[1][1])) {
        fprintf(stderr, "usage: %s Ln|Rn|Lk|Rk|Ld|Rd BASE LO HI\n       %s FAM BASE -v|-V N [THREADS]\n"
                "       %s FAM BASE -r|-w LO HI\n       %s -m COUNT\n", argv[0], argv[0], argv[0], argv[0]);
        return 1;
    }
    g_left = argv[1][0] == 'L';
    g_rev = argv[1][1] != 'n';
    g_drop = argv[1][1] == 'd';
    g_b = atoi(argv[2]);
    g_pw[0] = 1;
    for (g_npw = 1; g_npw < 70 && g_pw[g_npw - 1] <= UINT64_MAX / (u64)g_b; g_npw++)
        g_pw[g_npw] = g_pw[g_npw - 1] * (u64)g_b;
    if (!strcmp(argv[3], "-v") || !strcmp(argv[3], "-V")) {
        u64 n = strtoull(argv[4], 0, 0);
        int nth = argc > 5 ? atoi(argv[5]) : (int)sysconf(_SC_NPROCESSORS_ONLN);
        int fast = argv[3][1] == 'v' && fast_ok(n);
        printf("%llu %llu\n", (ull)n, (ull)residue(n, nth < 1 ? 1 : nth, fast ? run_part_fast : run_part));
        return 0;
    }
    u64 lo = strtoull(argv[4], 0, 0), hi = argc > 5 ? strtoull(argv[5], 0, 0) : 0;
    if (!strcmp(argv[3], "-r")) {
        for (u64 n = lo ? lo : 1; n < hi; n++) {
            if (!fast_ok(n)) { fprintf(stderr, "-r: n = %llu is beyond the fast path\n", (ull)n); return 1; }
            printf("%llu %llu\n", (ull)n, (ull)residue(n, 1, run_part_fast));
        }
        return 0;
    }
    if (!strcmp(argv[3], "-w")) return test_words(argv[1], lo ? lo : 1, hi);
    lo = strtoull(argv[3], 0, 0); hi = strtoull(argv[4], 0, 0);
    for (u64 n = lo ? lo : 1; n < hi; n++) {  // the plainest form: word() for each k
        u64 V = 0, X = 1 % n, bpow[70];
        bpow[0] = 1 % n;
        for (int i = 1; i < 70; i++) bpow[i] = (u64)((u128)bpow[i - 1] * g_b % n);
        for (u64 k = 1; k <= n; k++) {
            int len;
            u64 val = word(k, n, &len);
            if (g_left) V = (u64)(((u128)val * X + V) % n);
            else V = (u64)(((u128)V * bpow[len] + val) % n);
            X = (u64)((u128)X * bpow[len] % n);
        }
        printf("%llu %llu\n", (ull)n, (ull)V);
    }
    return 0;
}
