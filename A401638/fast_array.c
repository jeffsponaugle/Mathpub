// A401638 "Full Array", parallel per-layer version (no cross-layer state).
//
// Same coloring as full_array.c, using one fact from Ali Sada's notes: the last cell of
// a column in layer m is the mirror partner of its first cell, so it is a label born in
// layer m. A label can therefore be a last cell only in its birth layer (bitlength m):
//   everLast(y) (before layer n)  <=>  y == 0 (the seed), or bitlength(y) = m < n and
//                                      y is the largest m-bit word with its run multiset.
// That is checked directly from y's bits, so layers and columns are independent.
//
// A column (partition of n) is generated without sorting: its words starting with 0,
// in increasing order, then the complements of those words in reverse order. The run
// enforces strictly increasing words in each column and 2^n words in total, so a wrong
// generator would be caught.
//
// Checks per cell (x = label-1):
//   Orange  <=>  x in A175021 (x >= 1 not the least positive integer with its run multiset)
//   label x+1 of the form 4^a(8b+7)  =>  Orange
//
// usage: ./fast_array nmin nmax [column-stats-file]
//   column-stats-file lines: n c minLabel size orange greenRows   (same as full_array.c)
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef uint64_t u64;
static int N;           // current layer
static int PREFIX = 2;  // positions fixed per subtask (splits big columns)

// ---------- run-multiset tests on plain binary ----------
// runs of x's plain binary (MSB first, first run is 1s); returns count
static inline int plain_runs(u64 x, int m, uint8_t *r) {
    int k = 0, pos = m, bit = 1;
    while (pos > 0) {
        u64 t = x << (64 - pos);           // remaining bits, shifted to the high end
        if (bit) t = ~t;
        int len = t ? __builtin_clzll(t) : 64;
        if (len > pos) len = pos;
        r[k++] = (uint8_t)len; pos -= len; bit ^= 1;
    }
    return k;
}
// is r[0..k) the greedy arrangement alternating max,min,max,... (startMax=1) or min,max,... (startMax=0)?
static inline int is_greedy(const uint8_t *r, int k, int startMax) {
    // quick reject: the first run must be the extreme value
    for (int i = 1; i < k; i++) if (startMax ? r[i] > r[0] : r[i] < r[0]) return 0;
    uint8_t cnt[65] = {0};
    int lo = 64, hi = 0;
    for (int i = 0; i < k; i++) { cnt[r[i]]++; if (r[i] < lo) lo = r[i]; if (r[i] > hi) hi = r[i]; }
    for (int i = 0; i < k; i++) {
        int wantMax = (i % 2 == 0) ? startMax : !startMax;
        while (!cnt[lo]) lo++;
        while (!cnt[hi]) hi--;
        int v = wantMax ? hi : lo;
        if (r[i] != v) return 0;
        cnt[v]--;
    }
    return 1;
}
static inline int bitlen(u64 x) { return x ? 64 - __builtin_clzll(x) : 0; }
// y has been the last cell of a column in a layer before N
static inline int ever_last(u64 y) {
    if (y == 0) return 1;
    int m = bitlen(y);
    if (m >= N) return 0;
    uint8_t r[64]; int k = plain_runs(y, m, r);
    return is_greedy(r, k, 1);   // largest m-bit word: longest 1-run, shortest 0-run, ...
}
// x in A175020: least positive integer with its run multiset
static inline int in_A175020(u64 x) {
    uint8_t r[64]; int k = plain_runs(x, bitlen(x), r);
    return is_greedy(r, k, 0);   // smallest: shortest 1-run, longest 0-run, ...
}
static inline int three_sq_form(u64 L) { while ((L & 3) == 0) L >>= 2; return (L & 7) == 7; }

// ---------- partitions ----------
typedef struct { int d; uint8_t v[64], c[64]; } part_t;   // distinct values ascending, counts
static part_t *parts; static long nparts, capparts;
static void gen_parts(int rem, int maxv, part_t *cur) {
    if (rem == 0) {
        if (nparts == capparts) { capparts = capparts ? 2 * capparts : 1024; parts = realloc(parts, capparts * sizeof(part_t)); }
        part_t p = *cur;   // cur holds values descending; store ascending
        for (int i = 0; i < p.d; i++) { p.v[i] = cur->v[cur->d - 1 - i]; p.c[i] = cur->c[cur->d - 1 - i]; }
        parts[nparts++] = p; return;
    }
    for (int v = (rem < maxv ? rem : maxv); v >= 1; v--)
        for (int k = 1; k * v <= rem; k++) {
            cur->v[cur->d] = v; cur->c[cur->d] = k; cur->d++;
            gen_parts(rem - k * v, v - 1, cur);
            cur->d--;
        }
}

// ---------- subtasks ----------
// A subtask = one column half + a fixed prefix of run lengths. Words of the first half
// start with 0 and ascend; the second half visits start-0 words descending and outputs
// complements (ascending).
typedef struct {
    int col, half;                 // half 0: start-0 ascending, half 1: complements
    uint8_t pre[8]; int npre;
    // results
    u64 first, last, count;
    long green, orange;            // excluding the first word (colored in the chaining pass)
    long badOrder, badA175021, bad3sq;
    long *grows; long ng, capg;    // local indices (>=1) of Green cells
} task_t;

typedef struct { task_t *t; u64 prev; int have; u64 idx; uint8_t cnt[64]; const part_t *p; } ctx_t;

static inline void visit(ctx_t *C, u64 w) {
    task_t *t = C->t;
    u64 x = t->half ? (~w & ((N == 64) ? ~0ULL : ((1ULL << N) - 1))) : w;
    if (!C->have) { t->first = x; C->have = 1; }
    else {
        if (x <= C->prev) t->badOrder++;
        int green = ever_last(C->prev);
        if (green) {
            t->green++;
            if (t->ng == t->capg) { t->capg = t->capg ? 2 * t->capg : 8; t->grows = realloc(t->grows, t->capg * sizeof(long)); }
            t->grows[t->ng++] = (long)C->idx;
        } else t->orange++;
        int orange = !green;
        if (orange != !in_A175020(x)) t->badA175021++;
        if (three_sq_form(x + 1) && !orange) t->bad3sq++;
    }
    C->prev = x; C->idx++;
}

// pos is 1-based run index; bit of run pos is (pos-1)&1 (start 0). Ascending words:
// odd pos (0-run) tries values descending, even pos (1-run) ascending. desc flips both.
static void dfs(ctx_t *C, int pos, int rem, u64 w, int desc) {
    if (rem == 0) { visit(C, w); return; }
    const part_t *p = C->p;
    int bit = (pos - 1) & 1;
    int up = (bit == 1) ^ desc;   // iterate values ascending?
    for (int ii = 0; ii < p->d; ii++) {
        int i = up ? ii : p->d - 1 - ii;
        if (!C->cnt[i]) continue;
        int len = p->v[i];
        C->cnt[i]--;
        u64 nw = (w << len) | (bit ? ((1ULL << len) - 1) : 0);
        dfs(C, pos + 1, rem - len, nw, desc);
        C->cnt[i]++;
    }
}

static task_t *tasks; static long ntasks, captasks;
static void add_task(int col, int half, const uint8_t *pre, int npre) {
    if (ntasks == captasks) { captasks = captasks ? 2 * captasks : 4096; tasks = realloc(tasks, captasks * sizeof(task_t)); }
    task_t *t = &tasks[ntasks++]; memset(t, 0, sizeof *t);
    t->col = col; t->half = half; t->npre = npre; memcpy(t->pre, pre, npre);
}
// enumerate prefixes (as indices into part values) in visiting order
static void enum_prefixes(const part_t *p, int col, int half, uint8_t *cnt, uint8_t *pre, int pos, int rem) {
    if (pos > PREFIX || rem == 0) { add_task(col, half, pre, pos - 1); return; }
    int bit = (pos - 1) & 1, up = (bit == 1) ^ half;
    for (int ii = 0; ii < p->d; ii++) {
        int i = up ? ii : p->d - 1 - ii;
        if (!cnt[i]) continue;
        cnt[i]--; pre[pos - 1] = (uint8_t)i;
        enum_prefixes(p, col, half, cnt, pre, pos + 1, rem - p->v[i]);
        cnt[i]++;
    }
}
static void run_task(task_t *t) {
    ctx_t C; memset(&C, 0, sizeof C); C.t = t; C.p = &parts[t->col];
    for (int i = 0; i < C.p->d; i++) C.cnt[i] = C.p->c[i];
    u64 w = 0; int rem = N, pos = 1;
    for (int j = 0; j < t->npre; j++, pos++) {
        int i = t->pre[j], len = C.p->v[i], bit = (pos - 1) & 1;
        C.cnt[i]--; rem -= len; w = (w << len) | (bit ? ((1ULL << len) - 1) : 0);
    }
    dfs(&C, pos, rem, w, t->half);
    t->last = C.prev; t->count = C.idx;
}

static u64 first_word(const part_t *p) {   // least start-0 word: runs alternate max,min,... with bit 0 first
    uint8_t cnt[64]; for (int i = 0; i < p->d; i++) cnt[i] = p->c[i];
    u64 w = 0; int pos = 1, lo = 0, hi = p->d - 1, rem = N;
    while (rem) {
        int bit = (pos - 1) & 1, i;
        while (!cnt[lo]) lo++;
        while (!cnt[hi]) hi--;
        i = bit ? lo : hi;
        int len = p->v[i]; cnt[i]--; rem -= len;
        w = (w << len) | (bit ? ((1ULL << len) - 1) : 0); pos++;
    }
    return w;
}

typedef struct { u64 minw; int col; } colord_t;
static int cmp_col(const void *a, const void *b) { u64 x = ((colord_t *)a)->minw, y = ((colord_t *)b)->minw; return x < y ? -1 : x > y; }
static int cmp_long(const void *a, const void *b) { long x = *(long *)a, y = *(long *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    int nmin = argc > 1 ? atoi(argv[1]) : 1, nmax = argc > 2 ? atoi(argv[2]) : nmin;
    FILE *dump = argc > 3 ? fopen(argv[3], "w") : NULL;
    if (nmax > 63) { fprintf(stderr, "n <= 63\n"); return 1; }
    int threads = 1;
#ifdef _OPENMP
    threads = omp_get_max_threads();
#endif
    printf("threads %d, prefix %d\n", threads, PREFIX);
    printf(" n  columns        Green          Orange   order-viol  Orange!=A175021  4^a(8b+7)-nonOrange  words==2^n  sec\n");
    long pk[64] = {1};   // partition numbers p(k), for A000070(n-1) = p(0)+...+p(n-1)
    for (int v = 1; v < 64; v++) for (int k = v; k < 64; k++) pk[k] += pk[k - v];
    long cumP = 0; for (int k = 0; k < nmin; k++) cumP += pk[k];
    for (N = nmin; N <= nmax; N++) {
        struct timespec t0, t1; clock_gettime(CLOCK_MONOTONIC, &t0);
        nparts = 0; part_t cur; cur.d = 0; gen_parts(N, N, &cur);
        // column order = by least word
        colord_t *co = malloc(nparts * sizeof *co);
        for (long c = 0; c < nparts; c++) { co[c].minw = first_word(&parts[c]); co[c].col = (int)c; }
        qsort(co, nparts, sizeof *co, cmp_col);
        part_t *sorted = malloc(nparts * sizeof(part_t));
        for (long c = 0; c < nparts; c++) sorted[c] = parts[co[c].col];
        memcpy(parts, sorted, nparts * sizeof(part_t)); free(sorted); free(co);

        ntasks = 0;
        long *colStart = malloc((nparts + 1) * sizeof(long));
        for (long c = 0; c < nparts; c++) {
            colStart[c] = ntasks;
            uint8_t cnt[64], pre[8];
            for (int h = 0; h < 2; h++) {
                for (int i = 0; i < parts[c].d; i++) cnt[i] = parts[c].c[i];
                enum_prefixes(&parts[c], (int)c, h, cnt, pre, 1, N);
            }
        }
        colStart[nparts] = ntasks;

#pragma omp parallel for schedule(dynamic, 1)
        for (long i = 0; i < ntasks; i++) run_task(&tasks[i]);

        // chain subtasks inside each column: color each subtask's first word from the previous subtask's last word
        long G = 0, O = 0, bo = 0, ba = 0, b3 = 0; u64 words = 0;
        for (long c = 0; c < nparts; c++) {
            long go = 0, oo = 0; u64 off = 0;
            long *rows = NULL, nr = 0, cr = 0;
            for (long i = colStart[c]; i < colStart[c + 1]; i++) {
                task_t *t = &tasks[i];
                go += t->green; oo += t->orange; bo += t->badOrder; ba += t->badA175021; b3 += t->bad3sq;
                if (i > colStart[c]) {
                    u64 prev = tasks[i - 1].last, x = t->first;
                    if (x <= prev) bo++;
                    int green = ever_last(prev);
                    if (green) { go++; if (nr == cr) { cr = cr ? 2 * cr : 8; rows = realloc(rows, cr * sizeof(long)); } rows[nr++] = (long)off; }
                    else oo++;
                    if ((!green) != !in_A175020(x)) ba++;
                    if (three_sq_form(x + 1) && green) b3++;
                } else {
                    // the column's first cell is Blue; it must be the least positive integer with its runs (or 0)
                    if (t->first != 0 && !in_A175020(t->first)) ba++;
                }
                for (long j = 0; j < t->ng; j++) {
                    if (nr == cr) { cr = cr ? 2 * cr : 8; rows = realloc(rows, cr * sizeof(long)); }
                    rows[nr++] = (long)off + t->grows[j];
                }
                off += t->count; free(t->grows);
            }
            G += go; O += oo; words += off;
            if (dump) {
                qsort(rows, nr, sizeof(long), cmp_long);
                fprintf(dump, "%d %ld %llu %llu %ld ", N, c, (unsigned long long)tasks[colStart[c]].first + 1, (unsigned long long)off, oo);
                for (long j = 0; j < nr; j++) fprintf(dump, j ? ",%ld" : "%ld", rows[j]);
                fputc('\n', dump);
            }
            free(rows);
        }
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double sec = (t1.tv_sec - t0.tv_sec) + 1e-9 * (t1.tv_nsec - t0.tv_nsec);
        int okw = (N == 64) ? 1 : words == (1ULL << N);
        printf("%2d %8ld %12ld %15ld %10ld %14ld %20ld %9s %8.1f%s\n", N, nparts, G, O, bo, ba, b3, okw ? "yes" : "NO", sec,
               G == cumP ? "" : "  (Green != A000070(n-1)!)");
        fflush(stdout); if (dump) fflush(dump);
        cumP += nparts;
        free(colStart);
    }
    if (dump) fclose(dump);
    return 0;
}
