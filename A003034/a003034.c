/*
 * a003034.c -- OEIS A003034: minimal number of ordinary lines determined by
 *              n points in the plane, not all collinear (Sylvester / Dirac-Motzkin).
 *
 * Works in the projective dual: an arrangement of n lines, not all through one
 * point; an ordinary line of the point set is a "simple point" of the
 * arrangement (a point where exactly two lines cross).  The program searches
 * exhaustively for arrangements of n PSEUDOLINES with at most T simple points.
 * Every line arrangement is a pseudoline arrangement, so "no pseudoline
 * arrangement with <= T simple points" proves a(n) > T.  Arrangements that are
 * found are reported as incidence structures (up to isomorphism); whether they
 * can be drawn with straight lines has to be decided separately.
 *
 * Method (topological sweep with a face-defect budget)
 * ----------------------------------------------------
 * One line of the arrangement is put at infinity (L_inf).  The other N = n-1
 * lines become x-monotone "wires".  Wires that meet L_inf in the same point
 * form a "parallel class" (they do not meet again); the classes, read along
 * L_inf, give a cyclic composition (s_1,...,s_m) of N.  Sweeping left to right,
 * the arrangement is a sequence of crossings; a crossing reverses a block
 * [a..b] of adjacent positions whose wires are pairwise uncrossed and pairwise
 * non-parallel.
 *
 * Euler's formula on the projective plane gives (Melchior)
 *
 *      t_2 = 3 + sum_{k>=4} (k-3) t_k + sum_{faces} (sides - 3),
 *
 * so an arrangement with few simple points is nearly simplicial: with
 * w = sum (k-3) t_k and E = total face excess, t_2 <= T means E + w <= T - 3.
 * The sweep tracks, for the face currently open in each gap between adjacent
 * wires, how many vertices have touched it from above/below (c[g]).  A face
 * with left vertex, right vertex and c touches has 2 + c sides, so every touch
 * beyond the first costs one unit of E.  The search prunes as soon as
 * E + w + (number of gaps that provably must pay later) > T - 3 or t_2 > T.
 *
 * Crossings on disjoint blocks commute, so each arrangement (with its L_inf
 * and sweep direction) is generated once, as the lexicographically least word
 * of its commutation class (lowest block first).
 *
 * Symmetry: L_inf is taken to be a line with the fewest simple points (so it
 * has at most floor(2T/n) of them and every wire must end with at least as
 * many), and the cyclic composition is taken least under rotation/reflection.
 *
 * Build:  cc -O2 -o a003034 a003034.c -lpthread
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <pthread.h>
#include <unistd.h>

#define MAXW 31          /* max number of wires N = n - 1            */
#define MAXX 512         /* max number of crossings in one sweep     */
#define MAXB 256         /* max number of points of multiplicity >=3 */
#define MAXSPLIT 32      /* max split depth for work units           */

/* ------------------------------------------------------------------ */
/* configuration (read-only while a search runs)                       */
/* ------------------------------------------------------------------ */
static int g_n, g_N, g_T;
static int g_canon = 1;     /* L_inf has the fewest simple points          */
static int g_bad = 1;       /* use the "must pay later" lower bound        */
static int g_simple = 0;    /* test mode: 2-fold crossings only            */
static int g_nolimit = 0;   /* test mode: no pruning, filter t2<=T at end  */
static int g_allcomps = 0;  /* test mode: all compositions, not only least */
static int g_noclass = 0;   /* count sweeps only, no canonical forms       */
static int g_split = 0;     /* split depth for work units                  */
static int g_onecomp = 0;   /* run a single composition (test mode)        */
static int g_onecsz[MAXW + 2], g_onem;

/* ------------------------------------------------------------------ */
/* incidence structures and their canonical form                       */
/* ------------------------------------------------------------------ */
typedef struct { int n, nb, t2; uint32_t blk[MAXB]; } PLS;

static inline uint64_t mix64(uint64_t h, uint64_t v)
{
    h ^= v; h *= 0x9E3779B97F4A7C15ULL; h ^= h >> 29;
    h *= 0xBF58476D1CE4E5B9ULL; h ^= h >> 32;
    return h;
}
static void sort64(uint64_t *a, int n)
{
    int i, j;
    for (i = 1; i < n; i++) { uint64_t v = a[i]; for (j = i; j > 0 && a[j - 1] > v; j--) a[j] = a[j - 1]; a[j] = v; }
}
static void sort32(uint32_t *a, int n)
{
    int i, j;
    for (i = 1; i < n; i++) { uint32_t v = a[i]; for (j = i; j > 0 && a[j - 1] > v; j--) a[j] = a[j - 1]; a[j] = v; }
}
static int ndistinct(const int *col, int n)
{
    uint32_t seen = 0; int p, c = 0;
    for (p = 0; p < n; p++) if (!(seen >> col[p] & 1)) { seen |= 1u << col[p]; c++; }
    return c;
}

/* colour refinement; colours are cell start indices; returns #cells */
static int pls_refine(const PLS *P, int *col)
{
    int n = P->n, nb = P->nb, i, j, p, q, prev, ncol;
    uint64_t bs[MAXB], ps[32], tmp[MAXB > 32 ? MAXB : 32];
    int newcol[32];
    prev = ndistinct(col, n);
    for (;;) {
        for (i = 0; i < nb; i++) {
            int k = 0; uint64_t h;
            for (p = 0; p < n; p++) if (P->blk[i] >> p & 1) tmp[k++] = (uint64_t)col[p];
            sort64(tmp, k);
            h = 0x1234567ULL + (uint64_t)k;
            for (j = 0; j < k; j++) h = mix64(h, tmp[j]);
            bs[i] = h;
        }
        for (p = 0; p < n; p++) {
            int k = 0; uint64_t h;
            for (i = 0; i < nb; i++) if (P->blk[i] >> p & 1) tmp[k++] = bs[i];
            sort64(tmp, k);
            h = mix64(0xABCDEFULL, (uint64_t)col[p]);
            for (j = 0; j < k; j++) h = mix64(h, tmp[j]);
            ps[p] = h;
        }
        for (p = 0; p < n; p++) {
            int c = 0;
            for (q = 0; q < n; q++)
                if (col[q] < col[p] || (col[q] == col[p] && ps[q] < ps[p])) c++;
            newcol[p] = c;
        }
        memcpy(col, newcol, n * sizeof(int));
        ncol = ndistinct(col, n);
        if (ncol == prev) break;
        prev = ncol;
    }
    return ncol;
}

static void pls_canon_rec(const PLS *P, int *col, uint32_t *best, int *have)
{
    int n = P->n, nb = P->nb, p, q, i, c, bestc = -1;
    int cnt[32];
    int ncol = pls_refine(P, col);
    if (ncol == n) {
        uint32_t cand[MAXB];
        for (i = 0; i < nb; i++) {
            uint32_t m = 0;
            for (p = 0; p < n; p++) if (P->blk[i] >> p & 1) m |= 1u << col[p];
            cand[i] = m;
        }
        sort32(cand, nb);
        if (*have) {
            for (i = 0; i < nb; i++) if (cand[i] != best[i]) break;
            if (i == nb || cand[i] > best[i]) return;
        }
        memcpy(best, cand, nb * sizeof(uint32_t));
        *have = 1;
        return;
    }
    memset(cnt, 0, sizeof cnt);
    for (p = 0; p < n; p++) cnt[col[p]]++;
    for (c = 0; c < n; c++) if (cnt[c] > 1 && (bestc < 0 || cnt[c] < cnt[bestc])) bestc = c;
    for (p = 0; p < n; p++) {
        int c2[32], twin = 0;
        if (col[p] != bestc) continue;
        /* twins (points lying on exactly the same blocks) are interchangeable */
        for (q = 0; q < p && !twin; q++) {
            if (col[q] != bestc) continue;
            twin = 1;
            for (i = 0; i < nb; i++)
                if ((P->blk[i] >> p & 1) != (P->blk[i] >> q & 1)) { twin = 0; break; }
        }
        if (twin) continue;
        memcpy(c2, col, n * sizeof(int));
        for (q = 0; q < n; q++) if (q != p && col[q] == bestc) c2[q] = bestc + 1;
        pls_canon_rec(P, c2, best, have);
    }
}

static void pls_canon(PLS *P)
{
    int col[32], have = 0;
    uint32_t best[MAXB];
    memset(col, 0, sizeof col);
    pls_canon_rec(P, col, best, &have);
    memcpy(P->blk, best, P->nb * sizeof(uint32_t));
}

/* ------------------------------------------------------------------ */
/* table of isomorphism classes found                                  */
/* ------------------------------------------------------------------ */
typedef struct Cls { struct Cls *next; uint64_t count; PLS p; } Cls;
#define CTAB (1 << 16)
static Cls *g_ctab[CTAB];
static int g_nclasses;
static pthread_mutex_t g_mu = PTHREAD_MUTEX_INITIALIZER;

static void class_add(const PLS *P, uint64_t count)   /* caller holds g_mu */
{
    uint64_t h = mix64((uint64_t)P->n, (uint64_t)P->nb);
    int i;
    Cls *e;
    for (i = 0; i < P->nb; i++) h = mix64(h, P->blk[i]);
    h &= CTAB - 1;
    for (e = g_ctab[h]; e; e = e->next)
        if (e->p.n == P->n && e->p.nb == P->nb && !memcmp(e->p.blk, P->blk, P->nb * sizeof(uint32_t))) {
            e->count += count;
            return;
        }
    e = malloc(sizeof *e);
    if (!e) { fprintf(stderr, "out of memory\n"); exit(2); }
    e->p = *P; e->count = count; e->next = g_ctab[h]; g_ctab[h] = e;
    g_nclasses++;
}
static void class_clear(void)
{
    int i;
    for (i = 0; i < CTAB; i++) {
        Cls *e = g_ctab[i];
        while (e) { Cls *nx = e->next; free(e); e = nx; }
        g_ctab[i] = NULL;
    }
    g_nclasses = 0;
}
static int cls_cmp(const void *x, const void *y)
{
    const Cls *a = *(Cls *const *)x, *b = *(Cls *const *)y;
    int i;
    if (a->p.t2 != b->p.t2) return a->p.t2 - b->p.t2;
    if (a->p.nb != b->p.nb) return a->p.nb - b->p.nb;
    for (i = 0; i < a->p.nb; i++)
        if (a->p.blk[i] != b->p.blk[i]) return a->p.blk[i] < b->p.blk[i] ? -1 : 1;
    return 0;
}
static Cls **class_sorted(void)
{
    Cls **v = malloc((g_nclasses + 1) * sizeof *v), *e;
    int i, k = 0;
    for (i = 0; i < CTAB; i++) for (e = g_ctab[i]; e; e = e->next) v[k++] = e;
    qsort(v, k, sizeof *v, cls_cmp);
    return v;
}
static void class_print(FILE *f, const Cls *e)
{
    int cnt[33], i, p, k;
    memset(cnt, 0, sizeof cnt);
    for (i = 0; i < e->p.nb; i++) cnt[__builtin_popcount(e->p.blk[i])]++;
    fprintf(f, "  t2=%d", e->p.t2);
    for (k = 3; k <= 32; k++) if (cnt[k]) fprintf(f, " t%d=%d", k, cnt[k]);
    fprintf(f, "  sweeps=%llu  blocks:", (unsigned long long)e->count);
    for (i = 0; i < e->p.nb; i++) {
        int first = 1;
        fprintf(f, " {");
        for (p = 0; p < e->p.n; p++) if (e->p.blk[i] >> p & 1) { fprintf(f, "%s%d", first ? "" : ",", p); first = 0; }
        fprintf(f, "}");
    }
    fprintf(f, "\n");
}

/* ------------------------------------------------------------------ */
/* work units (prefixes of sweeps handed to the worker threads)        */
/* ------------------------------------------------------------------ */
/* The master cuts the search tree at the split depth; each node there is an
   initial unit ("root").  When a worker has spent g_ulimit nodes on a unit it
   stops entering new subtrees: each one it would enter next (while the prefix
   is at most MAXSPLIT moves long) is appended to the queue as a unit of its
   own, and the worker only finishes what it is in the middle of.  This keeps
   all threads busy even when a few subtrees are huge, and no work is repeated.
   Every tree node is counted exactly once whatever the limit and thread
   count, so node totals are reproducible.  The log and resume work per root:
   a root is done when all units descending from it are. */
typedef struct {
    int m, len;
    int root;                       /* initial unit this one descends from       */
    unsigned char csz[MAXW + 2];
    unsigned char a[MAXSPLIT], b[MAXSPLIT];
} Unit;
static Unit *g_units;
static int g_nunits, g_capunits;
static int g_nroots;                /* number of initial units                   */
static unsigned char *g_done;       /* root finished (this run or a resumed one) */
static int *g_pending;              /* per root: units not yet finished          */
static uint64_t *g_rnodes, *g_rsweeps;   /* per root: nodes and sweeps so far    */
static int g_next;                  /* next unit to hand out                     */
static int g_active;                /* workers busy with a unit                  */
static int g_finished;              /* queue empty and nobody busy               */
static pthread_cond_t g_cv = PTHREAD_COND_INITIALIZER;
static uint64_t g_ulimit = 50000000ULL;  /* node limit per unit (0 = no limit)   */
static uint64_t g_resplits;         /* units that were split further             */
static uint64_t g_nodes, g_sweeps;  /* totals                                    */
static int g_units_done;            /* roots finished                            */
static FILE *g_log;
static double g_lastflush;
static int g_part_i = 0, g_part_k = 1;
static double now(void);

/* ------------------------------------------------------------------ */
/* search state                                                         */
/* ------------------------------------------------------------------ */
typedef struct {
    int N, T, rmin, m;
    int csz[MAXW + 2];       /* class sizes s_1..s_m                      */
    int cls[MAXW + 2];       /* class of wire id 1..N                     */
    int need[MAXW + 2];      /* wires each wire must cross                */
    int pi[MAXW + 2];        /* pi[pos] = wire id, pos 1..N bottom to top */
    int c[MAXW + 2];         /* touch count of the open face in gap 0..N  */
    int last[MAXW + 2];      /* time of last crossing using position p    */
    int wsimple[MAXW + 2];   /* simple points on wire so far              */
    int wcross[MAXW + 2];    /* wires crossed so far                      */
    int t2, w, E, depth;
    int split, flen;         /* split depth (master) / forced prefix len  */
    unsigned char fa[MAXSPLIT], fb[MAXSPLIT];
    unsigned char ma[MAXX], mb[MAXX];        /* moves on the current path */
    int xk[MAXX];
    unsigned char xw[MAXX][MAXW + 1];        /* wires of each crossing    */
    uint64_t nodes, sweeps;
    uint64_t limit;          /* node limit of the unit (0 = none)                 */
    int exporting;           /* limit was hit: hand all further subtrees back     */
    int worker;              /* 1 in a worker thread, 0 in the master             */
    int root;                /* root of the unit being worked on                  */
    PLS *sbuf; int nsbuf, capsbuf;           /* classes found, not yet merged */
} S;

/* the current node becomes a unit of its own (master: an initial unit;
   worker: a descendant of the unit it is splitting) */
static void add_unit(S *s)
{
    Unit *u;
    int i;
    if (s->depth > MAXSPLIT) { fprintf(stderr, "split too deep\n"); exit(2); }
    if (s->worker) pthread_mutex_lock(&g_mu);
    if (g_nunits == g_capunits) {
        g_capunits = g_capunits ? 2 * g_capunits : 1024;
        g_units = realloc(g_units, (size_t)g_capunits * sizeof *g_units);
        if (!g_units) { fprintf(stderr, "out of memory\n"); exit(2); }
    }
    u = &g_units[g_nunits];
    u->m = s->m; u->len = s->depth;
    u->root = s->worker ? s->root : g_nunits;
    for (i = 1; i <= s->m; i++) u->csz[i] = (unsigned char)s->csz[i];
    for (i = 0; i < s->depth; i++) { u->a[i] = s->ma[i]; u->b[i] = s->mb[i]; }
    g_nunits++;
    if (s->worker) {
        g_pending[u->root]++;
        pthread_cond_signal(&g_cv);
        pthread_mutex_unlock(&g_mu);
    }
}

static void terminal(S *s)
{
    int N = s->N, g, i, j, base;
    int Eend = s->E;
    PLS *P;
    for (g = 1; g < N; g++) {
        int u = s->pi[g], v = s->pi[g + 1];
        if (s->cls[u] != s->cls[v]) {
            if (s->c[g] >= 1) Eend++;       /* face ends on an edge of L_inf: 3 + c sides */
        } else {
            if (s->c[g] < 1) { fprintf(stderr, "BUG: empty strip\n"); exit(2); }
        }
    }
    if (s->c[0] < 1 || s->c[N] < 1) { fprintf(stderr, "BUG: outer face\n"); exit(2); }
    if (!g_simple && Eend != s->t2 - 3 - s->w) {
        fprintf(stderr, "BUG: Euler identity fails: E=%d t2=%d w=%d\n", Eend, s->t2, s->w);
        exit(2);
    }
    if (s->t2 > s->T) return;
    if (g_canon) {
        int u;
        for (u = 1; u <= N; u++) if (s->wsimple[u] < s->rmin) return;
    }
    s->sweeps++;
    if (g_noclass) return;
    if (s->nsbuf == s->capsbuf) {
        s->capsbuf = s->capsbuf ? 2 * s->capsbuf : 16;
        s->sbuf = realloc(s->sbuf, s->capsbuf * sizeof *s->sbuf);
        if (!s->sbuf) { fprintf(stderr, "out of memory\n"); exit(2); }
    }
    P = &s->sbuf[s->nsbuf++];
    P->n = N + 1; P->nb = 0; P->t2 = s->t2;
    base = 1;
    for (i = 1; i <= s->m; i++) {
        if (s->csz[i] >= 2) {
            uint32_t msk = 1u;                       /* L_inf is point 0 */
            for (j = 0; j < s->csz[i]; j++) msk |= 1u << (base + j);
            P->blk[P->nb++] = msk;
        }
        base += s->csz[i];
    }
    for (i = 0; i < s->depth; i++) {
        if (s->xk[i] >= 3) {
            uint32_t msk = 0;
            for (j = 0; j < s->xk[i]; j++) msk |= 1u << s->xw[i][j];
            if (P->nb >= MAXB) { fprintf(stderr, "too many blocks\n"); exit(2); }
            P->blk[P->nb++] = msk;
        }
    }
    pls_canon(P);
}

static void dfs(S *s)
{
    int N = s->N, g, p, a, b;
    int x[MAXW + 2], suf[MAXW + 3];
    int any = 0, forced;

    for (g = 1; g < N; g++) {
        int u = s->pi[g], v = s->pi[g + 1];
        x[g] = (u < v) && (s->cls[u] != s->cls[v]);
        any |= x[g];
    }
    if (!any) { if (s->depth >= s->flen) s->nodes++; terminal(s); return; }
    if (s->depth == s->split) { add_unit(s); return; }
    forced = s->depth < s->flen;
    if (!forced) {
        /* over the unit's node limit: every further subtree becomes a unit of its own */
        if (s->exporting && s->depth > s->flen && s->depth <= MAXSPLIT) { add_unit(s); return; }
        s->nodes++;
        if (s->limit && s->nodes > s->limit) s->exporting = 1;
    }

    suf[N + 1] = 0;
    for (p = N; p >= 1; p--) suf[p] = suf[p + 1] > s->last[p] ? suf[p + 1] : s->last[p];

    for (a = 1; a < N; a++) {
        int A;
        if (!x[a]) continue;
        A = s->last[a];
        for (b = a + 1; b <= N && x[b - 1]; b++) {
            int k = b - a + 1;
            int sv_t2, sv_w, sv_E, sv_ca, sv_cb;
            int sv_c[MAXW + 1], sv_last[MAXW + 1];
            int i, j, ok = 1;

            if (g_simple && k > 2) break;
            if (s->last[b] > A) A = s->last[b];
            if (suf[b + 1] > A) continue;       /* not the least word of its class */
            if (forced && (a != s->fa[s->depth] || b != s->fb[s->depth])) continue;

            /* ---- apply ---- */
            sv_t2 = s->t2; sv_w = s->w; sv_E = s->E;
            sv_ca = s->c[a - 1]; sv_cb = s->c[b];
            if (k == 2) s->t2++;
            if (k >= 4) s->w += k - 3;
            if (s->c[a - 1] >= 1) s->E++;
            s->c[a - 1]++;
            if (s->c[b] >= 1) s->E++;
            s->c[b]++;
            for (i = a; i < b; i++) { sv_c[i - a] = s->c[i]; s->c[i] = 0; }
            for (i = a; i <= b; i++) { sv_last[i - a] = s->last[i]; s->last[i] = s->depth + 1; }
            s->xk[s->depth] = k;
            s->ma[s->depth] = (unsigned char)a; s->mb[s->depth] = (unsigned char)b;
            for (i = a; i <= b; i++) {
                int u = s->pi[i];
                s->xw[s->depth][i - a] = (unsigned char)u;
                s->wcross[u] += k - 1;
                if (k == 2) s->wsimple[u]++;
            }
            for (i = a, j = b; i < j; i++, j--) { int t = s->pi[i]; s->pi[i] = s->pi[j]; s->pi[j] = t; }

            /* ---- prune ---- */
            if (!g_nolimit) {
                if (s->t2 > s->T || s->E + s->w + 3 > s->T) ok = 0;
                if (ok && g_bad) {
                    int bad = 0;
                    for (g = 1; g < N; g++) {
                        int u, v;
                        if (s->c[g] < 1) continue;
                        u = s->pi[g]; v = s->pi[g + 1];
                        if (u > v) bad++;                         /* crossed pair: face must pay */
                        else if (s->cls[u] == s->cls[v]) {        /* parallel pair: frozen       */
                            if (s->wcross[u] < s->need[u] || s->wcross[v] < s->need[v]) bad++;
                        }
                    }
                    if (s->E + s->w + bad + 3 > s->T) ok = 0;
                }
                if (ok && g_canon) {
                    for (i = a; i <= b; i++) {
                        int u = s->pi[i];
                        if (s->wcross[u] == s->need[u] && s->wsimple[u] < s->rmin) { ok = 0; break; }
                    }
                }
            }
            if (ok) {
                s->depth++;
                dfs(s);
                s->depth--;
            }

            /* ---- undo ---- */
            for (i = a, j = b; i < j; i++, j--) { int t = s->pi[i]; s->pi[i] = s->pi[j]; s->pi[j] = t; }
            for (i = a; i <= b; i++) {
                int u = s->pi[i];
                s->wcross[u] -= k - 1;
                if (k == 2) s->wsimple[u]--;
            }
            for (i = a; i <= b; i++) s->last[i] = sv_last[i - a];
            for (i = a; i < b; i++) s->c[i] = sv_c[i - a];
            s->c[a - 1] = sv_ca; s->c[b] = sv_cb;
            s->t2 = sv_t2; s->w = sv_w; s->E = sv_E;
        }
    }
}

/* set up the initial state for the composition in s->csz[1..m]; returns 0
   if the composition alone already exceeds the budget */
static int init_comp(S *s)
{
    int N = s->N, i, j, u = 1, ones = 0;
    s->t2 = 0; s->w = 0; s->E = 0; s->depth = 0;
    for (i = 1; i <= s->m; i++) {
        for (j = 0; j < s->csz[i]; j++, u++) {
            s->cls[u] = i;
            s->need[u] = N - s->csz[i];
            s->wsimple[u] = (s->csz[i] == 1);
            s->wcross[u] = 0;
        }
        if (s->csz[i] == 1) { s->t2++; ones++; }
        if (s->csz[i] >= 3) s->w += s->csz[i] - 2;
    }
    s->rmin = ones;
    for (i = 1; i <= N; i++) { s->pi[i] = i; s->last[i] = 0; }
    s->c[0] = s->c[N] = 0;
    for (i = 1; i < N; i++) s->c[i] = (s->cls[i] != s->cls[i + 1]);
    if (!g_nolimit && (s->t2 > s->T || s->w + 3 > s->T)) return 0;
    return 1;
}

/* is the cyclic composition csz[1..m] least among its rotations/reflections? */
static int is_canonical_comp(const int *csz, int m)
{
    int r, i, dir;
    for (dir = 0; dir < 2; dir++)
        for (r = 0; r < m; r++) {
            for (i = 0; i < m; i++) {
                int j = dir ? ((r - i) % m + m) % m : (r + i) % m;
                int d = csz[1 + j] - csz[1 + i];
                if (d < 0) return 0;
                if (d > 0) break;
            }
        }
    return 1;
}

static void gen_comp(S *s, int left, int m, int maxones, int ones)
{
    int k;
    if (left == 0) {
        if (m < 2) return;                    /* m = 1 is the pencil */
        s->m = m;
        if (!g_allcomps && !is_canonical_comp(s->csz, m)) return;
        if (init_comp(s)) dfs(s);
        return;
    }
    for (k = 1; k <= left; k++) {
        if (k == 1 && ones + 1 > maxones) continue;
        s->csz[m + 1] = k;
        gen_comp(s, left - k, m + 1, maxones, ones + (k == 1));
    }
}

/* merge a state's buffered classes into the global table (caller holds g_mu) */
static void flush_classes(S *s, int unit)
{
    int i, j;
    for (i = 0; i < s->nsbuf; i++) {
        class_add(&s->sbuf[i], 1);
        if (g_log) {
            fprintf(g_log, "S %d %d %d %d", unit, s->sbuf[i].n, s->sbuf[i].t2, s->sbuf[i].nb);
            for (j = 0; j < s->sbuf[i].nb; j++) fprintf(g_log, " %x", s->sbuf[i].blk[j]);
            fprintf(g_log, "\n");
        }
    }
    s->nsbuf = 0;
}

static void *worker(void *arg)
{
    S *s = calloc(1, sizeof *s);
    (void)arg;
    if (!s) { fprintf(stderr, "out of memory\n"); exit(2); }
    s->N = g_N; s->T = g_T; s->worker = 1;
    for (;;) {
        Unit u;
        int i, was_split = 0;

        /* take the next unit, or wait for one, or stop when all is done */
        pthread_mutex_lock(&g_mu);
        for (;;) {
            while (g_next < g_nunits &&
                   (g_done[g_units[g_next].root] || g_units[g_next].root % g_part_k != g_part_i)) g_next++;
            if (g_next < g_nunits) break;
            if (g_active == 0) { g_finished = 1; pthread_cond_broadcast(&g_cv); break; }
            pthread_cond_wait(&g_cv, &g_mu);
        }
        if (g_next >= g_nunits) { pthread_mutex_unlock(&g_mu); break; }
        u = g_units[g_next++];          /* copy: the array may move when units are added */
        g_active++;
        pthread_mutex_unlock(&g_mu);

        s->m = u.m;
        for (i = 1; i <= u.m; i++) s->csz[i] = u.csz[i];
        s->flen = u.len;
        for (i = 0; i < u.len; i++) { s->fa[i] = u.a[i]; s->fb[i] = u.b[i]; }
        s->root = u.root;

        /* search the unit; once it has used up its node limit, the subtrees not
           yet entered (down to MAXSPLIT moves) go back to the queue as new units */
        s->nodes = 0; s->sweeps = 0; s->nsbuf = 0; s->exporting = 0; s->split = -1;
        s->limit = g_ulimit;
        if (!init_comp(s)) { fprintf(stderr, "BUG: unit composition rejected\n"); exit(2); }
        dfs(s);
        was_split = s->exporting;

        pthread_mutex_lock(&g_mu);
        flush_classes(s, u.root);
        g_nodes += s->nodes; g_sweeps += s->sweeps;
        g_rnodes[u.root] += s->nodes; g_rsweeps[u.root] += s->sweeps;
        g_resplits += was_split;
        if (--g_pending[u.root] == 0) {
            g_done[u.root] = 1; g_units_done++;
            if (g_log) {
                fprintf(g_log, "U %d %llu %llu\n", u.root, (unsigned long long)g_rnodes[u.root],
                        (unsigned long long)g_rsweeps[u.root]);
                if (now() - g_lastflush > 2.0) { fflush(g_log); g_lastflush = now(); }
            }
        }
        g_active--;
        pthread_cond_broadcast(&g_cv);
        pthread_mutex_unlock(&g_mu);
    }
    free(s->sbuf);
    free(s);
    return NULL;
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* run a full search; classes end up in the global table.  Returns #sweeps. */
static uint64_t search(int n, int T, int threads, const char *logname, int progress)
{
    S *s = calloc(1, sizeof *s);
    pthread_t *th;
    int i, maxones;
    double t0 = now(), tlast = t0;
    uint64_t resumed_nodes = 0, resumed_sweeps = 0;
    int resumed_units = 0;

    if (!s) { fprintf(stderr, "out of memory\n"); exit(2); }
    g_n = n; g_N = n - 1; g_T = T;
    g_nunits = 0; g_next = 0; g_nodes = 0; g_sweeps = 0; g_units_done = 0;
    class_clear();

    /* master: enumerate compositions and sweep prefixes up to the split depth */
    s->N = g_N; s->T = T; s->flen = 0;
    s->split = threads > 0 ? g_split : -1;
    maxones = (g_canon && !g_nolimit) ? (2 * T) / n : g_N;
    if (g_onecomp) {
        s->m = g_onem;
        for (i = 1; i <= g_onem; i++) s->csz[i] = g_onecsz[i];
        if (init_comp(s)) dfs(s);
    } else {
        gen_comp(s, g_N, 0, maxones, 0);
    }
    pthread_mutex_lock(&g_mu);
    flush_classes(s, -1);
    g_nodes += s->nodes; g_sweeps += s->sweeps;
    pthread_mutex_unlock(&g_mu);

    g_nroots = g_nunits;
    g_done = calloc(g_nroots + 1, 1);
    g_pending = malloc((g_nroots + 1) * sizeof *g_pending);
    g_rnodes = calloc(g_nroots + 1, sizeof *g_rnodes);
    g_rsweeps = calloc(g_nroots + 1, sizeof *g_rsweeps);
    if (!g_done || !g_pending || !g_rnodes || !g_rsweeps) { fprintf(stderr, "out of memory\n"); exit(2); }
    for (i = 0; i < g_nroots; i++) g_pending[i] = 1;
    g_active = 0; g_finished = 0; g_resplits = 0;
    if (logname) {
        /* resume: read finished units and their classes from an existing log */
        FILE *f = fopen(logname, "r");
        char hdr[256], line[8192];
        snprintf(hdr, sizeof hdr, "H n=%d T=%d canon=%d bad=%d split=%d units=%d\n", n, T, g_canon, g_bad, g_split, g_nunits);
        if (f) {
            if (!fgets(line, sizeof line, f) || strcmp(line, hdr)) {
                fprintf(stderr, "log %s was written with different parameters; refusing to resume\n", logname);
                exit(1);
            }
            /* pass 1: finished units */
            while (fgets(line, sizeof line, f)) {
                int idx; unsigned long long nd, sw;
                if (line[0] == 'U' && sscanf(line + 1, "%d %llu %llu", &idx, &nd, &sw) == 3 && idx >= 0 && idx < g_nunits && !g_done[idx]) {
                    g_done[idx] = 1; resumed_units++; resumed_nodes += nd; resumed_sweeps += sw;
                }
            }
            /* pass 2: classes of finished units only */
            rewind(f);
            while (fgets(line, sizeof line, f)) {
                if (line[0] == 'S') {
                    PLS P; int idx, pos = 0, k, j;
                    if (sscanf(line + 1, "%d %d %d %d%n", &idx, &P.n, &P.t2, &P.nb, &pos) != 4) continue;
                    if (idx < 0 || idx >= g_nunits || !g_done[idx] || P.nb > MAXB) continue;
                    for (j = 0, k = 1 + pos; j < P.nb; j++) {
                        int adv = 0; unsigned v;
                        if (sscanf(line + k, "%x%n", &v, &adv) != 1) break;
                        P.blk[j] = v; k += adv;
                    }
                    if (j == P.nb) class_add(&P, 1);
                }
            }
            fclose(f);
            g_log = fopen(logname, "a");
        } else {
            g_log = fopen(logname, "w");
            if (g_log) { fputs(hdr, g_log); fflush(g_log); }
        }
        if (!g_log) { perror(logname); exit(1); }
        g_nodes += resumed_nodes; g_sweeps += resumed_sweeps; g_units_done = resumed_units;
        if (progress && resumed_units) printf("resumed: %d of %d units already done\n", resumed_units, g_nunits);
    }
    if (progress) {
        printf("n=%d T=%d: %d work units (split depth %d, unit limit %llu nodes), %d thread(s)%s\n", n, T, g_nroots,
               g_split, (unsigned long long)g_ulimit, threads, g_part_k > 1 ? " [partial run]" : "");
        fflush(stdout);
    }

    if (threads > 0 && g_nunits > 0) {
        th = malloc(threads * sizeof *th);
        for (i = 0; i < threads; i++) pthread_create(&th[i], NULL, worker, NULL);
        if (progress) {
            /* progress monitor */
            for (;;) {
                int done, fin, queued, cls;
                uint64_t nd, rs;
                usleep(20000);
                pthread_mutex_lock(&g_mu);
                done = g_units_done; nd = g_nodes; fin = g_finished; rs = g_resplits;
                queued = g_nunits - g_next; cls = g_nclasses;
                pthread_mutex_unlock(&g_mu);
                if (now() - tlast >= 60.0) {
                    printf("  [%.0fs] units %d/%d  nodes %.3e  classes %d  (split further %llu, queued %d)\n", now() - t0,
                           done, g_nroots, (double)nd, cls, (unsigned long long)rs, queued);
                    fflush(stdout);
                    tlast = now();
                }
                if (fin) break;
            }
        }
        for (i = 0; i < threads; i++) pthread_join(th[i], NULL);
        free(th);
    }
    if (g_log) { fclose(g_log); g_log = NULL; }
    free(g_done); g_done = NULL;
    free(g_pending); g_pending = NULL;
    free(g_rnodes); g_rnodes = NULL;
    free(g_rsweeps); g_rsweeps = NULL;
    free(s->sbuf); free(s);
    return g_sweeps;
}

/* ------------------------------------------------------------------ */
/* self test                                                            */
/* ------------------------------------------------------------------ */
static int selftest(int level)
{
    /* A003034(3..14) */
    static const int known[] = {0, 0, 0, 3, 3, 4, 3, 3, 4, 6, 5, 6, 6, 6, 7};
    /* A006245: commutation classes of reduced words of the longest permutation of S_N */
    static const unsigned long long a006245[] = {0, 1, 1, 2, 8, 62, 908, 24698, 1232944};
    int fail = 0, nn, i;

    printf("1. sweep normal form: simple arrangements with all classes of size 1 vs A006245\n");
    for (nn = 3; nn <= (level ? 9 : 8); nn++) {
        uint64_t sw;
        g_simple = 1; g_nolimit = 1; g_canon = 0; g_noclass = 1; g_onecomp = 1; g_split = 0;
        g_onem = nn - 1;
        for (i = 1; i <= nn - 1; i++) g_onecsz[i] = 1;
        sw = search(nn, 1000, 0, NULL, 0);
        printf("   N=%d wires: %llu sweeps (expected %llu) %s\n", nn - 1, (unsigned long long)sw, a006245[nn - 1],
               sw == a006245[nn - 1] ? "ok" : "MISMATCH");
        if (sw != a006245[nn - 1]) fail = 1;
    }
    g_simple = 0; g_nolimit = 0; g_canon = 1; g_noclass = 0; g_onecomp = 0;

    printf("2. minimal number of simple points vs A003034\n");
    for (nn = 3; nn <= (level ? 14 : 13); nn++) {
        int t, found = -1;
        uint64_t tot = 0;
        double t0 = now();
        for (t = 0; t <= nn; t++) {
            uint64_t sw = search(nn, t, 0, NULL, 0);
            tot += g_nodes;
            if (sw) { found = t; break; }
        }
        printf("   n=%2d: min = %d (OEIS %d) %s   classes at the minimum: %d   nodes %llu  %.2fs\n", nn, found, known[nn],
               found == known[nn] ? "ok" : "MISMATCH", g_nclasses, (unsigned long long)tot, now() - t0);
        fflush(stdout);
        if (found != known[nn]) fail = 1;
    }

    printf("3. pruned search vs exhaustive enumeration of all arrangements (same classes with t2 <= T)\n");
    for (nn = 2 * 4; nn <= 2 * (level ? 9 : 8) + 1; nn++) {
        /* each n twice: a tight budget T = a(n)+2, then T = 99 (every arrangement).
           With T = 99 the classes are all orientable simple rank-3 matroids on n
           points: 2, 4, 9, 22 (= 23 - Fano), 65 (= 68 - 3), 365 for n = 4..9. */
        static const int orientable[] = {0, 0, 0, 1, 2, 4, 9, 22, 65, 365};
        int all = nn & 1, T, na, nb2, same = 1;
        Cls **va, **vb;
        nn >>= 1;
        T = all ? 99 : known[nn] + 2;
        PLS *copy;
        double t0 = now();
        uint64_t swa, swb, nda, ndb;
        g_canon = 1; g_bad = 1; g_nolimit = 0; g_allcomps = 0;
        swa = search(nn, T, 0, NULL, 0); nda = g_nodes;
        na = g_nclasses; va = class_sorted();
        copy = malloc((na + 1) * sizeof *copy);
        for (i = 0; i < na; i++) copy[i] = va[i]->p;
        free(va);
        g_canon = 0; g_bad = 0; g_nolimit = 1; g_allcomps = 1;
        swb = search(nn, T, 0, NULL, 0); ndb = g_nodes;
        nb2 = g_nclasses; vb = class_sorted();
        if (na != nb2) same = 0;
        for (i = 0; same && i < na; i++)
            if (copy[i].nb != vb[i]->p.nb || copy[i].t2 != vb[i]->p.t2 ||
                memcmp(copy[i].blk, vb[i]->p.blk, copy[i].nb * sizeof(uint32_t))) same = 0;
        printf("   n=%d T=%d: pruned %d classes (%llu sweeps, %llu nodes); exhaustive %d classes (%llu sweeps, %llu nodes) %s  %.2fs\n",
               nn, T, na, (unsigned long long)swa, (unsigned long long)nda, nb2, (unsigned long long)swb,
               (unsigned long long)ndb, same ? "ok" : "MISMATCH", now() - t0);
        fflush(stdout);
        if (!same) fail = 1;
        if (all && nb2 != orientable[nn]) {
            printf("   n=%d: %d orientable matroids, expected %d MISMATCH\n", nn, nb2, orientable[nn]);
            fail = 1;
        }
        free(copy); free(vb);
        nn = 2 * nn + all;
    }
    g_canon = 1; g_bad = 1; g_nolimit = 0; g_allcomps = 0;
    printf(fail ? "SELFTEST FAILED\n" : "selftest passed\n");
    return fail;
}

int main(int argc, char **argv)
{
    int n = 0, T = -1, threads = 1, list = 0, i, do_selftest = 0, level = 0;
    const char *logname = NULL;

    for (i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-n") && i + 1 < argc) n = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-T") && i + 1 < argc) T = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-split") && i + 1 < argc) g_split = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-ulimit") && i + 1 < argc) g_ulimit = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-log") && i + 1 < argc) logname = argv[++i];
        else if (!strcmp(argv[i], "-part") && i + 1 < argc) {
            if (sscanf(argv[++i], "%d/%d", &g_part_i, &g_part_k) != 2 || g_part_k < 1 || g_part_i < 0 || g_part_i >= g_part_k) {
                fprintf(stderr, "bad -part i/k\n"); return 1;
            }
        }
        else if (!strcmp(argv[i], "-comp") && i + 1 < argc) {
            char *p = argv[++i];
            g_onecomp = 1; g_onem = 0;
            while (*p) { g_onecsz[++g_onem] = (int)strtol(p, &p, 10); if (*p == ',') p++; }
        }
        else if (!strcmp(argv[i], "-nocanon")) g_canon = 0;
        else if (!strcmp(argv[i], "-nobad")) g_bad = 0;
        else if (!strcmp(argv[i], "-nolimit")) g_nolimit = 1;
        else if (!strcmp(argv[i], "-allcomps")) g_allcomps = 1;
        else if (!strcmp(argv[i], "-noclass")) g_noclass = 1;
        else if (!strcmp(argv[i], "-list")) list = 1;
        else if (!strcmp(argv[i], "-selftest")) do_selftest = 1;
        else if (!strcmp(argv[i], "-selftest2")) { do_selftest = 1; level = 1; }
        else {
            fprintf(stderr,
                "usage: %s -n <lines> -T <max simple points> [-t threads] [-split depth] [-ulimit nodes] [-log file] [-part i/k] [-list]\n"
                "       %s -selftest | -selftest2\n"
                "test switches: -nocanon -nobad -nolimit -allcomps -noclass -comp s1,s2,...\n", argv[0], argv[0]);
            return 1;
        }
    }
    if (do_selftest) return selftest(level);
    if (n < 3 || n > MAXW + 1 || T < 0) { fprintf(stderr, "need -n (3..%d) and -T\n", MAXW + 1); return 1; }
    if (threads < 1) threads = 1;
    if (g_split == 0 && (threads > 1 || logname)) g_split = 8;
    if (g_split > MAXSPLIT) g_split = MAXSPLIT;
    {
        double t0 = now();
        uint64_t sw = search(n, T, threads, logname, 1);
        Cls **v = class_sorted();
        int minT = 1 << 30;
        for (i = 0; i < g_nclasses; i++) if (v[i]->p.t2 < minT) minT = v[i]->p.t2;
        printf("n=%d T=%d: sweeps found %llu, isomorphism classes %d, nodes %llu, %.1fs\n", n, T,
               (unsigned long long)sw, g_nclasses, (unsigned long long)g_nodes, now() - t0);
        if (g_part_k > 1) printf("NOTE: partial run (-part %d/%d): only that share of the work units was searched\n", g_part_i, g_part_k);
        if (g_nclasses) {
            printf("smallest number of simple points found: %d\n", minT);
            if (list) for (i = 0; i < g_nclasses; i++) class_print(stdout, v[i]);
        } else if (g_part_k == 1 && !g_noclass) {
            printf("no arrangement of %d pseudolines has <= %d simple points\n", n, T);
        }
        free(v);
    }
    return 0;
}
