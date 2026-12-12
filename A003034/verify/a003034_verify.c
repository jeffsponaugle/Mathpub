/*
 * a003034_verify.c -- second, independent exhaustive search behind the lower
 * bounds for OEIS A003034 (fewest ordinary lines of n points, not all collinear;
 * dually: fewest simple points of an arrangement of n lines).
 *
 * Written without looking at a003034.c.  Everything it claims is about
 * arrangements of n PSEUDOLINES in the real projective plane (n simple closed
 * curves, every two crossing exactly once, not all through one point); every
 * line arrangement is one.  For given n and T it finds every arrangement with
 * at most T simple points (t_2 <= T) and lists them up to isomorphism of the
 * incidence structure (the points of multiplicity >= 3, each as a set of lines).
 *
 * METHOD (one line of the arrangement itself is put at infinity).
 *
 *   Frame.  Pick a line L of the arrangement and a point O on L that is not a
 *   vertex.  Removing L leaves an affine picture of the other m = n-1 lines
 *   ("wires"); wires through the same point of L are parallel and never meet,
 *   wires through different points of L cross exactly once.  With O as the
 *   vertical direction every wire runs from left to right.  The relation "left
 *   of, on a common wire" between crossing points has no directed cycle (take
 *   a cycle enclosing the fewest faces: no wire of it can enter the enclosed
 *   region, so it turns the same way at every corner; a left turn from wire a
 *   onto wire b means b starts below a on the left, so going round the cycle
 *   the starting heights would decrease for ever).  So the picture is a wiring
 *   diagram: start with the wires ordered top to bottom by their point on L
 *   (classes C_1 .. C_r in the order of the points along L starting at O;
 *   parallel wires keep their order for ever), then repeatedly take a block of
 *   adjacent wires whose classes are strictly increasing from top to bottom
 *   (= pairwise not yet crossed, pairwise not parallel) and reverse it.  A
 *   block of k wires is a point of multiplicity k.  At the end the classes are
 *   in reverse order.  Conversely every such sequence is an arrangement.
 *   So the state is just the sequence of class labels by position.
 *
 *   One sequence per picture.  Two consecutive moves on disjoint blocks commute;
 *   a sequence is kept only if no move lies entirely above the move before it
 *   (this is "always do the topmost available crossing").  Exactly one ordering
 *   of each picture survives.
 *
 *   Fewer frames.  (a) The cyclic sequence of class sizes around L is only
 *   defined up to rotation (choice of O) and reflection, and all of them are
 *   frames of the same arrangement, so only one representative of each
 *   dihedral orbit is searched.  (b) L is taken to be a line with the largest
 *   value of an additive "key" (default: the number of simple points on the
 *   line); a branch dies as soon as some wire has a larger key than L.  Every
 *   arrangement has such a line, so nothing is lost.
 *
 *   Bound.  Euler's formula on the projective plane gives
 *        t_2 = 3 + sum_{k>=4} (k-3) t_k + sum_{faces} (sides - 3).
 *   The right-hand side ("excess") is tracked exactly: every gap between two
 *   adjacent wires is a face that is opened by a crossing (or by L on the far
 *   left), collects vertices on its upper and lower side, and is closed by a
 *   crossing (or by L on the far right).  A branch dies when the simple points
 *   so far exceed T or when 3 + (excess already unavoidable) exceeds T.
 *   At every completed arrangement the identity t_2 = 3 + excess is asserted,
 *   which checks the whole face bookkeeping.
 *
 *   Optional extra bounds (off by default; -fast switches all of them on).  Each
 *   is explained where it is implemented:
 *     -parity  a wire with an odd number of crossings left needs a point of even
 *              multiplicity; with Euler this bounds t_2 from below (child()).
 *     -runs    a run of >= 4 wires that could all cross now costs one unit of
 *     -frozen  excess; so does a run of 3 that the sweep has passed (run_cost()).
 *     -live    wires the sweep has passed that can never be reached again
 *              (left_behind_ok()); independent of the budget.
 *     -done    faces next to a finished wire (gapcom()).
 *     -pairs   enough crossings left for the simple points Euler needs (child()).
 *   The self test runs all 48 combinations against complete enumerations.
 *
 * Results are grouped by a canonical form of the incidence structure
 * (colour refinement + individualisation, exact comparison).
 *
 * Build:  cc -O2 -Wall -o a003034_verify a003034_verify.c -lpthread
 * Usage:  see usage() below, or run without arguments.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#include <stdatomic.h>
#include <time.h>
#include <unistd.h>

#define MAXW    24                      /* most wires (n - 1)                       */
#define MAXL    (MAXW + 1)              /* most lines                               */
#define MAXDEP  (MAXW * (MAXW - 1) / 2 + 2)   /* most crossings in one diagram      */
#define MAXBLK  (MAXDEP + MAXW)         /* most points of multiplicity >= 3         */
#define MAXSPLIT 16                     /* largest split depth                      */

#define DIE(...) do { fprintf(stderr, "FATAL: " __VA_ARGS__); fprintf(stderr, "\n"); exit(2); } while (0)

/* ------------------------------------------------------------------ options */
static int N;                 /* number of pseudolines                              */
static int M;                 /* number of wires = N - 1                            */
static int TMAX;              /* search for t_2 <= TMAX                             */
static int EB;                /* excess budget = TMAX - 3                           */
static int WT[MAXL + 2];      /* key weight of a point of multiplicity k on a line  */
static int opt_w2 = 1, opt_w3 = 0, opt_w4 = 0;  /* key = w2*#simple + w3*#triple + w4*sum(k-3) */
static int opt_lexmax = 0;    /* dihedral representative: lexicographically largest */
static int opt_maxblock = MAXL;   /* largest block allowed (self test: 2)           */
static int opt_parity = 0;    /* extra bound: parity of the crossings left on each wire */
static int opt_runs = 0;      /* extra bound: long runs of closable faces           */
static int opt_frozen = 0;    /* extra bound: runs of 3 wires left behind by the sweep */
static int opt_live = 0;      /* dead-end test: wires left behind that can never be reached again */
static int opt_done = 0;      /* extra bound: faces next to a finished wire         */
static int opt_pairs = 0;     /* extra bound: enough crossings left for the simple points Euler needs */
static int opt_nocanon = 0;   /* keep every ordering of commuting moves (testing)   */
static int opt_allrot = 0;    /* search every rotation/reflection (testing)         */
static int opt_threads = 1;
static int opt_split = -1;   /* user's choice, -1 = automatic */
static int g_split;           /* split depth in use */
static int opt_quiet = 0;
static int opt_rootstats = 0;
static int opt_parti = 0, opt_partk = 1;      /* -part i/k: only the work units with index = i mod k */
static uint64_t g_gen_nodes, g_gen_leaves;    /* nodes / sweeps of the generator pass (above the split depth) */
static long g_units_total;                    /* work units of the whole search (all parts) */

/* ------------------------------------------------------------------ state   */
typedef struct {
    int8_t cls[MAXW];         /* class of the wire at each position (top = 0)       */
    int8_t wid[MAXW];         /* wire id at each position                           */
    int8_t cnt[MAXW];         /* vertices so far of the open face in gap g (between positions g, g+1) */
    int8_t com[MAXW];         /* excess that face is already sure to end with       */
    int8_t rem[MAXW];         /* by wire id: wires it still has to cross            */
    int8_t key[MAXW];         /* by wire id: key of the points on it so far         */
    int16_t e;                /* lower bound for the final excess                   */
    int16_t s;                /* simple points so far (those on L included)         */
    int16_t pairs;            /* pairs of wires that still have to cross            */
    int8_t vtop, vbot;        /* vertices so far on the upper / lower envelope      */
    int8_t comtop, combot;    /* committed excess of the top / bottom face          */
    int8_t lastTop;           /* top position of the previous block                 */
    int8_t r;                 /* number of classes                                  */
    int8_t kappa;             /* key of L                                           */
    int8_t odd;               /* wires with an odd number of crossings left         */
    uint32_t firstmask;       /* wire ids that are the first (topmost) of their class */
    uint32_t lastmask;        /* wire ids that are the last of their class          */
} State;

typedef struct {
    int r;
    int8_t sz[MAXW];
} Root;

static Root *roots;
static int nroots;

/* a unit of work: a root and the first few moves */
typedef struct {
    uint32_t root;
    uint8_t depth;
    uint8_t mv[2 * MAXSPLIT];
} Unit;

static Unit *units;           /* the units of this run (with -part: of this part only) */
static long nunits, capunits;

/* a subtree that a busy thread has handed to the waiting threads (see share_work()):
 * a root and all the moves down to the top of the subtree */
typedef struct {
    uint32_t root;
    uint16_t depth;
    uint8_t mv[2 * MAXDEP];
} Gift;

static Gift *gifts;           /* stack, guarded by gift_mx                          */
static long ngifts, capgifts;
static pthread_mutex_t gift_mx = PTHREAD_MUTEX_INITIALIZER;
static atomic_long g_ngifts;  /* = ngifts, readable without the lock                */
static atomic_int g_idle;     /* threads that have run out of units and are waiting for gifts */
static atomic_int g_active;   /* threads that are searching a unit or a gift, or are about to take a unit */
static atomic_int g_exited;   /* threads that have finished                         */
static atomic_long g_given;   /* gifts made in this run (statistics)                */

/* per thread */
typedef struct {
    uint64_t nodes, leaves;
    uint32_t path[MAXDEP];    /* block masks (0 for simple crossings) along the current path */
    uint8_t mvp[MAXDEP], mvq[MAXDEP];
    const State *stk[MAXDEP]; /* the state at each depth of the current path        */
    uint8_t cut[MAXDEP];      /* 1: the moves after the current one at this depth were given away */
    int base;                 /* depth of the top of the unit or gift being searched */
    int root;
    int gen;                  /* 1: generating units, stop at split depth           */
    int tid;
    /* labelled structures found by this thread, with canonical form and count */
    uint32_t *arena; size_t arena_len, arena_cap;
    uint32_t *htab; size_t hcap, hcount;
} Ctx;

/* ------------------------------------------------------------------ classes */
typedef struct {
    int nb;
    int t2;
    int prof[MAXL + 1];
    uint32_t *canon;          /* canonical block list (sorted masks)                */
    uint32_t *first;          /* the block list as first found (frame labelling)    */
    uint64_t count;           /* how many sweeps gave this class                    */
} Class;

static Class *classes;
static int nclasses, capclasses;
static pthread_mutex_t class_mx = PTHREAD_MUTEX_INITIALIZER;
static atomic_ullong g_nodes, g_leaves;
static atomic_long g_next, g_done;
static int g_enum_blocksizes = 0;   /* self test: count leaves only */
static uint64_t *rootnodes;         /* per root node counts (stats) */

/* ------------------------------------------------------------------ incidence structure: canonical form */
typedef struct {
    int n, nb;
    uint32_t b[MAXBLK];
} Inc;

static inline uint64_t mix64(uint64_t x)
{
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static void sort_u64(uint64_t *a, int n)
{
    for (int i = 1; i < n; i++) {
        uint64_t v = a[i]; int j = i;
        while (j > 0 && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
        a[j] = v;
    }
}

static void sort_u32(uint32_t *a, int n)
{
    for (int i = 1; i < n; i++) {
        uint32_t v = a[i]; int j = i;
        while (j > 0 && a[j - 1] > v) { a[j] = a[j - 1]; j--; }
        a[j] = v;
    }
}

/* Refine an ordered colouring col[0..n-1] (colours 0..nc-1) until stable.
 * Only label-independent data is used, so isomorphic inputs give
 * corresponding outputs.  Returns the number of colours. */
static int refine(const Inc *I, int *col, int nc)
{
    int n = I->n;
    uint64_t bs[MAXBLK], ls[MAXL], tmp[MAXBLK > MAXL ? MAXBLK : MAXL];
    for (;;) {
        for (int j = 0; j < I->nb; j++) {
            int c = 0;
            for (int v = 0; v < n; v++) if (I->b[j] >> v & 1) tmp[c++] = (uint64_t)col[v];
            sort_u64(tmp, c);
            uint64_t h = mix64((uint64_t)c);
            for (int i = 0; i < c; i++) h = mix64(h ^ (tmp[i] + 0x51ed270b));
            bs[j] = h;
        }
        for (int v = 0; v < n; v++) {
            int c = 0;
            for (int j = 0; j < I->nb; j++) if (I->b[j] >> v & 1) tmp[c++] = bs[j];
            sort_u64(tmp, c);
            uint64_t h = mix64(0x1234567 + (uint64_t)c);
            for (int i = 0; i < c; i++) h = mix64(h ^ tmp[i]);
            ls[v] = h;
        }
        /* new colour = rank of (old colour, signature) */
        int ord[MAXL];
        for (int v = 0; v < n; v++) ord[v] = v;
        for (int i = 1; i < n; i++) {
            int v = ord[i], j = i;
            while (j > 0 && (col[ord[j - 1]] > col[v] || (col[ord[j - 1]] == col[v] && ls[ord[j - 1]] > ls[v]))) {
                ord[j] = ord[j - 1]; j--;
            }
            ord[j] = v;
        }
        int ncol[MAXL], k = -1;
        for (int i = 0; i < n; i++) {
            int v = ord[i];
            if (i == 0 || col[v] != col[ord[i - 1]] || ls[v] != ls[ord[i - 1]]) k++;
            ncol[v] = k;
        }
        k++;
        for (int v = 0; v < n; v++) col[v] = ncol[v];
        if (k == nc) return nc;
        nc = k;
    }
}

/* is the transposition (u v) an automorphism? */
static int twins(const Inc *I, int u, int v)
{
    uint32_t a[MAXBLK], b[MAXBLK]; int na = 0, nb = 0;
    uint32_t mu = 1u << u, mv = 1u << v;
    for (int j = 0; j < I->nb; j++) {
        uint32_t x = I->b[j];
        if ((x & mu) && !(x & mv)) a[na++] = x ^ mu;
        else if ((x & mv) && !(x & mu)) b[nb++] = x ^ mv;
    }
    if (na != nb) return 0;
    sort_u32(a, na); sort_u32(b, nb);
    return memcmp(a, b, na * sizeof(uint32_t)) == 0;
}

static void canon_rec(const Inc *I, const int *col, int nc, uint32_t *best, int *have)
{
    int n = I->n;
    if (nc == n) {
        uint32_t cur[MAXBLK];
        for (int j = 0; j < I->nb; j++) {
            uint32_t x = 0;
            for (int v = 0; v < n; v++) if (I->b[j] >> v & 1) x |= 1u << col[v];
            cur[j] = x;
        }
        sort_u32(cur, I->nb);
        if (!*have || memcmp(cur, best, I->nb * sizeof(uint32_t)) < 0) {
            memcpy(best, cur, I->nb * sizeof(uint32_t));
            *have = 1;
        }
        return;
    }
    /* first colour class with more than one line */
    int size[MAXL];
    memset(size, 0, sizeof size);
    for (int v = 0; v < n; v++) size[col[v]]++;
    int c = 0;
    while (size[c] == 1) c++;
    int tried[MAXL], nt = 0;
    for (int v = 0; v < n; v++) {
        if (col[v] != c) continue;
        int skip = 0;
        for (int i = 0; i < nt && !skip; i++) if (twins(I, tried[i], v)) skip = 1;
        if (skip) continue;
        tried[nt++] = v;
        int ncol[MAXL];
        for (int u = 0; u < n; u++) ncol[u] = col[u] + (col[u] > c || (col[u] == c && u != v));
        int k = refine(I, ncol, nc + 1);
        canon_rec(I, ncol, k, best, have);
    }
}

/* canonical block list of I into out[0..nb-1] */
static void canon_form(const Inc *I, uint32_t *out)
{
    int col[MAXL];
    for (int v = 0; v < I->n; v++) col[v] = 0;
    int nc = refine(I, col, 1);
    int have = 0;
    canon_rec(I, col, nc, out, &have);
}

/* ------------------------------------------------------------------ class table */
static void record_class(int nb, const uint32_t *first, const uint32_t *canon, int t2, uint64_t mult)
{
    pthread_mutex_lock(&class_mx);
    int i;
    for (i = 0; i < nclasses; i++)
        if (classes[i].nb == nb && classes[i].t2 == t2 &&
            memcmp(classes[i].canon, canon, nb * sizeof(uint32_t)) == 0) break;
    if (i == nclasses) {
        if (nclasses == capclasses) {
            capclasses = capclasses ? 2 * capclasses : 64;
            classes = realloc(classes, capclasses * sizeof(Class));
            if (!classes) DIE("out of memory");
        }
        Class *c = &classes[nclasses++];
        memset(c, 0, sizeof *c);
        c->nb = nb; c->t2 = t2;
        c->canon = malloc((nb + 1) * sizeof(uint32_t));
        c->first = malloc((nb + 1) * sizeof(uint32_t));
        memcpy(c->canon, canon, nb * sizeof(uint32_t));
        memcpy(c->first, first, nb * sizeof(uint32_t));
        c->prof[2] = t2;
        for (int j = 0; j < nb; j++) c->prof[__builtin_popcount(first[j])]++;
    }
    classes[i].count += mult;
    pthread_mutex_unlock(&class_mx);
}

/* ------------------------------------------------------------------ per-thread table of labelled structures
 * Many sweeps give the same labelled block list (in an unbudgeted run: very many), so each
 * thread keeps the lists it has seen, with their canonical form and a counter, and hands
 * them to the class table when it finishes.
 * arena record: [nb][t2][count lo][count hi][labelled masks * nb][canonical masks * nb];
 * the hash table stores (offset + 1). */
#define REC_HDR 4
static uint64_t hash_blocks(const uint32_t *b, int nb)
{
    uint64_t h = mix64((uint64_t)nb);
    for (int i = 0; i < nb; i++) h = mix64(h ^ b[i]);
    return h;
}

static void count_structure(Ctx *X, const Inc *I, int t2)
{
    int nb = I->nb;
    if (X->hcap == 0) {
        X->hcap = 1 << 12;
        X->htab = calloc(X->hcap, sizeof(uint32_t));
        X->arena_cap = 1 << 14;
        X->arena = malloc(X->arena_cap * sizeof(uint32_t));
        X->arena_len = 0;
        if (!X->htab || !X->arena) DIE("out of memory");
    }
    if (2 * (X->hcount + 1) > X->hcap) {            /* grow */
        size_t ncap = 2 * X->hcap;
        uint32_t *nt = calloc(ncap, sizeof(uint32_t));
        if (!nt) DIE("out of memory");
        for (size_t i = 0; i < X->hcap; i++) if (X->htab[i]) {
            uint32_t off = X->htab[i] - 1;
            uint64_t h = hash_blocks(X->arena + off + REC_HDR, (int)X->arena[off]);
            size_t j = h & (ncap - 1);
            while (nt[j]) j = (j + 1) & (ncap - 1);
            nt[j] = off + 1;
        }
        free(X->htab); X->htab = nt; X->hcap = ncap;
    }
    uint64_t h = hash_blocks(I->b, nb);
    size_t j = h & (X->hcap - 1);
    while (X->htab[j]) {
        uint32_t off = X->htab[j] - 1;
        if ((int)X->arena[off] == nb && memcmp(X->arena + off + REC_HDR, I->b, nb * sizeof(uint32_t)) == 0) {
            if (++X->arena[off + 2] == 0) X->arena[off + 3]++;
            return;
        }
        j = (j + 1) & (X->hcap - 1);
    }
    size_t need = REC_HDR + 2 * (size_t)nb;
    while (X->arena_len + need > X->arena_cap) {
        X->arena_cap *= 2;
        X->arena = realloc(X->arena, X->arena_cap * sizeof(uint32_t));
        if (!X->arena) DIE("out of memory");
    }
    if (X->arena_len + need >= 0xfffffff0ULL) DIE("structure table too large");
    uint32_t *rec = X->arena + X->arena_len;
    X->htab[j] = (uint32_t)X->arena_len + 1;
    rec[0] = (uint32_t)nb; rec[1] = (uint32_t)t2; rec[2] = 1; rec[3] = 0;
    memcpy(rec + REC_HDR, I->b, nb * sizeof(uint32_t));
    canon_form(I, rec + REC_HDR + nb);
    X->arena_len += need;
    X->hcount++;
}

/* hand everything this thread has seen to the class table */
static void flush_ctx(Ctx *X)
{
    for (size_t off = 0; off < X->arena_len; ) {
        uint32_t *rec = X->arena + off;
        int nb = (int)rec[0];
        record_class(nb, rec + REC_HDR, rec + REC_HDR + nb, (int)rec[1], (uint64_t)rec[2] | (uint64_t)rec[3] << 32);
        off += REC_HDR + 2 * (size_t)nb;
    }
    free(X->arena); free(X->htab);
    X->arena = NULL; X->htab = NULL; X->arena_len = X->arena_cap = 0; X->hcap = X->hcount = 0;
}

/* ------------------------------------------------------------------ search */
static inline int gapcom(int c, int a, int b, int udone, int vdone, int vfirst, int ulast)
{
    /* A face with c vertices so far between wire u of class a (above) and wire v of class b
     * (below).  How many more vertices must it get?
     *  a < b : u and v can cross right now, closing it: 1.
     *  both wires finished: it ends on L, with 1 more vertex if they are parallel
     *          (a == b), 2 if not.
     *  otherwise it gets at least one more vertex before it is closed by a crossing or
     *          ends on L: 2.
     *  (option -done) v finished and v is the first wire of its class: the face ends on L
     *          between two different classes (2 vertices on L), and before that the wire
     *          above v must change at least once (u is not finished): 3.  Same for u
     *          finished and last of its class.                                          */
    int d;
    if (a < b) d = 1;
    else if (udone && vdone) d = (a == b) ? 1 : 2;
    else if (opt_done && ((vdone && vfirst) || (udone && ulast))) d = 3;
    else d = 2;
    int x = c + d - 3;
    return x > 0 ? x : 0;
}

/* Extra excess forced by runs of wires that are ready to cross.
 *
 * A "run" is a maximal set of adjacent wires with increasing classes; all the faces between
 * its wires are closable right now with no excess beyond what is already counted.
 *
 * (-runs) A run of >= 4 wires costs one more unit: the first crossing that closes one of its
 * faces is either a point of multiplicity >= 4 (if it takes the whole run or more), or it
 * leaves a face of the run next to it, which then gets one vertex too many; a vertex added
 * to a face of the run from outside before that does the same.
 *
 * (-frozen) Let p be the top position of the previous move.  The rule that keeps one
 * ordering per picture forbids every move that lies entirely above p; and it implies that
 * the first later move that touches a wire of a run lying entirely above p (bottom
 * position b < p) must contain the positions b and b+1 (all moves in between stay below b,
 * and a move may not lie entirely above its predecessor).  So such a run of 3 wires costs
 * one unit as well: that first move either contains the whole run plus a wire below it
 * (multiplicity >= 4), or it starts inside the run and puts one vertex too many on the face
 * of the run just above it.
 *
 * No crossing can close faces of two different runs (the face between two runs cannot become
 * closable while the faces next to it stay open), so the units of different runs add up.  */
static inline int run_cost(const State *S)
{
    int cost = 0, len = 1;
    int frozen_below = opt_frozen ? S->lastTop : 0;     /* runs with bottom position < this are frozen */
    for (int i = 1; i <= M; i++) {
        if (i < M && S->cls[i] > S->cls[i - 1]) { len++; continue; }
        /* a maximal run ends at position i-1 */
        if (len >= 4 || (len == 3 && i - 1 < frozen_below)) cost++;
        len = 1;
    }
    return cost;
}

/* (-live) Dead-end test that does not involve the budget at all.
 *
 * Let p be the top position of the previous move; the wires at positions < p are "left
 * behind".  Because a move may never lie entirely above its predecessor, the first later
 * move that touches a wire at a position <= j (for any j < p) must contain the positions j
 * and j+1; so it contains the wire now at position j (which has not moved) together with a
 * wire below it.  Hence, for the bottom wire w of every maximal run of left-behind wires
 * (position j = p-1, or the next wire down has a class <= that of w):
 *   - if w is finished, no move can ever reach the wires above it: they must all be finished;
 *   - if w is not finished, it must still have a wire to cross below it (a class > its own
 *     somewhere below).
 * If this fails the sequence cannot be completed at all, whatever the budget.              */
static inline int left_behind_ok(const State *S)
{
    int p = S->lastTop;
    if (p <= 0) return 1;
    int mx = 0;                                   /* largest class below the current position */
    for (int i = M - 1; i >= p; i--) if (S->cls[i] > mx) mx = S->cls[i];
    int blocked = 0;                              /* a finished wire seen: everything above must be finished */
    for (int j = p - 1; j >= 0; j--) {
        int c = S->cls[j];
        int fin = S->rem[S->wid[j]] == 0;
        if (blocked) { if (!fin) return 0; }
        else if (fin) blocked = 1;
        else if (j == p - 1 || c >= S->cls[j + 1]) { if (mx <= c) return 0; }
        if (c > mx) mx = c;
    }
    return 1;
}

/* Try to reverse the block of positions p..q of P.  Returns 0 if the result is
 * out of budget (C is then garbage), else fills C. */
static inline int child(const State *P, State *C, int p, int q)
{
    int k = q - p + 1;
    int e = P->e, s = P->s;
    if (k == 2) { if (++s > TMAX) return 0; }
    else if (k >= 4) e += k - 3;
    int wp = P->wid[p], wq = P->wid[q];     /* wp ends at position q, wq at position p */
    int comA = 0, comB = 0, ntop = P->comtop, nbot = P->combot;
    /* The faces in the gaps p..q-1 close with cnt+1 vertices; that was exactly
     * their committed excess (they were closable), so e does not change.       */
    if (p > 0) {
        int u = P->wid[p - 1];
        comA = gapcom(P->cnt[p - 1] + 1, P->cls[p - 1], P->cls[q], P->rem[u] == 0, P->rem[wq] == k - 1,
                      P->firstmask >> wq & 1, P->lastmask >> u & 1);
        e += comA - P->com[p - 1];
    } else {
        ntop = P->vtop + (P->cls[q] != P->r);       /* (vtop+1) + [not final] - 1 */
        e += ntop - P->comtop;
    }
    if (q < M - 1) {
        int v = P->wid[q + 1];
        comB = gapcom(P->cnt[q] + 1, P->cls[p], P->cls[q + 1], P->rem[wp] == k - 1, P->rem[v] == 0,
                      P->firstmask >> v & 1, P->lastmask >> wp & 1);
        e += comB - P->com[q];
    } else {
        nbot = P->vbot + (P->cls[p] != 1);
        e += nbot - P->combot;
    }
    if (e > EB) return 0;
    int wt = WT[k];
    if (wt) for (int i = p; i <= q; i++) if (P->key[P->wid[i]] + wt > P->kappa) return 0;
    int odd = P->odd;
    if (!(k & 1)) for (int i = p; i <= q; i++) odd += (P->rem[P->wid[i]] & 1) ? -1 : 1;
    /* (option -parity) A wire with an odd number of crossings left must still pass through
     * a point of even multiplicity.  s_f future simple points cover 2 such wires each; future
     * points of multiplicity k >= 4 with total excess x_f cover at most 4 per unit of excess.
     * So odd <= 2 s_f + 4 x_f, and with t_2 = s + s_f = 3 + (final excess) >= 3 + e + x_f:
     * odd <= 2 (t_2 - s) + 4 (t_2 - 3 - e), i.e. t_2 >= (odd + 2 s + 4 e + 12) / 6.        */
    if (opt_parity && odd + 2 * s + 4 * e > 6 * TMAX - 12) return 0;
    /* (option -pairs) Euler: at least 3 + e - s more simple points are needed, and each uses
     * up one of the pairs of wires that still have to cross.                              */
    if (opt_pairs && P->pairs - k * (k - 1) / 2 < 3 + e - s) return 0;

    *C = *P;
    C->e = (int16_t)e; C->s = (int16_t)s; C->odd = (int8_t)odd;
    C->pairs = (int16_t)(P->pairs - k * (k - 1) / 2);
    C->lastTop = (int8_t)p;
    for (int i = 0; i < k; i++) {
        int w = P->wid[q - i];
        C->wid[p + i] = (int8_t)w;
        C->cls[p + i] = P->cls[q - i];
        C->rem[w] = (int8_t)(P->rem[w] - (k - 1));
        C->key[w] = (int8_t)(P->key[w] + wt);
    }
    for (int g = p; g < q; g++) { C->cnt[g] = 1; C->com[g] = 0; }
    if (p > 0) { C->cnt[p - 1]++; C->com[p - 1] = (int8_t)comA; } else { C->vtop++; C->comtop = (int8_t)ntop; }
    if (q < M - 1) { C->cnt[q]++; C->com[q] = (int8_t)comB; } else { C->vbot++; C->combot = (int8_t)nbot; }
    if ((opt_runs | opt_frozen) && EB - e < (M >> 1) && e + run_cost(C) > EB) return 0;
    if (opt_live && !left_behind_ok(C)) return 0;
    return 1;
}

static void init_state(State *S, const Root *R)
{
    memset(S, 0, sizeof *S);
    int pos = 0, kappa = 0, s = 0, e = 0;
    for (int j = 0; j < R->r; j++) {
        int mult = R->sz[j] + 1;                 /* multiplicity of the point on L */
        kappa += WT[mult];
        if (mult == 2) s++;
        if (mult >= 4) e += mult - 3;
        for (int i = 0; i < R->sz[j]; i++) {
            S->cls[pos] = (int8_t)(j + 1);
            S->wid[pos] = (int8_t)pos;
            S->rem[pos] = (int8_t)(M - R->sz[j]);
            S->key[pos] = (int8_t)WT[mult];
            if ((M - R->sz[j]) & 1) S->odd++;
            if (i == 0) S->firstmask |= 1u << pos;
            if (i == R->sz[j] - 1) S->lastmask |= 1u << pos;
            pos++;
        }
    }
    if (pos != M) DIE("bad root");
    for (int g = 0; g + 1 < M; g++) {
        S->cnt[g] = (S->cls[g] == S->cls[g + 1]) ? 1 : 2;   /* vertices on L */
        S->com[g] = (int8_t)gapcom(S->cnt[g], S->cls[g], S->cls[g + 1], 0, 0, 0, 0);
        e += S->com[g];
    }
    S->r = (int8_t)R->r;
    S->kappa = (int8_t)kappa;
    S->s = (int16_t)s;
    S->e = (int16_t)e;
    S->vtop = S->vbot = 0;
    S->comtop = S->combot = 0;                   /* 2 vertices on L, one more to come */
    S->lastTop = 0;
    int pairs = M * (M - 1) / 2;
    for (int j = 0; j < R->r; j++) pairs -= R->sz[j] * (R->sz[j] - 1) / 2;
    S->pairs = (int16_t)pairs;
}

static void leaf(Ctx *X, const State *S, int depth)
{
    X->leaves++;
    if (g_enum_blocksizes) return;
    /* Euler: t_2 = 3 + excess, exactly, for every completed arrangement */
    if (S->s != 3 + S->e)
        DIE("Euler check failed: simple %d, excess %d (root %d depth %d)", S->s, S->e, X->root, depth);
    for (int w = 0; w < M; w++) if (S->rem[w] != 0) DIE("unfinished wire at a leaf");
    if (S->s > TMAX) DIE("leaf over budget");
    Inc I;
    I.n = N; I.nb = 0;
    const Root *R = &roots[X->root];
    int pos = 0;
    for (int j = 0; j < R->r; j++) {             /* points on L: line 0 and a class */
        if (R->sz[j] >= 2) {
            uint32_t x = 1;
            for (int i = 0; i < R->sz[j]; i++) x |= 1u << (pos + i + 1);
            I.b[I.nb++] = x;
        }
        pos += R->sz[j];
    }
    for (int d = 0; d < depth; d++) if (X->path[d]) I.b[I.nb++] = X->path[d];
    /* independent count of t_2: pairs of lines not covered by a block */
    int cov = 0;
    for (int j = 0; j < I.nb; j++) { int k = __builtin_popcount(I.b[j]); cov += k * (k - 1) / 2; }
    if (N * (N - 1) / 2 - cov != S->s) DIE("pair count failed");
    sort_u32(I.b, I.nb);
    count_structure(X, &I, S->s);
}

static void add_unit(Ctx *X, int depth)
{
    /* -part: the units are numbered in the order in which the generator finds them, which
       is the same in every part; only the units of this part are kept */
    if (g_units_total++ % opt_partk != opt_parti) return;
    if (nunits == capunits) {
        capunits = capunits ? 2 * capunits : 4096;
        units = realloc(units, capunits * sizeof(Unit));
        if (!units) DIE("out of memory (units)");
    }
    Unit *u = &units[nunits++];
    u->root = (uint32_t)X->root;
    u->depth = (uint8_t)depth;
    for (int d = 0; d < depth; d++) { u->mv[2 * d] = X->mvp[d]; u->mv[2 * d + 1] = X->mvq[d]; }
}

/* Work sharing.  The units differ enormously in size, and a unit is searched by one thread;
 * without sharing, a run ends with a few threads working for a long time on the largest
 * units while all the others have nothing left to do.  So a thread that sees others
 * waiting gives away part of its own unit: at the shallowest depth d of its current path
 * where moves are still untried, it tries the remaining moves in the order of the loop in
 * dfs() and puts every one that survives child() on the gift stack, as (root, the d moves
 * of its path, that move); then it marks depth d so that its own loop there stops when it
 * comes back.  A waiting thread replays the moves of a gift exactly as it replays a unit
 * and searches the subtree.  child() depends only on the state, so the subtree is the one
 * the giving thread would have searched: every node of the search tree is still visited
 * exactly once, by some thread, and the node and sweep counts of a run do not depend on
 * the number of threads or on what was given away.                                      */
static void share_work(Ctx *X, int depth)
{
    State C;
    for (int d = X->base; d < depth; d++) {
        if (X->cut[d]) continue;
        const State *P = X->stk[d];
        int p0 = X->mvp[d], q0 = X->mvq[d];       /* the move this thread is inside of */
        int lo = opt_nocanon ? 0 : P->lastTop;
        int given = 0;
        pthread_mutex_lock(&gift_mx);
        for (int p = p0; p + 1 < M; p++) {
            if (P->cls[p] >= P->cls[p + 1]) continue;
            for (int q = (p == p0) ? q0 + 1 : p + 1; q < M && P->cls[q] > P->cls[q - 1] && q - p < opt_maxblock; q++) {
                if (q < lo) continue;
                if (!child(P, &C, p, q)) continue;
                if (ngifts == capgifts) {
                    capgifts = capgifts ? 2 * capgifts : 256;
                    gifts = realloc(gifts, capgifts * sizeof(Gift));
                    if (!gifts) DIE("out of memory (gifts)");
                }
                Gift *g = &gifts[ngifts++];
                g->root = (uint32_t)X->root;
                g->depth = (uint16_t)(d + 1);
                for (int i = 0; i < d; i++) { g->mv[2 * i] = X->mvp[i]; g->mv[2 * i + 1] = X->mvq[i]; }
                g->mv[2 * d] = (uint8_t)p; g->mv[2 * d + 1] = (uint8_t)q;
                given++;
            }
        }
        atomic_store(&g_ngifts, ngifts);
        pthread_mutex_unlock(&gift_mx);
        X->cut[d] = 1;
        if (given) { atomic_fetch_add(&g_given, given); return; }
    }
}

static void dfs(Ctx *X, const State *P, int depth)
{
    X->nodes++;
    if (P->pairs == 0) { leaf(X, P, depth); return; }
    if (X->gen) {
        if (depth == g_split) { add_unit(X, depth); return; }
    } else {
        X->stk[depth] = P; X->cut[depth] = 0;
        if ((X->nodes & 63) == 0 &&
            atomic_load_explicit(&g_idle, memory_order_relaxed) > atomic_load_explicit(&g_ngifts, memory_order_relaxed))
            share_work(X, depth);
    }
    State C;
    int lo = opt_nocanon ? 0 : P->lastTop;
    for (int p = 0; p + 1 < M; p++) {
        if (P->cls[p] >= P->cls[p + 1]) continue;
        uint32_t mask = 1u << (P->wid[p] + 1);
        for (int q = p + 1; q < M && P->cls[q] > P->cls[q - 1] && q - p < opt_maxblock; q++) {
            mask |= 1u << (P->wid[q] + 1);
            if (q < lo) continue;                 /* entirely above the previous block */
            if (!child(P, &C, p, q)) continue;
            X->path[depth] = (q - p >= 2) ? mask : 0;
            X->mvp[depth] = (uint8_t)p; X->mvq[depth] = (uint8_t)q;
            dfs(X, &C, depth + 1);
            if (X->cut[depth]) return;            /* the other moves were given away (share_work) */
        }
    }
}

/* ------------------------------------------------------------------ roots */
static int cmp_seq(const int8_t *a, const int8_t *b, int r)
{
    for (int i = 0; i < r; i++) if (a[i] != b[i]) return a[i] < b[i] ? -1 : 1;
    return 0;
}

/* is a[0..r-1] the chosen representative of its orbit under rotation/reflection? */
static int dihedral_rep(const int8_t *a, int r)
{
    int8_t b[MAXW];
    for (int rev = 0; rev < 2; rev++)
        for (int sh = 0; sh < r; sh++) {
            for (int i = 0; i < r; i++) b[i] = rev ? a[((sh - i) % r + r) % r] : a[(sh + i) % r];
            int c = cmp_seq(b, a, r);
            if (opt_lexmax ? c > 0 : c < 0) return 0;
        }
    return 1;
}

static void gen_roots_rec(int8_t *a, int r, int left)
{
    if (left == 0) {
        if (r < 2) return;                        /* all lines through one point */
        if (!opt_allrot && !dihedral_rep(a, r)) return;
        roots = realloc(roots, (nroots + 1) * sizeof(Root));
        if (!roots) DIE("out of memory");
        roots[nroots].r = r;
        memcpy(roots[nroots].sz, a, r);
        nroots++;
        return;
    }
    for (int x = 1; x <= left; x++) { a[r] = (int8_t)x; gen_roots_rec(a, r + 1, left - x); }
}

/* ------------------------------------------------------------------ driver */
static void setup(int n, int T)
{
    N = n; M = n - 1; TMAX = T; EB = T - 3;
    if (n < 3 || M > MAXW) DIE("n out of range (3..%d)", MAXW + 1);
    for (int k = 0; k <= MAXL + 1; k++) WT[k] = 0;
    WT[2] = opt_w2; WT[3] = opt_w3;
    for (int k = 4; k <= MAXL + 1; k++) WT[k] = opt_w4 * (k - 3);
    free(roots); roots = NULL; nroots = 0;
    int8_t a[MAXW];
    gen_roots_rec(a, 0, M);
    for (int i = 0; i < nclasses; i++) { free(classes[i].canon); free(classes[i].first); }
    nclasses = 0;
    nunits = 0; g_units_total = 0;
    atomic_store(&g_nodes, 0); atomic_store(&g_leaves, 0);
    atomic_store(&g_next, 0); atomic_store(&g_done, 0);
    ngifts = 0;
    atomic_store(&g_ngifts, 0); atomic_store(&g_idle, 0); atomic_store(&g_active, 0); atomic_store(&g_exited, 0);
    atomic_store(&g_given, 0);
}

/* initial state of a class-size sequence; 0 if it is out of budget before the first move */
static int root_ok(const Root *R, State *S)
{
    int kappa = 0;
    for (int j = 0; j < R->r; j++) kappa += WT[R->sz[j] + 1];
    init_state(S, R);
    if (S->s > TMAX || S->e > EB) return 0;
    /* The key of L is kept in an int8_t.  The limit is tested only for sequences within
       budget: a sequence with one very large class (sizes 19,1 for n = 21 with -key 3,0,7
       has key 122) is over the limit but also far out of budget and is never searched.
       (Until 2026-11-10 this test came before the budget test and stopped every n = 21
       run; for n <= 19 with -key 3,0,7 no sequence reaches the limit, so nothing changes
       there.) */
    if (kappa > 120) DIE("key weights too large");
    if (opt_parity && S->odd + 2 * S->s + 4 * S->e > 6 * TMAX - 12) return 0;
    if (opt_pairs && S->pairs < 3 + S->e - S->s) return 0;
    if ((opt_runs | opt_frozen) && S->e + run_cost(S) > EB) return 0;
    return 1;
}

/* Replay the moves mv[0 .. 2*depth-1] from a root and search the subtree below them.
 * counted = 1 for a unit, whose top node was already counted by the generator; 0 for a
 * gift, whose top node nobody has visited yet. */
static void search_from(Ctx *X, uint32_t root, int depth, const uint8_t *mv, int counted)
{
    State S, C;
    X->root = (int)root;
    if (!root_ok(&roots[root], &S)) DIE("unit replay: bad root");
    for (int d = 0; d < depth; d++) {
        int p = mv[2 * d], q = mv[2 * d + 1];
        uint32_t mask = 0;
        for (int t = p; t <= q; t++) mask |= 1u << (S.wid[t] + 1);
        if (!child(&S, &C, p, q)) DIE("unit replay failed");
        X->path[d] = (q - p >= 2) ? mask : 0;
        X->mvp[d] = (uint8_t)p; X->mvq[d] = (uint8_t)q;
        S = C;
    }
    X->base = depth;
    uint64_t before = X->nodes;
    dfs(X, &S, depth);
    uint64_t d = X->nodes - before - (uint64_t)counted;
    X->nodes -= (uint64_t)counted;
    atomic_fetch_add(&g_nodes, d);
    if (rootnodes) __atomic_fetch_add(&rootnodes[root], d, __ATOMIC_RELAXED);
}

/* A thread takes units while there are any, then gifts (see share_work()).  It leaves when
 * the gift stack is empty and no thread is searching: gifts are only made by threads that
 * are searching, and such a thread looks at the stack again before it leaves, so no gift
 * is left behind.  g_active is raised before a unit is taken (and under the lock when a
 * gift is taken), so a thread that finds no unit left sees every unit still in progress. */
static void *worker(void *arg)
{
    Ctx *X = arg;
    Gift *g = malloc(sizeof(Gift));
    if (!g) DIE("out of memory");
    for (;;) {
        atomic_fetch_add(&g_active, 1);
        long i = atomic_fetch_add(&g_next, 1);
        if (i < nunits) {
            const Unit *u = &units[i];
            search_from(X, u->root, u->depth, u->mv, 1);
            atomic_fetch_sub(&g_active, 1);
            atomic_fetch_add(&g_done, 1);
            continue;
        }
        atomic_fetch_sub(&g_active, 1);
        int have = 0;
        atomic_fetch_add(&g_idle, 1);
        for (;;) {
            if (atomic_load(&g_ngifts) > 0) {
                pthread_mutex_lock(&gift_mx);
                if (ngifts > 0) {
                    *g = gifts[--ngifts];
                    atomic_store(&g_ngifts, ngifts);
                    atomic_fetch_add(&g_active, 1);
                    have = 1;
                }
                pthread_mutex_unlock(&gift_mx);
                if (have) break;
            } else if (atomic_load(&g_active) == 0 && atomic_load(&g_ngifts) == 0) break;
            usleep(200);
        }
        atomic_fetch_sub(&g_idle, 1);
        if (!have) break;
        search_from(X, g->root, g->depth, g->mv, 0);
        atomic_fetch_sub(&g_active, 1);
    }
    free(g);
    atomic_fetch_add(&g_leaves, X->leaves);
    flush_ctx(X);
    atomic_fetch_add(&g_exited, 1);
    return NULL;
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int cmp_class(const void *a, const void *b)
{
    const Class *x = a, *y = b;
    if (x->t2 != y->t2) return x->t2 - y->t2;
    for (int k = MAXL; k >= 3; k--) if (x->prof[k] != y->prof[k]) return x->prof[k] - y->prof[k];
    if (x->nb != y->nb) return x->nb - y->nb;
    return memcmp(x->canon, y->canon, x->nb * sizeof(uint32_t));
}

static void print_blocks(FILE *f, const uint32_t *b, int nb)
{
    for (int j = 0; j < nb; j++) {
        fprintf(f, " {");
        int first = 1;
        for (int v = 0; v < MAXL; v++) if (b[j] >> v & 1) { fprintf(f, first ? "%d" : ",%d", v); first = 0; }
        fprintf(f, "}");
    }
}

/* run the search for (n, T); the classes are left in classes[]; returns elapsed seconds */
static double run(int n, int T, uint64_t *nodes_out, uint64_t *leaves_out)
{
    double t0 = now();
    setup(n, T);
    free(rootnodes); rootnodes = NULL;
    if (opt_rootstats) rootnodes = calloc(nroots, sizeof(uint64_t));
    /* cut the search into units (single thread); arrangements that are complete above the
     * split depth are handled right here.  Without -split the depth is raised until there
     * are enough units. */
    Ctx G;
    int live;
    long want = 2000L * opt_threads;
    if (want > 4000000) want = 4000000;
    for (g_split = opt_split >= 0 ? opt_split : 2; ; g_split++) {
        if (g_split > MAXSPLIT) g_split = MAXSPLIT;
        memset(&G, 0, sizeof G); G.gen = 1;
        nunits = 0; g_units_total = 0; live = 0;
        if (rootnodes) memset(rootnodes, 0, nroots * sizeof(uint64_t));
        for (int i = 0; i < nroots; i++) {
            State S;
            if (!root_ok(&roots[i], &S)) continue;
            live++;
            G.root = i;
            uint64_t b = G.nodes;
            dfs(&G, &S, 0);
            if (rootnodes) rootnodes[i] += G.nodes - b;
        }
        if (opt_split >= 0 || g_split == MAXSPLIT || nunits == 0 || nunits >= want) break;
        free(G.arena); free(G.htab);                 /* too few units: go one level deeper */
    }
    g_gen_nodes = G.nodes; g_gen_leaves = G.leaves;
    atomic_fetch_add(&g_nodes, G.nodes);
    atomic_fetch_add(&g_leaves, G.leaves);
    flush_ctx(&G);
    if (!opt_quiet) {
        fprintf(stderr, "n=%d T=%d: %d class-size sequences (%d within budget), %ld work units (split depth %d), %d thread(s)\n",
                n, T, nroots, live, g_units_total, g_split, opt_threads);
        if (opt_partk > 1)
            fprintf(stderr, "part %d/%d: only the %ld work units with index = %d mod %d are searched\n",
                    opt_parti, opt_partk, nunits, opt_parti, opt_partk);
    }
    int nt = opt_threads;
    pthread_t *th = malloc(nt * sizeof(pthread_t));
    Ctx *cx = calloc(nt, sizeof(Ctx));
    if (!th || !cx) DIE("out of memory");
    for (int i = 0; i < nt; i++) { cx[i].tid = i; if (pthread_create(&th[i], NULL, worker, &cx[i])) DIE("pthread_create"); }
    double last = now();
    while (atomic_load(&g_exited) < nt) {         /* until every thread has left */
        usleep(100000);
        double t = now();
        if (!opt_quiet && t - last >= 60.0) {
            last = t;
            fprintf(stderr, "  [%.0fs] units %ld/%ld  nodes %.3e  classes %d\n", t - t0,
                    atomic_load(&g_done), nunits, (double)atomic_load(&g_nodes), nclasses);
        }
    }
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    free(th); free(cx);
    if (ngifts != 0) DIE("gifts left over");
    if (!opt_quiet)
        fprintf(stderr, "  [%.0fs] done: units %ld/%ld  nodes %.3e  classes %d; %ld subtrees were handed from thread to thread\n",
                now() - t0, atomic_load(&g_done), nunits, (double)atomic_load(&g_nodes), nclasses, atomic_load(&g_given));
    qsort(classes, nclasses, sizeof(Class), cmp_class);
    if (nodes_out) *nodes_out = atomic_load(&g_nodes);
    if (leaves_out) *leaves_out = atomic_load(&g_leaves);
    return now() - t0;
}

static void report(int n, int T, uint64_t nodes, uint64_t leaves, double secs)
{
    printf("n=%d T=%d: sweeps found %llu, isomorphism classes %d, nodes %llu, %.1fs\n",
           n, T, (unsigned long long)leaves, nclasses, (unsigned long long)nodes, secs);
    if (nclasses == 0) printf("no arrangement of %d pseudolines has <= %d simple points\n", n, T);
    else printf("smallest number of simple points found: %d\n", classes[0].t2);
    for (int i = 0; i < nclasses; i++) {
        Class *c = &classes[i];
        printf("  t2=%d", c->t2);
        for (int k = 3; k <= MAXL; k++) if (c->prof[k]) printf(" t%d=%d", k, c->prof[k]);
        printf("  sweeps=%llu  blocks:", (unsigned long long)c->count);
        print_blocks(stdout, c->canon, c->nb);
        printf("\n");
    }
    /* -part: what a merge of the k parts needs (see ../cluster/merge_parts.py).  The generator
       pass is repeated in every part, so its nodes and sweeps are in every part's totals. */
    if (opt_partk > 1)
        printf("part %d/%d: work units %ld, split depth %d, generator nodes %llu, generator sweeps %llu, "
               "options key=%d,%d,%d lexmax=%d allrot=%d nocanon=%d parity=%d runs=%d frozen=%d live=%d done=%d pairs=%d\n",
               opt_parti, opt_partk, g_units_total, g_split, (unsigned long long)g_gen_nodes, (unsigned long long)g_gen_leaves,
               opt_w2, opt_w3, opt_w4, opt_lexmax, opt_allrot, opt_nocanon, opt_parity, opt_runs, opt_frozen, opt_live,
               opt_done, opt_pairs);
    if (opt_rootstats && rootnodes) {
        printf("nodes per class-size sequence:\n");
        for (int i = 0; i < nroots; i++) if (rootnodes[i]) {
            printf("  [");
            for (int j = 0; j < roots[i].r; j++) printf(j ? ",%d" : "%d", roots[i].sz[j]);
            printf("] %llu\n", (unsigned long long)rootnodes[i]);
        }
    }
}

/* summary by number of simple points (for comparing complete enumerations of small n) */
static void report_summary(int n)
{
    int maxt = n * (n - 1) / 2;
    printf("n=%d: %d classes; classes by t2:", n, nclasses);
    for (int t = 0; t <= maxt; t++) {
        int c = 0;
        for (int i = 0; i < nclasses; i++) if (classes[i].t2 == t) c++;
        if (c) printf(" %d:%d", t, c);
    }
    printf("\n");
}

/* ------------------------------------------------------------------ canonicalise block lists from a file
 * Every input line that contains '{' is read as a block list  {a,b,c} {d,e,f} ...  on the lines
 * 0..n-1 and its canonical list is printed.  Used to compare the classes of two programs. */
static int canon_file(const char *fn, int n)
{
    FILE *f = fopen(fn, "r");
    if (!f) { perror(fn); return 1; }
    static char line[1 << 16];
    while (fgets(line, sizeof line, f)) {
        if (!strchr(line, '{')) continue;
        Inc I; I.nb = 0; I.n = n;
        for (char *p = line; (p = strchr(p, '{')); ) {
            uint32_t x = 0; p++;
            while (*p && *p != '}') {
                char *end;
                int v = (int)strtol(p, &end, 10);
                if (end == p) DIE("cannot parse block list");
                p = end;
                if (v < 0 || v >= MAXL) DIE("line label out of range");
                x |= 1u << v;
                if (v + 1 > I.n) I.n = v + 1;
                if (*p == ',') p++;
            }
            if (__builtin_popcount(x) >= 3) I.b[I.nb++] = x;
        }
        uint32_t c[MAXBLK];
        int cov = 0;
        for (int j = 0; j < I.nb; j++) { int k = __builtin_popcount(I.b[j]); cov += k * (k - 1) / 2; }
        canon_form(&I, c);
        printf("n=%d t2=%d nb=%d canon:", I.n, I.n * (I.n - 1) / 2 - cov, I.nb);
        print_blocks(stdout, c, I.nb);
        printf("\n");
    }
    fclose(f);
    return 0;
}

/* ------------------------------------------------------------------ self test */
static uint32_t rng_state = 12345;
static uint32_t rnd(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 17; rng_state ^= rng_state << 5; return rng_state; }

typedef struct { int n; int *nb, *t2; uint32_t **canon; } Saved;

static Saved save_classes(void)
{
    Saved s; s.n = nclasses;
    s.nb = malloc((s.n + 1) * sizeof(int)); s.t2 = malloc((s.n + 1) * sizeof(int));
    s.canon = malloc((s.n + 1) * sizeof(uint32_t *));
    for (int i = 0; i < s.n; i++) {
        s.nb[i] = classes[i].nb; s.t2[i] = classes[i].t2;
        s.canon[i] = malloc((classes[i].nb + 1) * sizeof(uint32_t));
        memcpy(s.canon[i], classes[i].canon, classes[i].nb * sizeof(uint32_t));
    }
    return s;
}

static void free_saved(Saved *s)
{
    for (int i = 0; i < s->n; i++) free(s->canon[i]);
    free(s->canon); free(s->nb); free(s->t2);
}

/* are the classes of `a` with t2 <= T exactly the current classes with t2 <= T? */
static int same_classes(const Saved *a, int T)
{
    int na = 0, nc = 0, match = 0;
    for (int i = 0; i < a->n; i++) if (a->t2[i] <= T) na++;
    for (int i = 0; i < nclasses; i++) if (classes[i].t2 <= T) {
        nc++;
        for (int j = 0; j < a->n; j++)
            if (a->nb[j] == classes[i].nb && a->t2[j] == classes[i].t2 &&
                !memcmp(a->canon[j], classes[i].canon, a->nb[j] * sizeof(uint32_t))) { match++; break; }
    }
    return na == nc && match == nc;
}

static int selftest(int level)
{
    int bad = 0;
    int w2 = opt_w2, w3 = opt_w3, w4 = opt_w4;
    opt_quiet = 1;

    /* 1. the "one ordering per picture" rule: with every wire in a class of its own and only
     *    simple crossings, the number of sequences must be A006245(m) (reduced words of the
     *    longest permutation of m letters up to commutation = simple arrangements of m
     *    pseudolines in the plane) */
    static const uint64_t a006245[] = { 0, 1, 1, 2, 8, 62, 908, 24698, 1232944, 112018190 };
    int mmax = level >= 2 ? 9 : 8;
    printf("1. simple sweeps up to commutation vs A006245\n");
    for (int m = 2; m <= mmax; m++) {
        opt_w2 = opt_w3 = opt_w4 = 0;
        setup(m + 1, 1000);
        opt_maxblock = 2; g_enum_blocksizes = 1;
        Root R; R.r = m; for (int i = 0; i < m; i++) R.sz[i] = 1;
        State S; init_state(&S, &R);
        Ctx X; memset(&X, 0, sizeof X);
        g_split = -1;
        dfs(&X, &S, 0);
        printf("   m=%d: %llu sequences (expect %llu) %s\n", m, (unsigned long long)X.leaves,
               (unsigned long long)a006245[m], X.leaves == a006245[m] ? "ok" : "MISMATCH");
        if (X.leaves != a006245[m]) bad++;
        opt_maxblock = MAXL; g_enum_blocksizes = 0;
        opt_w2 = w2; opt_w3 = w3; opt_w4 = w4;
    }

    /* 2. canonical form: a random relabelling of a random structure has the same form */
    printf("2. canonical form under random relabelling\n");
    {
        int fails = 0;
        for (int trial = 0; trial < 3000; trial++) {
            Inc I; I.n = 6 + rnd() % 12; I.nb = 0;
            int nb = rnd() % 14;
            for (int j = 0; j < nb; j++) {
                uint32_t x = 0; int k = 3 + rnd() % 3;
                while (__builtin_popcount(x) < k) x |= 1u << (rnd() % I.n);
                int dup = 0; for (int i = 0; i < I.nb; i++) if (I.b[i] == x) dup = 1;
                if (!dup) I.b[I.nb++] = x;
            }
            int perm[MAXL];
            for (int i = 0; i < I.n; i++) perm[i] = i;
            for (int i = I.n - 1; i > 0; i--) { int j = rnd() % (i + 1); int t = perm[i]; perm[i] = perm[j]; perm[j] = t; }
            Inc J; J.n = I.n; J.nb = I.nb;
            for (int j = 0; j < I.nb; j++) {
                uint32_t x = 0;
                for (int v = 0; v < I.n; v++) if (I.b[j] >> v & 1) x |= 1u << perm[v];
                J.b[j] = x;
            }
            uint32_t c1[MAXBLK], c2[MAXBLK];
            canon_form(&I, c1); canon_form(&J, c2);
            if (memcmp(c1, c2, I.nb * sizeof(uint32_t))) fails++;
        }
        printf("   3000 trials, %d failures %s\n", fails, fails ? "MISMATCH" : "ok");
        bad += fails;
    }

    /* 3. for small n: the complete enumeration (no budget, no frame rules at all) against
     *    the same with each frame rule switched on, and against budgeted searches */
    int nfull = level >= 2 ? 9 : 8;
    printf("3. complete enumeration, n <= %d: frame rules and budgets lose nothing\n", nfull);
    for (int n = 3; n <= nfull; n++) {
        uint64_t nodes, leaves;
        int all = n * (n - 1) / 2;
        opt_w2 = opt_w3 = opt_w4 = 0; opt_allrot = 1;
        double secs = run(n, all, &nodes, &leaves);            /* reference: everything off */
        Saved ref = save_classes();
        printf("   n=%d: %d classes of incidence structures from %llu sweeps [%llu nodes, %.1fs]\n",
               n, ref.n, (unsigned long long)leaves, (unsigned long long)nodes, secs);
        opt_allrot = 0;
        int ok;
        int light = n >= 9;                 /* n = 9 (level 2): skip the variants already covered for n <= 8 */
        if (!light) {
        run(n, all, &nodes, &leaves);
        ok = same_classes(&ref, all);
        printf("        one rotation/reflection per orbit: %d classes, %llu sweeps %s\n", nclasses, (unsigned long long)leaves, ok ? "ok" : "MISMATCH");
        bad += !ok;
        opt_lexmax = 1;
        run(n, all, &nodes, &leaves);
        ok = same_classes(&ref, all);
        printf("        same, largest representative:       %d classes, %llu sweeps %s\n", nclasses, (unsigned long long)leaves, ok ? "ok" : "MISMATCH");
        bad += !ok;
        opt_lexmax = 0;
        }
        static const int keys[][3] = { {1,0,0}, {3,0,7}, {0,0,1}, {2,0,1}, {0,1,0} };
        for (int kk = 0; kk < (light ? 2 : 5); kk++) {
            opt_w2 = keys[kk][0]; opt_w3 = keys[kk][1]; opt_w4 = keys[kk][2];
            run(n, all, &nodes, &leaves);
            ok = same_classes(&ref, all);
            printf("        + L maximises key %d,%d,%d:            %d classes, %llu sweeps %s\n", opt_w2, opt_w3, opt_w4,
                   nclasses, (unsigned long long)leaves, ok ? "ok" : "MISMATCH");
            bad += !ok;
        }
        opt_w2 = w2; opt_w3 = w3; opt_w4 = w4;
        /* the same complete enumeration with the default frame rules: how many sweeps give
         * each class.  A budgeted search must find exactly the sweeps with t2 <= T, whichever
         * extra bounds are switched on (they may only cut branches without such a sweep). */
        run(n, all, &nodes, &leaves);
        uint64_t sweeps_upto[17];
        for (int T = 0; T <= 16; T++) {
            sweeps_upto[T] = 0;
            for (int i = 0; i < nclasses; i++) if (classes[i].t2 <= T) sweeps_upto[T] += classes[i].count;
        }
        uint64_t all_leaves = leaves;
        opt_live = 1;
        run(n, all, &nodes, &leaves);
        ok = same_classes(&ref, all) && leaves == all_leaves;
        printf("        dead-end test -live, no budget:      %d classes, %llu sweeps (must be %llu) %s\n", nclasses,
               (unsigned long long)leaves, (unsigned long long)all_leaves, ok ? "ok" : "MISMATCH");
        bad += !ok;
        opt_live = 0;
        /* the same with the key the big runs use (3,0,7): budgeted runs with all bounds on */
        {
            opt_w2 = 3; opt_w3 = 0; opt_w4 = 7;
            run(n, all, &nodes, &leaves);
            uint64_t upto[17];
            for (int T = 0; T <= 16; T++) {
                upto[T] = 0;
                for (int i = 0; i < nclasses; i++) if (classes[i].t2 <= T) upto[T] += classes[i].count;
            }
            int b2 = 0;
            opt_parity = opt_runs = opt_frozen = opt_done = opt_pairs = opt_live = 1;
            for (int T = 0; T <= all && T <= 16; T++) {
                run(n, T, &nodes, &leaves);
                if (!same_classes(&ref, T) || leaves != upto[T]) b2++;
            }
            opt_parity = opt_runs = opt_frozen = opt_done = opt_pairs = opt_live = 0;
            opt_w2 = w2; opt_w3 = w3; opt_w4 = w4;
            printf("        key 3,0,7 with all bounds, T = 0..16: %s\n", b2 ? "MISMATCH" : "ok");
            bad += b2;
        }
        int nbad = 0, ntested = 0, nruns = 0;
        for (int T = 0; T <= all && T <= 16; T++) {
            ntested++;
            for (int mask = 0; mask < 64; mask++) {
                opt_parity = mask & 1; opt_runs = mask >> 1 & 1; opt_done = mask >> 2 & 1; opt_pairs = mask >> 3 & 1;
                opt_frozen = mask >> 4 & 1; opt_live = mask >> 5 & 1;
                if (opt_frozen && !opt_runs) continue;
                run(n, T, &nodes, &leaves);
                nruns++;
                if (!same_classes(&ref, T) || leaves != sweeps_upto[T]) nbad++;
            }
            opt_parity = opt_runs = opt_done = opt_pairs = opt_frozen = opt_live = 0;
        }
        printf("        budgeted searches T = 0..%d, each with all 48 combinations of the extra bounds\n"
               "        (%d runs; same classes and same number of sweeps as the complete enumeration): %s\n",
               ntested - 1, nruns, nbad ? "MISMATCH" : "ok");
        bad += nbad;
        free_saved(&ref);
    }

    /* 4. minima vs A003034 */
    static const int a003034[] = { 0, 0, 0, 3, 3, 4, 3, 3, 4, 6, 5, 6, 6, 6, 7 };
    int nmin = level >= 2 ? 13 : 12;
    printf("4. smallest t2 vs A003034(n), n = 3..%d\n", nmin);
    for (int n = 3; n <= nmin; n++) {
        uint64_t nodes, leaves, nodes0, leaves0;
        int T = a003034[n];
        double secs = run(n, T, &nodes, &leaves);
        int ncl = nclasses, min = ncl ? classes[0].t2 : -1;
        double s0 = run(n, T - 1, &nodes0, &leaves0);
        int below = nclasses;
        printf("   n=%2d: min t2 = %d (expect %d), %d class(es) [%llu nodes, %.1fs]; none with t2 < %d [%llu nodes, %.1fs] %s\n",
               n, min, T, ncl, (unsigned long long)nodes, secs, T, (unsigned long long)nodes0, s0,
               (min == T && below == 0) ? "ok" : "MISMATCH");
        if (min != T || below != 0) bad++;
    }
    if (bad) printf("SELF TEST FAILED (%d)\n", bad); else printf("self test passed\n");
    return bad != 0;
}

static void usage(void)
{
    fprintf(stderr,
        "usage: a003034_verify n T [options]     all arrangements of n pseudolines with <= T simple points\n"
        "       a003034_verify -selftest | -selftest2\n"
        "       a003034_verify -canon FILE [n]   canonical form of every block list {..} {..} in FILE\n"
        "options:\n"
        "  -t K        threads (default 1)\n"
        "  -split D    depth at which the search is cut into work units\n"
        "  -part i/k   search only the work units with index = i mod k (i = 0..k-1; needs -split).  The k\n"
        "              parts together are the whole search; they can run on different machines\n"
        "  -key a,b,c  L maximises  a*#simple + b*#triple + c*sum(k-3 over points with k>=4)  (default 1,0,0; 0,0,0 = off)\n"
        "  -lexmax     use the lexicographically largest class-size sequence of each orbit (default smallest)\n"
        "  -allrot     search every rotation and reflection of the class sizes (testing)\n"
        "  -nocanon    keep every ordering of commuting moves (testing)\n"
        "  -parity     extra bound: wires with an odd number of crossings left need an even point\n"
        "  -runs       extra bound: a run of >= 4 wires with all faces closable costs one unit of excess\n"
        "  -frozen     -runs, and the same for a run of 3 wires that the sweep has left behind\n"
        "  -live       dead-end test: wires left behind by the sweep that can never be reached again\n"
        "  -done       extra bound: faces next to a finished wire that is first/last of its class\n"
        "  -pairs      extra bound: enough crossings left for the simple points that Euler requires\n"
        "  -fast       all the extra bounds (default: only the Euler bound)\n"
        "  -summary    print only the number of classes for each t2\n"
        "  -rootstats  print node counts per class-size sequence\n"
        "  -q          no progress lines\n");
}

int main(int argc, char **argv)
{
    if (argc < 2) { usage(); return 1; }
    int n = 0, T = -1, st = 0, summary = 0;
    const char *cfile = NULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-selftest")) st = 1;
        else if (!strcmp(argv[i], "-selftest2")) st = 2;
        else if (!strcmp(argv[i], "-canon") && i + 1 < argc) cfile = argv[++i];
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) opt_threads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-split") && i + 1 < argc) opt_split = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-part") && i + 1 < argc) {
            if (sscanf(argv[++i], "%d/%d", &opt_parti, &opt_partk) != 2 || opt_partk < 1 ||
                opt_parti < 0 || opt_parti >= opt_partk) { usage(); return 1; }
        }
        else if (!strcmp(argv[i], "-key") && i + 1 < argc) {
            if (sscanf(argv[++i], "%d,%d,%d", &opt_w2, &opt_w3, &opt_w4) != 3) { usage(); return 1; }
        }
        else if (!strcmp(argv[i], "-lexmax")) opt_lexmax = 1;
        else if (!strcmp(argv[i], "-allrot")) opt_allrot = 1;
        else if (!strcmp(argv[i], "-nocanon")) opt_nocanon = 1;
        else if (!strcmp(argv[i], "-parity")) opt_parity = 1;
        else if (!strcmp(argv[i], "-runs")) opt_runs = 1;
        else if (!strcmp(argv[i], "-frozen")) opt_runs = opt_frozen = 1;
        else if (!strcmp(argv[i], "-live")) opt_live = 1;
        else if (!strcmp(argv[i], "-done")) opt_done = 1;
        else if (!strcmp(argv[i], "-pairs")) opt_pairs = 1;
        else if (!strcmp(argv[i], "-fast")) opt_parity = opt_runs = opt_frozen = opt_done = opt_pairs = opt_live = 1;
        else if (!strcmp(argv[i], "-summary")) summary = 1;
        else if (!strcmp(argv[i], "-rootstats")) opt_rootstats = 1;
        else if (!strcmp(argv[i], "-q")) opt_quiet = 1;
        else if (argv[i][0] != '-' && n == 0) n = atoi(argv[i]);
        else if (argv[i][0] != '-' && T < 0) T = atoi(argv[i]);
        else { usage(); return 1; }
    }
    if (opt_threads < 1) opt_threads = 1;
    if (opt_partk > 1 && opt_split < 0) {
        fprintf(stderr, "-part needs an explicit -split: the automatic split depth depends on the number of threads,\n"
                        "and every part must cut the search into the same work units\n");
        return 1;
    }
    if (opt_nocanon && (opt_frozen || opt_live)) { fprintf(stderr, "-frozen and -live need the normal form (not with -nocanon)\n"); return 1; }
    if (cfile) return canon_file(cfile, n);
    if (st) return selftest(st);
    if (n < 3 || T < 0) { usage(); return 1; }
    uint64_t nodes, leaves;
    double secs = run(n, T, &nodes, &leaves);
    if (summary) {
        printf("n=%d T=%d: sweeps found %llu, nodes %llu, %.1fs\n", n, T, (unsigned long long)leaves, (unsigned long long)nodes, secs);
        report_summary(n);
    } else report(n, T, nodes, leaves, secs);
    return 0;
}
