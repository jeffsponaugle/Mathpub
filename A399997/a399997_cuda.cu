/*
 * a399997_cuda.cu -- GPU version of the A399997 search (see a399997.c for the math)
 * ==================================================================================
 *
 * Same search, same task list and same log format as a399997.c, so a run can be
 * split between the CPU and GPU programs (or resumed by either) and the logs are
 * combined with `a399997 summary`.  The per-task node counts are identical to the
 * CPU program's (n <= 16), which makes `a399997 summary` of a CPU and a GPU log of
 * the same partition a node-by-node cross-check.
 *
 * GPU design
 * ----------
 * One thread runs one task at a time as an explicit depth-first search.  The
 * thread's loop body does the same thing every iteration -- evaluate one position y
 * of the gap of the current node -- in one of two modes:
 *   SCAN   building the histogram H of col(y) over the gap (bound 3 of a399997.c);
 *   CHILD  trying y as the next mark: the threshold test, the lookahead test, the
 *          collision test, bound 2 for the child, then descend or go on.
 * Consecutive positions differ by one, so the differences of y with the placed
 * marks (dl = LR >> (TOP-y), dr = RM >> y) are updated by one-bit shifts.  The
 * current level lives in registers; the stack is in global memory (field-major,
 * interleaved by thread).  Kernels run a fixed number of iterations and the state
 * persists across launches, so the host can log finished tasks and solutions,
 * print progress and lower K (with -d) between launches.
 *
 * A single GPU thread is several hundred times slower than a CPU thread, and task
 * sizes are heavy-tailed (n = 17: some tasks have ~5e9 nodes), so a run would end
 * with a few threads grinding big tasks.  Threads therefore take work items, not
 * tasks: when the queue is empty and a quarter of the threads are idle, the host
 * reads back the stacks of the busy threads and turns every level into an item --
 * the node (task marks + the marks chosen below them) whose children loop resumes
 * at the level's current position.  The receiving thread rebuilds the node, redoes
 * its scan, fast-forwards the loop (removing the skipped positions from H) and goes
 * on; the host adds up the counts of a task's items and logs the task when its last
 * item is done, so the node counts stay exactly those of the CPU program.
 *
 * Bitsets have W 32-bit words (M <= 32W - 1): W = 4 for n <= 16 (default build),
 * W = 5 for n <= 18 (make W=5).  Reversed left marks use bit TOP - s, TOP = 32W - 1.
 * col(y) <= n-1 is capped at 15 in the histogram (as in a399997.c; matters only for
 * n >= 17 and only weakens the bound).  -DMINB=k sets __launch_bounds__(128, k):
 * MINB=6 fits W=4 in 80 registers without spills.
 *
 * USAGE
 *   a399997_cuda search N K [-s SPLIT] [-p i[-j]/m] [-o LOG] [-d] [-q] [-B BLOCKS] [-T THREADS] [-I ITERS]
 *   a399997_cuda selftest [NMAX]          (a(4..NMAX) and the optimal counts)
 *
 * Without nvcc the file compiles as plain C++ (g++ -x c++) into a host emulation of
 * the kernel, used to test the state machine against the CPU program.
 */
#include <errno.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <vector>
#include <map>
#include <string>
#include <algorithm>

#ifndef W
#define W 4
#endif
#define NBITS (32 * W)
#define TOP (NBITS - 1)
#define MAXM TOP
#define MAXN 20

#ifdef __CUDACC__
#define HD __host__ __device__ __forceinline__
#define DEV __device__
#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
    fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)
#else
#define HD static inline
#define DEV
#endif

/* ------------------------------------------------------------------------- */
/* W-word bitsets                                                             */
/* ------------------------------------------------------------------------- */

struct BS { uint32_t w[W]; };

HD uint32_t popc32(uint32_t x)
{
#ifdef __CUDA_ARCH__
    return __popc(x);
#else
    return (uint32_t)__builtin_popcount(x);
#endif
}
/* low 32 bits of (hi:lo) >> s, 0 <= s < 32 */
HD uint32_t fsr(uint32_t lo, uint32_t hi, int s)
{
#ifdef __CUDA_ARCH__
    return __funnelshift_r(lo, hi, s);
#else
    return s ? (lo >> s) | (hi << (32 - s)) : lo;
#endif
}
/* high 32 bits of (hi:lo) << s, 0 <= s < 32 */
HD uint32_t fsl(uint32_t lo, uint32_t hi, int s)
{
#ifdef __CUDA_ARCH__
    return __funnelshift_l(lo, hi, s);
#else
    return s ? (hi << s) | (lo >> (32 - s)) : hi;
#endif
}
HD BS bs_zero(void) { BS r; for (int i = 0; i < W; i++) r.w[i] = 0; return r; }
HD BS bs_or(BS a, BS b) { for (int i = 0; i < W; i++) a.w[i] |= b.w[i]; return a; }
HD BS bs_and(BS a, BS b) { for (int i = 0; i < W; i++) a.w[i] &= b.w[i]; return a; }
HD BS bs_andn(BS a, BS b) { for (int i = 0; i < W; i++) a.w[i] &= ~b.w[i]; return a; }
HD int bs_popc(BS a) { int s = 0; for (int i = 0; i < W; i++) s += popc32(a.w[i]); return s; }
HD int bs_any(BS a) { uint32_t s = 0; for (int i = 0; i < W; i++) s |= a.w[i]; return s != 0; }
HD BS bs_bit(int k)
{
    BS r;
    for (int i = 0; i < W; i++) r.w[i] = (i == (k >> 5)) ? (1u << (k & 31)) : 0u;
    return r;
}
HD int bs_test(BS a, int k)
{
    uint32_t v = 0;
    for (int i = 0; i < W; i++) if (i == (k >> 5)) v = a.w[i];
    return (v >> (k & 31)) & 1;
}
/* x << 1 and x >> 1 */
HD BS bs_shl1(BS a)
{
    BS r;
    for (int i = W - 1; i > 0; i--) r.w[i] = (a.w[i] << 1) | (a.w[i - 1] >> 31);
    r.w[0] = a.w[0] << 1;
    return r;
}
HD BS bs_shr1(BS a)
{
    BS r;
    for (int i = 0; i < W - 1; i++) r.w[i] = (a.w[i] >> 1) | (a.w[i + 1] << 31);
    r.w[W - 1] = a.w[W - 1] >> 1;
    return r;
}
/* variable shifts, 0 <= k < NBITS: word moves by a barrel of selects, then funnel shifts */
HD BS bs_shr(BS a, int k)
{
    int q = k >> 5, s = k & 31;
    for (int j = 1; j < W; j <<= 1) {
        if (q & j) {
            BS t;
            for (int i = 0; i < W; i++) t.w[i] = (i + j < W) ? a.w[i + j] : 0u;
            a = t;
        }
    }
    BS r;
    for (int i = 0; i < W; i++) r.w[i] = fsr(a.w[i], (i + 1 < W) ? a.w[i + 1] : 0u, s);
    return r;
}
HD BS bs_shl(BS a, int k)
{
    int q = k >> 5, s = k & 31;
    for (int j = 1; j < W; j <<= 1) {
        if (q & j) {
            BS t;
            for (int i = 0; i < W; i++) t.w[i] = (i - j >= 0) ? a.w[i - j] : 0u;
            a = t;
        }
    }
    BS r;
    for (int i = 0; i < W; i++) r.w[i] = fsl((i > 0) ? a.w[i - 1] : 0u, a.w[i], s);
    return r;
}
/* bits lo..hi inclusive (empty if hi < lo), 0 <= lo, hi <= TOP */
HD BS bs_range(int lo, int hi)
{
    BS r;
    for (int i = 0; i < W; i++) {
        int b0 = 32 * i, b1 = 32 * i + 31;
        int l = lo > b0 ? lo : b0, h = hi < b1 ? hi : b1;
        if (h < l) r.w[i] = 0;
        else {
            uint32_t m = (h - b0 == 31) ? 0xffffffffu : ((1u << (h - b0 + 1)) - 1);
            r.w[i] = m & ~((1u << (l - b0)) - 1);
        }
    }
    return r;
}
/* P | P<<1 | ... | P<<(g-1), g >= 1: doubling steps with constant shifts, then one variable shift */
HD BS bs_dilate(BS P, int g)
{
    BS D = P;
    int w = 1;
    if (g >= 2) { D = bs_or(D, bs_shl(D, 1)); w = 2; }
    if (g >= 4) { D = bs_or(D, bs_shl(D, 2)); w = 4; }
    if (g >= 8) { D = bs_or(D, bs_shl(D, 4)); w = 8; }
    if (g >= 16) { D = bs_or(D, bs_shl(D, 8)); w = 16; }
    if (g >= 32) { D = bs_or(D, bs_shl(D, 16)); w = 32; }
    if (g >= 64) { D = bs_or(D, bs_shl(D, 32)); w = 64; }
    if (NBITS > 128 && g >= 128) { D = bs_or(D, bs_shl(D, 64)); w = 128; }
    if (w < g) D = bs_or(D, bs_shl(D, g - w));
    return D;
}

/* histogram of col(y), 16 bins of 8 bits in 4 words; col is capped at 15 (only lowers the bound) */
struct Hist { uint32_t h[4]; };
HD void h_add(Hist &H, int v, int d)
{
    for (int i = 0; i < 4; i++) if (i == (v >> 2)) H.h[i] += (uint32_t)d << (8 * (v & 3));
}
HD int h_get(const Hist &H, int v)
{
    uint32_t x = 0;
    for (int i = 0; i < 4; i++) if (i == (v >> 2)) x = H.h[i];
    return (x >> (8 * (v & 3))) & 0xff;
}
/* sum of the k smallest values (k positions needed; huge if fewer exist) */
HD int h_ksmall(const Hist &H, int k)
{
    int s = 0;
    for (int i = 0; i < 4 && k > 0; i++) {
        uint32_t x = H.h[i];
        for (int j = 0; j < 4 && k > 0; j++) {
            int c = (x >> (8 * j)) & 0xff, v = 4 * i + j;
            int t = c < k ? c : k;
            s += t * v;
            k -= t;
        }
    }
    return k > 0 ? (1 << 20) : s;
}

/* ------------------------------------------------------------------------- */
/* Search state                                                               */
/* ------------------------------------------------------------------------- */

enum { MODE_SCAN = 0, MODE_CHILD = 1 };
#define FETCH_MAX 64      /* tasks a thread may start per launch */

/* per-level stack record, as 32-bit fields */
#define F_COV 0
#define F_LR (F_COV + W)
#define F_RM (F_LR + W)
#define F_H (F_RM + W)
#define F_ABCR (F_H + 4)      /* a | b<<8 | c<<16 | r<<24 */
#define F_PEMS (F_ABCR + 1)   /* pos | end<<8 | mode<<16 | left<<17 | scanmax<<24 */
#define NFIELD (F_PEMS + 1)

/* per-thread persistent scalars */
struct ThreadState {
    int d;                /* current depth (-1: idle) */
    int task;             /* task index being searched */
    int item;             /* index of the work item being searched */
    int skip;             /* >= 0: level 0 is still fast-forwarding its children loop to this position */
    uint32_t calls_lo, calls_hi, nodes_lo, nodes_hi;
};

/*
 * A work item is a task, or (after the host has split the stacks of busy threads
 * when the queue ran dry) a node below a task root: `path` holds the marks placed
 * below the task's own marks, in placement order.  resume = 0: a fresh task root;
 * 1: a node that was already counted, whose children loop resumes at `skipto`;
 * 2: a node that was already counted, searched from the start of its scan.
 */
#define MAXPATH 24
struct WorkItem {
    int32_t task;
    uint8_t plen, skipto, resume, pad;
    uint8_t path[MAXPATH];
};

struct Params {
    int n, M, K;          /* K may be lowered by the host between launches */
    int nthreads, maxdepth;
    int nitems;
    const uint8_t *tasks; /* ntasks * TSTRIDE bytes: L, len, marks... */
    int tstride;
    const WorkItem *items;/* work items in processing order */
    int *next;            /* global fetch counter */
    uint32_t *stack;      /* NFIELD * maxdepth * nthreads words */
    ThreadState *ts;
    /* finished tasks: idx, calls, nodes */
    uint32_t *done_buf;   /* 5 words per entry: idx, calls lo/hi, nodes lo/hi */
    int *done_cnt;
    int done_cap;
    /* solutions: task, R, L, mark bits */
    uint32_t *sol_buf;    /* (3 + W) words per entry */
    int *sol_cnt;
    int sol_cap;
    int *busy;            /* threads still holding work at the end of the launch */
};

/* the live level, kept in registers */
struct Live {
    BS cov, LR, RM, dl, dr;
    Hist H;
    int a, b, c, r, pos, end, mode, left, scanmax, L;
};

HD uint32_t &SW(const Params &P, int tid, int lvl, int f)
{
    return P.stack[((size_t)lvl * NFIELD + f) * P.nthreads + tid];
}

HD void save_level(const Params &P, int tid, int lvl, const Live &S)
{
    for (int i = 0; i < W; i++) {
        SW(P, tid, lvl, F_COV + i) = S.cov.w[i];
        SW(P, tid, lvl, F_LR + i) = S.LR.w[i];
        SW(P, tid, lvl, F_RM + i) = S.RM.w[i];
    }
    for (int i = 0; i < 4; i++) SW(P, tid, lvl, F_H + i) = S.H.h[i];
    SW(P, tid, lvl, F_ABCR) = (uint32_t)S.a | ((uint32_t)S.b << 8) | ((uint32_t)S.c << 16) | ((uint32_t)S.r << 24);
    SW(P, tid, lvl, F_PEMS) = (uint32_t)S.pos | ((uint32_t)S.end << 8) | ((uint32_t)S.mode << 16) |
                              ((uint32_t)S.left << 17) | ((uint32_t)S.scanmax << 24);
}
/* the dynamic part only (pos, H, mode) -- the rest of a level never changes */
HD void save_dyn(const Params &P, int tid, int lvl, const Live &S)
{
    for (int i = 0; i < 4; i++) SW(P, tid, lvl, F_H + i) = S.H.h[i];
    SW(P, tid, lvl, F_PEMS) = (uint32_t)S.pos | ((uint32_t)S.end << 8) | ((uint32_t)S.mode << 16) |
                              ((uint32_t)S.left << 17) | ((uint32_t)S.scanmax << 24);
}
HD void load_level(const Params &P, int tid, int lvl, Live &S)
{
    for (int i = 0; i < W; i++) {
        S.cov.w[i] = SW(P, tid, lvl, F_COV + i);
        S.LR.w[i] = SW(P, tid, lvl, F_LR + i);
        S.RM.w[i] = SW(P, tid, lvl, F_RM + i);
    }
    for (int i = 0; i < 4; i++) S.H.h[i] = SW(P, tid, lvl, F_H + i);
    uint32_t x = SW(P, tid, lvl, F_ABCR);
    S.a = x & 0xff; S.b = (x >> 8) & 0xff; S.c = (x >> 16) & 0xff; S.r = (x >> 24) & 0xff;
    x = SW(P, tid, lvl, F_PEMS);
    S.pos = x & 0xff; S.end = (x >> 8) & 0xff; S.mode = (x >> 16) & 1; S.left = (x >> 17) & 1;
    S.scanmax = (x >> 24) & 0xff;
    /* differences of position pos (valid for both modes) */
    S.dl = bs_shr(S.LR, TOP - S.pos);
    S.dr = bs_shr(S.RM, S.pos);
}

/* start the SCAN of a fresh node held in S (cov, LR, RM, a, b, c, r set); with known=1
   S.dl/S.dr already hold the differences of position a+1 */
HD void begin_node(Live &S, int known = 0)
{
    S.mode = MODE_SCAN;
    S.left = (S.a <= S.L - S.b);
    S.scanmax = S.b - 1;
    if (!S.left && S.b == S.L && S.scanmax > S.L - S.a) S.scanmax = S.L - S.a;   /* reflection */
    S.pos = S.a + 1;
    for (int i = 0; i < 4; i++) S.H.h[i] = 0;
    S.end = 0;
    if (!known) {
        S.dl = bs_shr(S.LR, TOP - S.pos);
        S.dr = bs_shr(S.RM, S.pos);
    }
}

DEV void record_solution(const Params &P, int task, int R, int L, BS marks)
{
#ifdef __CUDA_ARCH__
    int k = atomicAdd(P.sol_cnt, 1);
#else
    int k = (*P.sol_cnt)++;
#endif
    if (k >= P.sol_cap) return;   /* host detects overflow from the count */
    uint32_t *e = P.sol_buf + (size_t)k * (3 + W);
    e[0] = (uint32_t)task; e[1] = (uint32_t)R; e[2] = (uint32_t)L;
    for (int i = 0; i < W; i++) e[3 + i] = marks.w[i];
}

DEV void record_done(const Params &P, int task, uint64_t calls, uint64_t nodes)
{
#ifdef __CUDA_ARCH__
    int k = atomicAdd(P.done_cnt, 1);
#else
    int k = (*P.done_cnt)++;
#endif
    if (k >= P.done_cap) return;
    uint32_t *e = P.done_buf + (size_t)k * 5;
    e[0] = (uint32_t)task;
    e[1] = (uint32_t)calls; e[2] = (uint32_t)(calls >> 32);
    e[3] = (uint32_t)nodes; e[4] = (uint32_t)(nodes >> 32);
}

/* place mark x on the side given by the outside-in rule (no bounds) */
HD void replay_mark(Live &S, int x)
{
    BS dl = bs_shr(S.LR, TOP - x), dr = bs_shr(S.RM, x);
    S.c += bs_popc(bs_and(dl, dr)) + bs_popc(bs_and(bs_or(dl, dr), S.cov));
    S.cov = bs_or(S.cov, bs_or(dl, dr));
    if (S.a <= S.L - S.b) { S.LR = bs_or(S.LR, bs_bit(TOP - x)); S.a = x; }
    else { S.RM = bs_or(S.RM, bs_bit(x)); S.b = x; }
    S.r--;
}

/* rebuild the node of a work item; returns 0 if it is pruned */
HD int item_root(const Params &P, const WorkItem &it, Live &S, int K)
{
    const uint8_t *t = P.tasks + (size_t)it.task * P.tstride;
    int L = t[0], len = t[1];
    S.L = L;
    S.cov = bs_bit(L);
    S.LR = bs_bit(TOP);
    S.RM = bs_bit(L);
    S.a = 0; S.b = L; S.c = 0; S.r = P.n - 2;
    for (int i = 0; i < len; i++) replay_mark(S, t[2 + i]);
    for (int i = 0; i < it.plen; i++) replay_mark(S, it.path[i]);
    if (S.c > K || S.r < 1) return 0;
    int Kp = K - (P.M - L);
    int g = S.b - S.a - 1;
    BS off = bs_or(bs_shr(S.LR, TOP - S.a), bs_shr(S.RM, S.b));
    BS reach = bs_shl(bs_dilate(off, g), 1);
    if (bs_popc(bs_andn(bs_andn(bs_range(1, L), S.cov), reach)) > Kp) return 0;
    begin_node(S);
    return 1;
}

/*
 * Run up to `iters` iterations for thread tid.  The loop body evaluates one position.
 */
DEV void run_thread(const Params &P, int tid, int iters)
{
    ThreadState T = P.ts[tid];
    uint64_t calls = ((uint64_t)T.calls_hi << 32) | T.calls_lo;
    uint64_t nodes = ((uint64_t)T.nodes_hi << 32) | T.nodes_lo;
    const int K = P.K;   /* fixed for this launch */
    Live S;
    int d = T.d;
    if (d >= 0) {
        load_level(P, tid, d, S);
        const uint8_t *t = P.tasks + (size_t)T.task * P.tstride;
        S.L = t[0];
    }
    int Kp = 0;
    BS mask1L = bs_zero();
    if (d >= 0) { Kp = K - (P.M - S.L); mask1L = bs_range(1, S.L); }

    int fetches = 0;
    for (int it = 0; it < iters; it++) {
        if (d < 0) {
            /* fetch the next task (at most FETCH_MAX per launch, so the done buffer cannot overflow) */
            if (fetches >= FETCH_MAX) break;
            fetches++;
#ifdef __CUDA_ARCH__
            int k = atomicAdd(P.next, 1);
#else
            int k = (*P.next)++;
#endif
            if (k >= P.nitems) break;
            const WorkItem it_ = P.items[k];
            T.item = k;
            T.task = it_.task;
            calls = nodes = 0;
            T.skip = -1;
            if (!item_root(P, it_, S, K)) {
                record_done(P, T.task, 0, 0);
                continue;
            }
            d = 0;
            if (it_.resume == 0) calls++;
            if (it_.resume == 1) T.skip = it_.skipto;
            Kp = K - (P.M - S.L);
            mask1L = bs_range(1, S.L);
            save_level(P, tid, 0, S);
            continue;
        }
        const int L = S.L;
        int y = S.pos;
        if (S.mode == MODE_SCAN) {
            if (y <= S.scanmax) {
                int cc = bs_popc(bs_and(S.dl, S.dr)) + bs_popc(bs_and(bs_or(S.dl, S.dr), S.cov));
                if (cc > 15) cc = 15;
                h_add(S.H, cc, 1);
                S.pos = y + 1;
                S.dl = bs_shl1(S.dl);
                S.dr = bs_shr1(S.dr);
                continue;
            }
            /* scan finished: node-level lookahead */
            if (S.c + h_ksmall(S.H, S.r) > K) goto pop;
            S.mode = MODE_CHILD;
            if (S.left) {
                S.pos = S.a + 1; S.end = S.b - S.r;
                S.dl = bs_shr(S.LR, TOP - S.pos);
                S.dr = bs_shr(S.RM, S.pos);
            } else {
                /* the scan stopped at scanmax+1; neither scanmax+1 nor scanmax is a mark */
                S.pos = S.scanmax; S.end = S.a + S.r;
                S.dl = bs_shr1(S.dl);
                S.dr = bs_shl1(S.dr);
            }
            continue;
        }
        /* CHILD mode */
        {
            int x = y;
            if (S.left ? (x > S.end) : (x < S.end)) goto pop;
            BS dl = S.dl, dr = S.dr;
            int cc = bs_popc(bs_and(dl, dr)) + bs_popc(bs_and(bs_or(dl, dr), S.cov));
            h_add(S.H, cc > 15 ? 15 : cc, -1);
            /* advance to the next position */
            if (S.left) { S.pos = x + 1; S.dl = bs_shl1(dl); S.dr = bs_shr1(dr); }
            else { S.pos = x - 1; S.dl = bs_shr1(dl); S.dr = bs_shl1(dr); }
            if (T.skip >= 0 && d == 0) {
                /* a resumed node: these children were tried before the split */
                if (S.left ? (x < T.skip) : (x > T.skip)) continue;
                T.skip = -1;
            }
            int hi = S.left ? ((S.b - 1 > L - x) ? S.b - 1 : L - x) : ((x > L - S.a - 1) ? x : L - S.a - 1);
            if (hi < L && bs_popc(bs_andn(bs_range(hi + 1, L), S.cov)) > Kp) goto pop;
            int rest = h_ksmall(S.H, S.r - 1);
            if (S.c + rest > K) goto pop;
            nodes++;
            int nc = S.c + cc;
            if (nc + rest > K) continue;
            BS nw = bs_or(dl, dr);
            BS cov2 = bs_or(S.cov, nw);
            if (S.r == 1) {
                /* all marks placed: report (host checks orientation) */
                BS marks = bs_or(S.RM, bs_bit(x));
                for (int i = 0; i <= TOP; i++) if (bs_test(S.LR, TOP - i)) marks = bs_or(marks, bs_bit(i));
                record_solution(P, T.task, nc, L, marks);
                continue;
            }
            Live C;
            C.L = L;
            C.cov = cov2;
            C.c = nc;
            C.r = S.r - 1;
            if (S.left) { C.LR = bs_or(S.LR, bs_bit(TOP - x)); C.RM = S.RM; C.a = x; C.b = S.b; }
            else { C.LR = S.LR; C.RM = bs_or(S.RM, bs_bit(x)); C.a = S.a; C.b = x; }
            int g = C.b - C.a - 1;
            BS off = bs_or(bs_shr(C.LR, TOP - C.a), bs_shr(C.RM, C.b));
            BS reach = bs_shl(bs_dilate(off, g), 1);
            if (bs_popc(bs_andn(bs_andn(mask1L, cov2), reach)) > Kp) continue;
            /* descend; a left child scans from x+1, where the parent's advanced dl/dr
               already are (plus the new difference 1 to the mark x) */
            save_dyn(P, tid, d, S);
            d++;
            int known = 0;
            if (S.left) { C.dl = bs_or(S.dl, bs_bit(1)); C.dr = S.dr; known = 1; }
            S = C;
            begin_node(S, known);
            calls++;
            save_level(P, tid, d, S);
            continue;
        }
    pop:
        d--;
        if (d < 0) {
            record_done(P, T.task, calls, nodes);
            continue;
        }
        load_level(P, tid, d, S);
        {
            const uint8_t *t = P.tasks + (size_t)T.task * P.tstride;
            S.L = t[0];
        }
    }
    if (d >= 0) save_dyn(P, tid, d, S);
    T.d = d;
    T.calls_lo = (uint32_t)calls; T.calls_hi = (uint32_t)(calls >> 32);
    T.nodes_lo = (uint32_t)nodes; T.nodes_hi = (uint32_t)(nodes >> 32);
    P.ts[tid] = T;
    if (d >= 0) {
#ifdef __CUDA_ARCH__
        atomicAdd(P.busy, 1);
#else
        (*P.busy)++;
#endif
    }
}

#ifdef __CUDACC__
#ifndef MINB
#define MINB 1            /* __launch_bounds__ min blocks per SM (higher = fewer registers per thread) */
#endif
__global__ void __launch_bounds__(128, MINB) search_kernel(Params P, int iters)
{
    int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid < P.nthreads) run_thread(P, tid, iters);
}
#endif

/* ------------------------------------------------------------------------- */
/* Host: tasks (identical to a399997.c)                                       */
/* ------------------------------------------------------------------------- */

/* host task generation uses the W-word bitsets too, so it works for M > 127 */
struct HTask { uint8_t L, len; uint8_t m[MAXN]; };
static std::vector<HTask> tasks;

static void gen(int n, int M, int K, int L, int split, BS cov, BS LR, BS RM, int a, int b, int c, int r,
                int *path, int depth)
{
    if (depth == split) {
        HTask t;
        t.L = (uint8_t)L;
        t.len = (uint8_t)depth;
        for (int i = 0; i < depth; i++) t.m[i] = (uint8_t)path[i];
        tasks.push_back(t);
        return;
    }
    int Kp = K - (M - L);
    BS mask1L = bs_range(1, L);
    int left = (a <= L - b);
    int lo, hi, step;
    if (left) { lo = a + 1; hi = b - r; step = 1; }
    else {
        hi = b - 1;
        if (b == L && hi > L - a) hi = L - a;
        lo = a + r;
        step = -1;
    }
    for (int i = 0; i <= hi - lo; i++) {
        int x = (step > 0) ? lo + i : hi - i;
        int top = left ? ((b - 1 > L - x) ? b - 1 : L - x) : ((x > L - a - 1) ? x : L - a - 1);
        if (top < L && bs_popc(bs_andn(bs_range(top + 1, L), cov)) > Kp) break;
        BS dl = bs_shr(LR, TOP - x), dr = bs_shr(RM, x);
        int nc = c + bs_popc(bs_and(dl, dr)) + bs_popc(bs_and(bs_or(dl, dr), cov));
        if (nc > K) continue;
        BS cov2 = bs_or(cov, bs_or(dl, dr));
        BS LR2 = left ? bs_or(LR, bs_bit(TOP - x)) : LR, RM2 = left ? RM : bs_or(RM, bs_bit(x));
        int a2 = left ? x : a, b2 = left ? b : x;
        int g = b2 - a2 - 1;
        BS off = bs_or(bs_shr(LR2, TOP - a2), bs_shr(RM2, b2));
        if (bs_popc(bs_andn(bs_andn(mask1L, cov2), bs_shl(bs_dilate(off, g), 1))) > Kp) continue;
        path[depth] = x;
        gen(n, M, K, L, split, cov2, LR2, RM2, a2, b2, nc, r - 1, path, depth + 1);
    }
}

static void make_tasks(int n, int K, int split)
{
    int M = n * (n - 1) / 2;
    tasks.clear();
    int path[MAXN];
    for (int L = M - K; L <= M; L++) {
        if (L < n - 1) continue;
        gen(n, M, K, L, split, bs_bit(L), bs_bit(TOP), bs_bit(L), 0, L, 0, n - 2, path, 0);
    }
}

static uint64_t tasks_hash(void)
{
    uint64_t h = 1469598103934665603ULL;
    for (size_t i = 0; i < tasks.size(); i++) {
        h = (h ^ tasks[i].L) * 1099511628211ULL;
        for (int j = 0; j < tasks[i].len; j++) h = (h ^ tasks[i].m[j]) * 1099511628211ULL;
        h = (h ^ 0xff) * 1099511628211ULL;
    }
    return h;
}

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* ------------------------------------------------------------------------- */
/* Host: log (same format as a399997.c)                                       */
/* ------------------------------------------------------------------------- */

struct Run {
    int n, M, K0, split, pi, pj, pm, dynamic, quiet;
    int blocks, tpb, iters;
    const char *logname;
    char header[256];
    std::vector<uint8_t> done;
    uint64_t calls, nodes, ntask_done, nsol;
    uint64_t solsR[256];
    int minR;
    FILE *logf;
};

static void make_header(Run &R, uint64_t h)
{
    snprintf(R.header, sizeof R.header, "# a399997 v1 n=%d K=%d split=%d tasks=%zu hash=%016" PRIx64,
             R.n, R.K0, R.split, tasks.size(), h);
}

static void load_log(Run &R)
{
    FILE *f = fopen(R.logname, "r");
    if (!f) return;
    char line[4096];
    if (!fgets(line, sizeof line, f)) { fclose(f); return; }
    line[strcspn(line, "\n")] = 0;
    if (strcmp(line, R.header) != 0) {
        fprintf(stderr, "log %s belongs to a different run:\n  %s\n  expected %s\n", R.logname, line, R.header);
        exit(1);
    }
    std::vector<std::string> pend;
    while (fgets(line, sizeof line, f)) {
        size_t idx;
        if (line[0] == 'S' && sscanf(line + 1, "%zu", &idx) == 1) { pend.push_back(line); continue; }
        uint64_t c, nd, ns;
        if (line[0] == 'T' && sscanf(line + 1, "%zu %" SCNu64 " %" SCNu64 " %" SCNu64, &idx, &c, &nd, &ns) == 4 &&
            idx < tasks.size() && !R.done[idx]) {
            R.done[idx] = 1;
            R.calls += c; R.nodes += nd; R.ntask_done++;
            for (auto &s : pend) {
                size_t sidx; int r, L;
                if (sscanf(s.c_str() + 1, "%zu %d %d", &sidx, &r, &L) == 3 && sidx == idx && r >= 0 && r < 256) {
                    R.solsR[r]++; R.nsol++;
                    if (r < R.minR) R.minR = r;
                }
            }
        }
        pend.clear();
    }
    fclose(f);
    fprintf(stderr, "resuming from %s: %" PRIu64 " of %zu tasks already done, %" PRIu64 " solutions\n",
            R.logname, R.ntask_done, tasks.size(), R.nsol);
}

/* canonical orientation: gap sequence <= its reverse */
static int canonical(const int *a, int k)
{
    for (int i = 0; i < k - 1; i++) {
        int g1 = a[i + 1] - a[i], g2 = a[k - 1 - i] - a[k - 2 - i];
        if (g1 != g2) return g1 < g2;
    }
    return 1;
}

/* ------------------------------------------------------------------------- */
/* Host driver                                                                */
/* ------------------------------------------------------------------------- */

static int run_search(Run &R, int status)
{
    R.M = R.n * (R.n - 1) / 2;
    if (R.M > MAXM) { fprintf(stderr, "n = %d needs M = %d > %d: rebuild with a larger W\n", R.n, R.M, MAXM); exit(1); }
    if (R.split > R.n - 3) R.split = R.n - 3 > 0 ? R.n - 3 : 0;
    double t0 = now();
    make_tasks(R.n, R.K0, R.split);
    make_header(R, tasks_hash());
    size_t nt = tasks.size();
    R.done.assign(nt ? nt : 1, 0);
    R.calls = R.nodes = R.ntask_done = R.nsol = 0;
    memset(R.solsR, 0, sizeof R.solsR);
    R.minR = 1 << 30;
    R.logf = NULL;
    if (R.logname) {
        load_log(R);
        FILE *chk = fopen(R.logname, "r");
        int exists = chk != NULL;
        int last = '\n';
        if (chk) { if (fseek(chk, -1, SEEK_END) == 0) last = fgetc(chk); fclose(chk); }
        R.logf = fopen(R.logname, "a");
        if (!R.logf) { perror(R.logname); exit(1); }
        if (exists && last != '\n') fputc('\n', R.logf);
        if (!exists) { fprintf(R.logf, "%s\n", R.header); fflush(R.logf); }
    }
    int K = R.K0;
    if (R.dynamic && R.minR < K) K = R.minR;

    /* pending tasks of this partition, largest spans first */
    std::vector<WorkItem> items;
    size_t mine = 0;
    for (size_t i = nt; i-- > 0;) {
        int res = (int)(i % (size_t)R.pm);
        if (res < R.pi || res > R.pj) continue;
        mine++;
        if (!R.done[i]) {
            WorkItem w;
            memset(&w, 0, sizeof w);
            w.task = (int32_t)i;
            items.push_back(w);
        }
    }
    if (status)
        fprintf(stderr, "n=%d M=%d K=%d: %zu tasks at split %d (%zu in partition %d-%d/%d, %zu to do), %.2fs to generate\n",
                R.n, R.M, R.K0, nt, R.split, mine, R.pi, R.pj, R.pm, items.size(), now() - t0);

    int tstride = 2 + R.split;
    std::vector<uint8_t> tbytes(nt * tstride + 1);
    for (size_t i = 0; i < nt; i++) {
        tbytes[i * tstride] = tasks[i].L;
        tbytes[i * tstride + 1] = tasks[i].len;
        for (int j = 0; j < tasks[i].len; j++) tbytes[i * tstride + 2 + j] = tasks[i].m[j];
    }

    int nthreads = R.blocks * R.tpb;
    int maxdepth = R.n - 2 - R.split + 1;
    int done_cap = nthreads * FETCH_MAX + 1024, sol_cap = 1 << 20;
    std::map<int, std::vector<std::string>> pending_sols;
    /* tasks that were split: items still out, and counts of the finished items */
    struct Acc { int out; uint64_t calls, nodes; };
    std::map<int, Acc> acc;
    int nsplit = 0;

    Params P;
    memset(&P, 0, sizeof P);
    P.n = R.n; P.M = R.M; P.K = K;
    P.nthreads = nthreads; P.maxdepth = maxdepth;
    P.nitems = (int)items.size();
    P.tstride = tstride;
    P.done_cap = done_cap; P.sol_cap = sol_cap;

    std::vector<uint32_t> h_done((size_t)done_cap * 5), h_sol((size_t)sol_cap * (3 + W));
    std::vector<ThreadState> hts(nthreads);
    for (auto &t : hts) { memset(&t, 0, sizeof t); t.d = -1; }
    size_t stack_words = (size_t)NFIELD * maxdepth * nthreads;
#ifdef __CUDACC__
    uint8_t *d_tasks; int *d_next, *d_done_cnt, *d_sol_cnt, *d_busy;
    WorkItem *d_items = NULL;
    size_t d_items_cap = 0;
    uint32_t *d_stack, *d_done, *d_sol; ThreadState *d_ts;
    CK(cudaMalloc(&d_tasks, tbytes.size()));
    CK(cudaMemcpy(d_tasks, tbytes.data(), tbytes.size(), cudaMemcpyHostToDevice));
    d_items_cap = items.size() + 1;
    CK(cudaMalloc(&d_items, d_items_cap * sizeof(WorkItem)));
    if (!items.empty()) CK(cudaMemcpy(d_items, items.data(), items.size() * sizeof(WorkItem), cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_next, sizeof(int)));
    CK(cudaMemset(d_next, 0, sizeof(int)));
    CK(cudaMalloc(&d_stack, stack_words * sizeof(uint32_t)));
    CK(cudaMalloc(&d_ts, nthreads * sizeof(ThreadState)));
    CK(cudaMemcpy(d_ts, hts.data(), nthreads * sizeof(ThreadState), cudaMemcpyHostToDevice));
    CK(cudaMalloc(&d_done, h_done.size() * sizeof(uint32_t)));
    CK(cudaMalloc(&d_sol, h_sol.size() * sizeof(uint32_t)));
    CK(cudaMalloc(&d_done_cnt, sizeof(int)));
    CK(cudaMalloc(&d_sol_cnt, sizeof(int)));
    CK(cudaMalloc(&d_busy, sizeof(int)));
    P.tasks = d_tasks; P.items = d_items; P.next = d_next; P.stack = d_stack; P.ts = d_ts;
    P.done_buf = d_done; P.done_cnt = d_done_cnt; P.sol_buf = d_sol; P.sol_cnt = d_sol_cnt; P.busy = d_busy;
    std::vector<uint32_t> h_stack;
#else
    std::vector<uint32_t> h_stack(stack_words);
    int h_next = 0, h_done_cnt = 0, h_sol_cnt = 0, h_busy = 0;
    P.tasks = tbytes.data(); P.items = items.data(); P.next = &h_next; P.stack = h_stack.data(); P.ts = hts.data();
    P.done_buf = h_done.data(); P.done_cnt = &h_done_cnt; P.sol_buf = h_sol.data(); P.sol_cnt = &h_sol_cnt;
    P.busy = &h_busy;
#endif

    /* one item of `task` finished (or was split) with these counts and `more` new items */
    auto finish_item = [&](int task, uint64_t c, uint64_t nd, int more) {
        auto ia = acc.find(task);
        if (ia == acc.end()) ia = acc.insert(std::make_pair(task, Acc{1, 0, 0})).first;
        ia->second.calls += c;
        ia->second.nodes += nd;
        ia->second.out += more - 1;
        if (ia->second.out > 0) return;
        uint64_t tc = ia->second.calls, tn = ia->second.nodes;
        acc.erase(ia);
        R.done[task] = 1;
        R.calls += tc; R.nodes += tn; R.ntask_done++;
        uint64_t ns = 0;
        auto itp = pending_sols.find(task);
        if (itp != pending_sols.end()) ns = itp->second.size();
        if (R.logf) {
            if (itp != pending_sols.end()) for (auto &s : itp->second) fputs(s.c_str(), R.logf);
            fprintf(R.logf, "T %d %" PRIu64 " %" PRIu64 " %" PRIu64 "\n", task, tc, tn, ns);
        }
        if (itp != pending_sols.end()) pending_sols.erase(itp);
    };

    double ts0 = now(), last = 0;
    uint64_t nodes0 = R.nodes;
    for (int launch = 0;; launch++) {
        P.K = K;
        int busy = 0, dcnt = 0, scnt = 0;
#ifdef __CUDACC__
        CK(cudaMemset(d_done_cnt, 0, sizeof(int)));
        CK(cudaMemset(d_sol_cnt, 0, sizeof(int)));
        CK(cudaMemset(d_busy, 0, sizeof(int)));
        search_kernel<<<R.blocks, R.tpb>>>(P, R.iters);
        CK(cudaGetLastError());
        CK(cudaDeviceSynchronize());
        CK(cudaMemcpy(&dcnt, d_done_cnt, sizeof(int), cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(&scnt, d_sol_cnt, sizeof(int), cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(&busy, d_busy, sizeof(int), cudaMemcpyDeviceToHost));
        if (dcnt > done_cap || scnt > sol_cap) { fprintf(stderr, "buffer overflow (%d done, %d sols): use fewer -I\n", dcnt, scnt); exit(1); }
        if (dcnt) CK(cudaMemcpy(h_done.data(), d_done, (size_t)dcnt * 5 * sizeof(uint32_t), cudaMemcpyDeviceToHost));
        if (scnt) CK(cudaMemcpy(h_sol.data(), d_sol, (size_t)scnt * (3 + W) * sizeof(uint32_t), cudaMemcpyDeviceToHost));
#else
        h_done_cnt = h_sol_cnt = h_busy = 0;
        for (int tid = 0; tid < nthreads; tid++) run_thread(P, tid, R.iters);
        dcnt = h_done_cnt; scnt = h_sol_cnt; busy = h_busy;
        if (dcnt > done_cap || scnt > sol_cap) { fprintf(stderr, "buffer overflow\n"); exit(1); }
#endif
        /* solutions: hold them until their task finishes */
        for (int i = 0; i < scnt; i++) {
            const uint32_t *e = &h_sol[(size_t)i * (3 + W)];
            int task = (int)e[0], r = (int)e[1], L = (int)e[2];
            int a[MAXN + 2], k = 0;
            for (int b = 0; b <= L && k < MAXN + 2; b++) if ((e[3 + (b >> 5)] >> (b & 31)) & 1) a[k++] = b;
            if (k != R.n) { fprintf(stderr, "internal error: solution with %d marks\n", k); exit(1); }
            if (!canonical(a, k)) continue;
            char line[512];
            int len = snprintf(line, sizeof line, "S %d %d %d", task, r, L);
            for (int j = 0; j < k; j++) len += snprintf(line + len, sizeof line - len, " %d", a[j]);
            snprintf(line + len, sizeof line - len, "\n");
            pending_sols[task].push_back(line);
            if (r < 256) R.solsR[r]++;
            R.nsol++;
            if (r < R.minR) R.minR = r;
            if (!R.quiet) {
                printf("R=%d D=%d L=%d:", r, R.M - r, L);
                for (int j = 0; j < k; j++) printf(" %d", a[j]);
                printf("\n");
                fflush(stdout);
            }
            if (R.dynamic && r < K) K = r;
        }
        for (int i = 0; i < dcnt; i++) {
            const uint32_t *e = &h_done[(size_t)i * 5];
            finish_item((int)e[0], ((uint64_t)e[2] << 32) | e[1], ((uint64_t)e[4] << 32) | e[3], 0);
        }
        if (R.logf && dcnt) fflush(R.logf);
        int fetched;
#ifdef __CUDACC__
        CK(cudaMemcpy(&fetched, d_next, sizeof(int), cudaMemcpyDeviceToHost));
#else
        fetched = h_next;
#endif
        double el = now() - ts0;
        if (status && (el - last >= (isatty(2) ? 1.0 : 60.0) || busy == 0)) {
            last = el;
            fprintf(stderr, "%s%" PRIu64 "/%zu tasks  %.3g nodes  %.3g nodes/s  %" PRIu64 " sols  K=%d  busy %d  splits %d  %.0fs%s",
                    isatty(2) ? "\r" : "", R.ntask_done, mine, (double)R.nodes, (R.nodes - nodes0) / el, R.nsol, K, busy,
                    nsplit, el, isatty(2) ? "   " : "\n");
        }
        if (fetched < (int)items.size()) continue;
        if (busy == 0) break;
        if (busy >= nthreads / 4 * 3) continue;
        /*
         * The queue is empty and a quarter of the threads are idle: split the stacks of
         * the busy threads into work items.  Level j of a thread holds a node whose
         * children loop has reached pos; the child being explored (pos -+ 1) is
         * represented by the deeper levels, so level j's item resumes at pos.
         */
#ifdef __CUDACC__
        if (h_stack.size() != stack_words) h_stack.resize(stack_words);
        CK(cudaMemcpy(hts.data(), d_ts, nthreads * sizeof(ThreadState), cudaMemcpyDeviceToHost));
        CK(cudaMemcpy(h_stack.data(), d_stack, stack_words * sizeof(uint32_t), cudaMemcpyDeviceToHost));
#endif
        std::vector<WorkItem> nitems;
        for (int tid = 0; tid < nthreads; tid++) {
            ThreadState &T = hts[tid];
            if (T.d < 0) continue;
            const WorkItem base = items[T.item];
            WorkItem w;
            memset(&w, 0, sizeof w);
            w.task = base.task;
            w.plen = base.plen;
            memcpy(w.path, base.path, base.plen);
            int made = 0;
            for (int j = 0; j <= T.d; j++) {
                uint32_t x0 = h_stack[((size_t)j * NFIELD + F_ABCR) * nthreads + tid];
                uint32_t x1 = h_stack[((size_t)j * NFIELD + F_PEMS) * nthreads + tid];
                (void)x0;
                int pos = x1 & 0xff, end = (x1 >> 8) & 0xff, mode = (x1 >> 16) & 1, left = (x1 >> 17) & 1;
                WorkItem v = w;
                if (mode == MODE_SCAN) {           /* only the deepest level can be scanning */
                    if (j == 0 && T.skip >= 0) { v.resume = 1; v.skipto = (uint8_t)T.skip; }
                    else v.resume = 2;
                    nitems.push_back(v);
                    made++;
                } else {
                    int from = (j == 0 && T.skip >= 0) ? T.skip : pos;
                    if (left ? from <= end : from >= end) {
                        v.resume = 1;
                        v.skipto = (uint8_t)from;
                        nitems.push_back(v);
                        made++;
                    }
                }
                if (j < T.d) {                     /* extend the path by the child being explored */
                    if (w.plen >= MAXPATH) { fprintf(stderr, "path too long\n"); exit(1); }
                    w.path[w.plen++] = (uint8_t)(left ? pos - 1 : pos + 1);
                }
            }
            finish_item(T.task, ((uint64_t)T.calls_hi << 32) | T.calls_lo, ((uint64_t)T.nodes_hi << 32) | T.nodes_lo, made);
            memset(&T, 0, sizeof T);
            T.d = -1;
        }
        if (R.logf) fflush(R.logf);
        nsplit++;
        items.swap(nitems);
        P.nitems = (int)items.size();
#ifdef __CUDACC__
        if (items.size() + 1 > d_items_cap) {
            CK(cudaFree(d_items));
            d_items_cap = items.size() + 1;
            CK(cudaMalloc(&d_items, d_items_cap * sizeof(WorkItem)));
            P.items = d_items;
        }
        if (!items.empty()) CK(cudaMemcpy(d_items, items.data(), items.size() * sizeof(WorkItem), cudaMemcpyHostToDevice));
        CK(cudaMemcpy(d_ts, hts.data(), nthreads * sizeof(ThreadState), cudaMemcpyHostToDevice));
        CK(cudaMemset(d_next, 0, sizeof(int)));
#else
        P.items = items.data();
        h_next = 0;
#endif
        if (items.empty()) break;
    }
    if (status && isatty(2)) fprintf(stderr, "\n");
    if (!acc.empty()) fprintf(stderr, "internal error: %zu split tasks unfinished\n", acc.size());
    if (R.logf) { fclose(R.logf); R.logf = NULL; }
    if (status) fprintf(stderr, "done: %.4g calls, %.4g nodes, %.1fs, %d splits\n", (double)R.calls, (double)R.nodes, now() - ts0, nsplit);
#ifdef __CUDACC__
    cudaFree(d_tasks); cudaFree(d_items); cudaFree(d_next); cudaFree(d_stack); cudaFree(d_ts);
    cudaFree(d_done); cudaFree(d_sol); cudaFree(d_done_cnt); cudaFree(d_sol_cnt); cudaFree(d_busy);
#endif
    return K;
}

static void print_table(const Run &R, int K)
{
    printf("n=%d M=%d, all rulers with R <= %d (up to reflection and translation):\n", R.n, R.M, K);
    int R0 = -1;
    for (int r = 0; r <= K && r < 256; r++)
        if (R.solsR[r]) { printf("  R=%d (D=%d): %" PRIu64 "\n", r, R.M - r, R.solsR[r]); if (R0 < 0) R0 = r; }
    if (R0 >= 0) printf("a(%d) = %d  (R = %d, %" PRIu64 " optimal rulers)\n", R.n, R.M - R0, R0, R.solsR[R0]);
    else printf("none: a(%d) <= %d\n", R.n, R.M - K - 1);
}

static void usage(void)
{
    fprintf(stderr, "usage: a399997_cuda search N K [-s SPLIT] [-p i[-j]/m] [-o LOG] [-d] [-q] [-B BLOCKS] [-T TPB] [-I ITERS]\n"
                    "       a399997_cuda selftest [NMAX]\n");
    exit(2);
}

static const int KNOWN_A[] = { 0, 0, 0, 3, 6, 9, 13, 19, 26, 32, 40, 49, 58, 68, 79 };
static const int KNOWN_CNT[] = { 0, 0, 0, 1, 1, 9, 75, 14, 1, 38, 18, 3, 16, 25, 19 };

static void defaults(Run &R)
{
    memset(&R, 0, sizeof R);
    R.pm = 1;
    R.split = 4;
#ifdef __CUDACC__
    R.blocks = 48 * 4; R.tpb = 128; R.iters = 1 << 18;
#else
    R.blocks = 4; R.tpb = 8; R.iters = 1 << 12;
#endif
}

int main(int argc, char **argv)
{
    if (argc < 2) usage();
    Run R;
    defaults(R);
    if (!strcmp(argv[1], "search")) {
        if (argc < 4) usage();
        R.n = atoi(argv[2]);
        R.K0 = atoi(argv[3]);
        static char defname[64];
        snprintf(defname, sizeof defname, "a399997_%d_%d.log", R.n, R.K0);
        R.logname = defname;
        for (int i = 4; i < argc; i++) {
            if (!strcmp(argv[i], "-s") && i + 1 < argc) R.split = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-p") && i + 1 < argc) {
                const char *spec = argv[++i];
                if (sscanf(spec, "%d-%d/%d", &R.pi, &R.pj, &R.pm) != 3) {
                    if (sscanf(spec, "%d/%d", &R.pi, &R.pm) != 2) usage();
                    R.pj = R.pi;
                }
                if (R.pm < 1 || R.pi < 0 || R.pj < R.pi || R.pj >= R.pm) usage();
            } else if (!strcmp(argv[i], "-o") && i + 1 < argc) R.logname = argv[++i];
            else if (!strcmp(argv[i], "-d")) R.dynamic = 1;
            else if (!strcmp(argv[i], "-q")) R.quiet = 1;
            else if (!strcmp(argv[i], "-B") && i + 1 < argc) R.blocks = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-T") && i + 1 < argc) R.tpb = atoi(argv[++i]);
            else if (!strcmp(argv[i], "-I") && i + 1 < argc) R.iters = atoi(argv[++i]);
            else usage();
        }
        if (R.n < 4 || R.n > MAXN || R.K0 < 0) usage();
#ifdef __CUDACC__
        if (R.tpb < 32 || R.tpb > 128) { fprintf(stderr, "-T must be 32..128 (the kernel is compiled for <= 128 threads per block)\n"); return 2; }
#endif
        int K = run_search(R, 1);
        print_table(R, K);
        if (R.pm > 1) printf("(partition %d-%d/%d only: combine the logs with `a399997 summary`)\n", R.pi, R.pj, R.pm);
        return 0;
    }
    if (!strcmp(argv[1], "selftest")) {
        int nmax = argc > 2 ? atoi(argv[2]) : 12;
        int ok = 1;
        for (int n = 4; n <= nmax && n <= 14; n++) {
            Run T;
            defaults(T);
            T.n = n;
            T.M = n * (n - 1) / 2;
            T.K0 = T.M - KNOWN_A[n];
            T.split = n >= 12 ? 5 : 3;
            T.quiet = 1;
            T.logname = NULL;
            double t0 = now();
            run_search(T, 0);
            int R0 = T.K0;
            int below = 0;
            for (int r = 0; r < R0; r++) if (T.solsR[r]) below = 1;
            int good = !below && T.solsR[R0] == (uint64_t)KNOWN_CNT[n];
            printf("n=%2d  a(n)=%2d  optimal rulers %4" PRIu64 " (expected %d), none better: %s  %.4g nodes [%.1fs] %s\n",
                   n, T.M - R0, T.solsR[R0], KNOWN_CNT[n], below ? "NO" : "yes", (double)T.nodes, now() - t0,
                   good ? "ok" : "FAIL");
            if (!good) ok = 0;
        }
        printf("%s\n", ok ? "selftest passed" : "SELFTEST FAILED");
        return ok ? 0 : 1;
    }
    usage();
    return 2;
}
