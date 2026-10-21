/*
 * gapsieve_cuda_host.c -- gapsieve with a CUDA GPU search, for Linux machines
 * with an NVIDIA GPU (written for the DGX Spark).  Like gapsieve_gpu.m on a
 * Mac, this file is the whole program apart from the kernels: it includes
 * gapsieve.c, which declares the three functions below when GAPSIEVE_GPU is
 * defined, and adds one worker thread that feeds the GPU from the same queue
 * of segments as the CPU threads, so checkpoints, --first, statistics and
 * the status line are unchanged.  gapsieve_cuda.cu holds the kernels.
 *
 * The GPU takes a unit of GPU_UNIT consecutive segments at a time (fewer for
 * short chains, whose lists would be huge), sieves every class of every
 * segment for each shape, and screens every candidate with the base-2 strong
 * test; the CPU then proves the rare survivors with chain_verify and
 * completes the unit's segments one by one.  Units run one after another on
 * one stream, the next always queued.  A failed unit is redone up to
 * GPU_RETRIES times, and if it fails once more its segments are searched on
 * the CPU; a candidate list that overflows is enlarged and the unit redone.
 *
 * With --gpu, gapsieve.c's main calls gpu_setup once, in the main thread
 * before any worker starts; if it fails, gapsieve says why ("cannot use the
 * GPU: ...") and exits with status 1.  main then starts gpu_worker as
 * thread 0, beside the CPU workers (by default all cores but two; -t sets
 * how many, and -t 0 leaves the GPU alone), and names the device with
 * gpu_name.  gpu_worker claims units with claim_segments, as the CPU
 * workers claim single segments, keeps up to GAPSIEVE_GPU_DEPTH of them in
 * flight, one per slot of gapsieve_cuda.cu, and completes each segment
 * with segment_done, as the CPU workers do: hits, --first candidates and
 * the frontier are handled the same way.  The GPU's survivors come back as
 * offsets from their unit's base, and gpu_results proves them with
 * chain_verify_inc or chain_verify_dec; segment 0's strip below the sieve
 * region is still scanned directly (segment_strip).
 *
 * What can go wrong, and what then happens:
 *   - a unit cannot be submitted, waiting for it reports a CUDA error, its
 *     survivors can't be read back (cu_list), or the GAPSIEVE_GPU_FAIL hook
 *     fires: it is redone, up to GPU_RETRIES times, then this thread
 *     searches its segments on the CPU
 *   - a candidate list overflows (the sieve's raw count is above the lists'
 *     capacity): the slot's lists grow to that count plus a quarter plus
 *     1024 and the unit is redone, which doesn't count as a failure; if
 *     they can't grow (past UINT32_MAX / 2 entries, or cu_grow fails), the
 *     unit is searched on the CPU and the slot keeps its old lists
 * All of these cost time, not results: the CPU searches whatever the GPU
 * could not.  This thread's scratch for that is allocated before it claims
 * anything, and if it can't be, die_oom ends the program.
 *
 * Tuning: GAPSIEVE_GPU_UNIT, GAPSIEVE_GPU_SPLIT, GAPSIEVE_GPU_DEPTH and
 * GAPSIEVE_GPU_DENSE override the defaults below.  Test hooks:
 * GAPSIEVE_GPU_FAIL=N treats every Nth wait for a unit as failed (redos
 * count as waits too; see g_failevery), and GAPSIEVE_GPU_CAP=N starts with
 * N-entry candidate lists.
 *
 * Build: make CUDA=1 (see the Makefile).  The C compiler builds this file,
 * and with it gapsieve.c, into gapsieve_cuda_host.o (CFLAGS and -pthread);
 * nvcc compiles gapsieve_cuda.cu and links the two.
 */

/*
 * GAPSIEVE_GPU, defined before the include, makes gapsieve.c declare
 * gpu_setup, gpu_name and gpu_worker (defined below) and use them for
 * --gpu; without it, gapsieve.c refuses --gpu.
 */
#define GAPSIEVE_GPU 1
#include "gapsieve.c"
#include "gapsieve_cuda.h"

/*
 * The defaults, each overridden by an environment variable that gpu_setup
 * reads and clamps: GPU_UNIT by GAPSIEVE_GPU_UNIT (1 to GPU_MAXUNIT),
 * GPU_SPLIT by GAPSIEVE_GPU_SPLIT (0 to 1000), GPU_DEPTH by
 * GAPSIEVE_GPU_DEPTH (1 to CU_MAXSLOT) and GPU_DENSE by GAPSIEVE_GPU_DENSE
 * (1 to 1000, then at most the number of pattern groups).  Units are made
 * smaller than that when a unit's expected candidates, plus a quarter,
 * would pass GPU_LIST.  A failed unit is redone up to GPU_RETRIES times.
 */
#define GPU_UNIT 16             /* segments per unit */
#define GPU_SPLIT 3             /* screening rounds before the tail kernel */
#define GPU_DEPTH 2             /* units in flight */
#define GPU_DENSE 3             /* pattern groups sieved before compacting */
#define GPU_MAXUNIT 64
#define GPU_LIST (1u << 23)     /* about the most entries a unit's lists need */
#define GPU_RETRIES 3

/*
 * The host's record of one unit in flight; g_slot[k] goes with slot k of
 * gapsieve_cuda.cu, which holds the unit's buffers.
 *
 *   cap       entries in each of the slot's candidate lists, as last given
 *             to cu_slot or a successful cu_grow; the kernels get it as
 *             cu_params.cap
 *   s, ns     the unit's segments, ns of them, at most g_gunit
 *   base      segment s's base, g_sieve_lo + s * g_segsize
 *   need[d]   the unit needs shape d (claim_segments: the shape is searched
 *             and, under --first, its best candidate so far, if any, lies
 *             in a later segment than s)
 *   tries     failed attempts so far
 *   queued    1: submitted and not yet waited for; 0: no GPU work pending
 *             (none was needed, the unit starting above g_hi, or it has
 *             been waited for); -1: the last submission failed, which
 *             counts as a failure
 */
struct gpu_slot {
    uint32_t cap;
    uint64_t s, ns;             /* segments s .. s+ns-1 */
    u128 base;                  /* segment s's base */
    int need[2], tries, queued;
};

/*
 * The GPU worker's state, set by gpu_setup:
 *
 *   g_slot       one record per slot; the first g_gdepth are used
 *   g_gunit      segments per unit (GAPSIEVE_GPU_UNIT, shrunk for short
 *                chains)
 *   g_gsplit     screening rounds before the tail kernel
 *   g_gdepth     units in flight
 *   g_gdense     pattern groups sieved before compacting
 *   g_gpuname    the device's name, from cu_init
 *   g_failevery  GAPSIEVE_GPU_FAIL: every g_failevery-th wait counts as
 *                failed (0: none); g_ncb counts the waits
 *   g_bq         scratch for gpu_encode, g_gunit * g_nps words
 *
 * After gpu_setup only the GPU worker thread touches them, apart from
 * main's call to gpu_name before the workers start.
 */
static struct gpu_slot g_slot[CU_MAXSLOT];
static int g_gunit = GPU_UNIT, g_gsplit = GPU_SPLIT, g_gdepth = GPU_DEPTH;
static uint32_t g_gdense = GPU_DENSE;
static char g_gpuname[128];
static uint64_t g_failevery, g_ncb;
static uint32_t *g_bq;          /* scratch: each segment's base mod each prime */

/*
 * gpu_name -- the GPU's name, for the line gapsieve prints at the start.
 *
 * main calls it once gpu_setup has succeeded ("GPU (name) plus N CPU
 * threads").
 *
 * Inputs:
 *   None.
 * Outputs:
 *   The name cu_init read, in a static buffer.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Reads a buffer written only by gpu_setup.
 */
static const char *gpu_name(void)
{
    return g_gpuname;
}

/*
 * gpu_expect -- the sieve's expected candidates per segment for shape d: the
 * classes, times the fraction of each pattern's period left standing.
 *
 * A segment has A * KBLOCKS candidates before the sieve.  Each group's
 * pattern repeats with period P, and the fraction of its first P bits that
 * are set is the fraction of candidates the group lets through; the groups'
 * primes are distinct, so on average the fractions multiply.  The range's
 * end, which trims the last segment, is ignored.  gpu_setup sizes units and
 * lists from it.  (README_SIEVE.md: at -l 17 it predicted 102,968
 * candidates a segment, and 102,958 were measured.)
 *
 * Inputs:
 *   d   a shape the run searches, so its patterns exist
 * Outputs:
 *   the expected candidates per segment
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Reads gapsieve.c's tables only.
 */
static double gpu_expect(int d)
{
    double f = (double)g_sh[d].A * KBLOCKS;
    for (uint32_t g = 0; g < g_ngroups; g++) {
        const uint64_t *p = g_groups[g].pat[d];
        uint64_t P = g_groups[g].P, n = 0;
        /* whole words of the first period, then the bits left over */
        for (uint64_t w = 0; w < P / 64; w++)
            n += (uint64_t)__builtin_popcountll(p[w]);
        if (P % 64)
            n += (uint64_t)__builtin_popcountll(p[P / 64] & ((1ULL << (P % 64)) - 1));
        f *= (double)n / (double)P;
    }
    return f;
}

/*
 * gpu_env -- a tuning override from the environment, within [lo, hi].
 *
 * Inputs:
 *   name     the environment variable
 *   def      the value when it is unset or empty
 *   lo, hi   the range a given value is clamped to
 * Outputs:
 *   def, or the variable's value (atoi) clamped to [lo, hi]
 * Side effects:
 *   None.
 * Failure modes:
 *   None reported: text that isn't a number reads as 0 and is then clamped,
 *   and anything after a leading number is ignored.
 * Thread safety:
 *   Calls getenv; only gpu_setup uses it, before the workers start.
 */
static int gpu_env(const char *name, int def, int lo, int hi)
{
    const char *e = getenv(name);
    if (!e || !*e)
        return def;
    int v = atoi(e);
    return v < lo ? lo : v > hi ? hi : v;
}

/*
 * gpu_setup -- check that the run suits the GPU, load the tables and
 * patterns, choose the unit size and the lists' capacity, and set up the
 * slots.  NULL on success, else why the GPU can't be used.
 *
 * gapsieve.c's main calls it once, when --gpu is given, in the main thread
 * after the wheel, sieve primes and patterns are built and before any
 * worker starts.  It hands the GPU the shared tables (cu_tables) and each
 * searched shape's patterns, residues and member offsets (cu_shape), reads
 * the tuning variables, sizes units and lists from the expected candidates
 * per segment (gpu_expect), and sets up g_gdepth slots (cu_slot).
 *
 * Inputs:
 *   None: gapsieve.c's tables (g_groups, g_ngroups, g_nps, g_nq, g_q,
 *   g_qinv, g_crt, g_sh, g_k) and the environment.
 * Outputs:
 *   NULL on success, else a message for main to print.
 * Side effects:
 *   Sets the globals above and each used slot's cap; allocates GPU memory
 *   (through gapsieve_cuda.cu) and g_bq, all kept until the process exits.
 * Failure modes:
 *   Returns a message, and main exits with status 1, if some sieve primes
 *   (up to --depth) lie above --presieve, since the GPU has no bit-by-bit
 *   strike stage for them; if cu_init fails ("no CUDA device", whatever the
 *   CUDA error was); if host memory runs out; or if a CUDA call fails
 *   while loading the tables or setting up the slots.  Memory allocated
 *   before a failure is not freed.  Tuning values out of range are clamped,
 *   not refused.
 * Thread safety:
 *   Main thread only, before the workers start.
 */
static const char *gpu_setup(void)
{
    if (g_nps != g_nq)
        return "the GPU sieve needs --depth equal to --presieve";
    if (cu_init(g_gpuname, sizeof g_gpuname))
        return "no CUDA device";

    /* the pattern groups; each shape's patterns back to back */
    uint32_t *gi = calloc((size_t)g_ngroups * 4, sizeof *gi);
    uint32_t *crt = malloc(g_nps * sizeof *crt);
    if (!gi || !crt)
        return "out of memory";
    /*
     * gi: per group its period P, first prime, number of primes, and where
     * its pattern starts, in 64-bit words.  A group's pattern is P +
     * KBLOCKS + 128 bits (presieve_init), rounded up to whole words.
     */
    size_t words = 0;
    for (uint32_t g = 0; g < g_ngroups; g++) {
        gi[4 * g] = g_groups[g].P;
        gi[4 * g + 1] = g_groups[g].first;
        gi[4 * g + 2] = g_groups[g].n;
        gi[4 * g + 3] = (uint32_t)words;
        words += (size_t)(g_groups[g].P + KBLOCKS + 128 + 63) / 64;
    }
    /* gapsieve.c keeps the CRT coefficients in 64 bits, but each is below
       its group's P, at most 2^24 */
    for (uint32_t i = 0; i < g_nps; i++)
        crt[i] = (uint32_t)g_crt[i];
    int bad = cu_tables(g_ngroups, gi, g_nps, g_q, g_qinv, crt);
    free(gi);
    free(crt);
    if (bad)
        return "could not load the sieve tables onto the GPU";
    /*
     * One shape at a time through the same buffer, at the offsets in gi;
     * cu_shape copies it before returning.  It counts 32-bit words, hence
     * words * 2.
     */
    uint64_t *pat = malloc(words * 8);
    if (!pat)
        return "out of memory";
    for (int d = 0; d < 2; d++) {
        if (!g_sh[d].on)
            continue;
        for (uint32_t g = 0, w = 0; g < g_ngroups; g++) {
            uint32_t n = (uint32_t)((g_groups[g].P + KBLOCKS + 128 + 63) / 64);
            memcpy(pat + w, g_groups[g].pat[d], (size_t)n * 8);
            w += n;
        }
        if (cu_shape(d, (const uint32_t *)pat, words * 2, g_sh[d].res, g_sh[d].A,
                     g_sh[d].offs, (uint32_t)g_k)) {
            free(pat);
            return "could not load the patterns onto the GPU";
        }
    }
    free(pat);

    g_gunit = gpu_env("GAPSIEVE_GPU_UNIT", GPU_UNIT, 1, GPU_MAXUNIT);
    g_gsplit = gpu_env("GAPSIEVE_GPU_SPLIT", GPU_SPLIT, 0, 1000);
    g_gdepth = gpu_env("GAPSIEVE_GPU_DEPTH", GPU_DEPTH, 1, CU_MAXSLOT);
    g_gdense = (uint32_t)gpu_env("GAPSIEVE_GPU_DENSE", GPU_DENSE, 1, 1000);
    if (g_gdense > g_ngroups)
        g_gdense = g_ngroups;
    /* short chains leave tens of millions of candidates a segment, so a
       unit's lists are sized from the patterns, with 25% to spare, and the
       unit shrinks to keep them near GPU_LIST entries */
    double est = 0;
    for (int d = 0; d < 2; d++)
        if (g_sh[d].on && gpu_expect(d) > est)
            est = gpu_expect(d);
    /* fit: the segments whose expected candidates, plus 25%, fill GPU_LIST;
       a unit keeps at least one segment, however many that leaves */
    double fit = GPU_LIST / (1.25 * est + 1);
    if (g_gunit > fit)
        g_gunit = fit < 1 ? 1 : (int)fit;
    /*
     * The lists' starting capacity: a unit's expected candidates plus 25%
     * and 4096, or GAPSIEVE_GPU_CAP=N (a test hook: empty means unset, a
     * value past 32 bits is clamped, and text that is not a number reads as
     * 0).  A capacity of 0 becomes 1.
     */
    const char *e = getenv("GAPSIEVE_GPU_CAP");
    unsigned long long ecap = e && *e ? strtoull(e, NULL, 10) : 0;
    uint32_t cap = e && *e ? (ecap > UINT32_MAX ? UINT32_MAX : (uint32_t)ecap)
                           : (uint32_t)(1.25 * est * g_gunit) + 4096;
    /* GAPSIEVE_GPU_FAIL=N: every Nth wait counts as failed (gpu_wait) */
    e = getenv("GAPSIEVE_GPU_FAIL");
    g_failevery = e ? strtoull(e, NULL, 10) : 0;
    g_bq = malloc((size_t)g_gunit * g_nps * sizeof *g_bq);
    if (!g_bq)
        return "out of memory";
    for (int k = 0; k < g_gdepth; k++) {
        if (cu_slot(k, (uint32_t)g_gunit, cap ? cap : 1))
            return "out of GPU memory";
        g_slot[k].cap = cap ? cap : 1;
    }
    return NULL;
}

/*
 * gpu_encode -- queue one unit: for each shape it needs, the offsets, the
 * sieve and the screening, with no round trip to the host in between.
 *
 * Works out lim, the largest offset from the unit's base whose head is
 * still in range, and each segment's base mod each pre-sieve prime (into
 * g_bq); fills a cu_params for each shape in need[]; and hands them to
 * cu_submit with the slot's capacity and g_gsplit rounds.
 *
 * Inputs:
 *   k   the slot, whose s, ns, base, need and cap describe the unit; the
 *       slot must have no unit in flight, and base must not exceed g_hi
 * Outputs:
 *   cu_submit's result: 0 if the unit was queued, -1 if not.
 * Side effects:
 *   Overwrites g_bq; sets X->queued to 1 (the caller sets -1 on failure);
 *   queues GPU work through cu_submit.
 * Failure modes:
 *   -1 from cu_submit, which the caller counts as a failed attempt.  With
 *   base above g_hi, g_hi - base would wrap; callers encode only units
 *   whose base passed that test (the first attempt checks, and redos
 *   repeat a unit that passed).
 * Thread safety:
 *   The GPU worker thread only: g_bq and the slots are its own.
 */
static int gpu_encode(int k)
{
    struct gpu_slot *X = &g_slot[k];
    u128 room = g_hi - X->base;                 /* base <= g_hi here */
    uint64_t span = X->ns * g_segsize - 1;
    uint64_t lim = room > span ? span : (uint64_t)room;
    /* bq[g * nps + i] = segment g's base mod q[i], as roffs_kernel wants */
    for (uint64_t g = 0; g < X->ns; g++)
        for (uint32_t i = 0; i < g_nps; i++)
            g_bq[g * g_nps + i] = mod_small(X->base + (u128)g * g_segsize, g_q[i]);
    struct cu_params p[2];
    const struct cu_params *pp[2] = { NULL, NULL };
    /*
     * The fields in struct cu_params order: base_lo, base_hi, lim, segsize,
     * W, bmodW, A, ngroups, nps, k, cap, nseg, dense.  segsize is a multiple
     * of W, so bmodW holds for every segment of the unit.
     */
    for (int d = 0; d < 2; d++) {
        if (!X->need[d])
            continue;
        p[d] = (struct cu_params){
            (uint64_t)X->base, (uint64_t)(X->base >> 64), lim, g_segsize,
            (uint32_t)g_W, mod_small(X->base, (uint32_t)g_W), g_sh[d].A, g_ngroups,
            g_nps, (uint32_t)g_k, X->cap, (uint32_t)X->ns, g_gdense };
        pp[d] = &p[d];
    }
    X->queued = 1;
    return cu_submit(k, g_bq, (uint32_t)X->ns, g_nps, pp, g_gsplit);
}

/*
 * gpu_wait -- wait for a slot: 0 done, -1 failed, 1 a candidate list
 * overflowed.
 *
 * Waits with cu_wait, marks the slot as no longer queued, applies the
 * GAPSIEVE_GPU_FAIL test hook, and checks each needed shape's raw sieve
 * count against the lists' capacity.
 *
 * Inputs:
 *   k      a slot with a unit queued (X->queued == 1)
 * Outputs:
 *   0, -1 or 1, as above.
 *   stat[d], nfin[d]  from cu_wait: the sieve's raw count and the
 *          survivors, for the needed shapes.  stat is meaningful when 0 or
 *          1 is returned, nfin only when 0 is; after a failed cu_wait both
 *          keep the caller's values.
 * Side effects:
 *   Blocks until the unit is done; sets X->queued to 0; counts the wait in
 *   g_ncb.
 * Failure modes:
 *   -1 if cu_wait fails or the fail hook fires (every g_failevery-th wait,
 *   successful or not); 1 if a needed shape's stat is above X->cap, so
 *   candidates past cap were dropped and the unit must be redone with
 *   larger lists.
 * Thread safety:
 *   The GPU worker thread only.
 */
static int gpu_wait(int k, uint32_t stat[2], uint32_t nfin[2])
{
    struct gpu_slot *X = &g_slot[k];
    int failed = cu_wait(k, stat, nfin) != 0;
    X->queued = 0;
    if (g_failevery && ++g_ncb % g_failevery == 0)
        failed = 1;
    if (failed)
        return -1;
    for (int d = 0; d < 2; d++)
        if (X->need[d] && stat[d] > X->cap)
            return 1;
    return 0;
}

/*
 * gpu_results -- prove the GPU's survivors in the unit's segment g on the
 * CPU, as cpu_segment does its own; lst[d] holds nfin[d] of them.
 *
 * A unit's survivors come back in one list per shape, so this picks out
 * those in segment g (offset / g_segsize == g) and gives each the exact
 * check: chain_verify_inc for INC, or chain_verify_dec for DEC, which also
 * finds the chain's first prime.  Each real chain becomes a hit.
 * gpu_worker calls it once per segment of the unit, so each segment's hits
 * are reported with that segment.
 *
 * Inputs:
 *   k        the slot, for the unit's base and need[]
 *   g        the segment within the unit, 0 to ns - 1
 *   nfin     the survivors per shape (gpu_wait)
 *   lst      the survivors per shape (cu_list): offsets from the unit's
 *            base, in any order; not read where nfin[d] is 0 or the shape
 *            isn't needed
 *   hits, nh, ch  the hit array, its count and its capacity (add_hit)
 * Outputs:
 *   Appends hits: { the chain's first prime, the pattern's head (the
 *   survivor), length, plus flag, shape }.
 * Side effects:
 *   May grow *hits.
 * Failure modes:
 *   None reported: a survivor that is no chain head is dropped
 *   (chain_verify returns 0).  add_hit ends the process if it runs out of
 *   memory.
 * Thread safety:
 *   The GPU worker thread; the chain checks only read gapsieve.c's tables.
 */
static void gpu_results(int k, uint64_t g, const uint32_t nfin[2],
                        const uint64_t *lst[2], struct hit **hits, size_t *nh,
                        size_t *ch)
{
    struct gpu_slot *X = &g_slot[k];
    for (int d = 0; d < 2; d++) {
        if (!X->need[d] || !nfin[d])
            continue;
        const uint64_t *off = lst[d];
        for (uint32_t i = 0; i < nfin[d]; i++) {
            if (off[i] / g_segsize != g)
                continue;
            u128 p = X->base + off[i], head = p;
            int plus, len = d == INC ? chain_verify_inc(p, &plus)
                                     : chain_verify_dec(p, &head, &plus);
            if (len)
                add_hit(hits, nh, ch, (struct hit){ head, p, len, plus, d });
        }
    }
}

/*
 * gpu_worker -- the GPU's feeder thread: claims units of segments, has the
 * GPU search them, and completes their segments.
 *
 * main starts it as thread 0 when --gpu is given, beside the CPU workers.
 * It keeps up to g_gdepth units in flight in a ring of slots, head being
 * the oldest.  Each time round it tops the ring up from the segment queue,
 * then waits for the head unit and acts on the outcome:
 *   done      prove its survivors (gpu_results) and complete its segments
 *   overflow  enlarge the slot's lists and queue the unit again; if the
 *             lists can't grow, search the unit on the CPU
 *   failed    queue it again, up to GPU_RETRIES times, then search it on
 *             the CPU (cpu_segment, with this thread's scratch)
 * A redone unit is queued behind the units already in flight, and the
 * worker waits for it before going on, so it completes units in the order
 * it claimed them.  Once claim_segments has nothing more (the range is
 * done, a stop was asked for, or under --first no shape needs the next
 * segment), the worker finishes the units in flight and returns.
 *
 * Inputs:
 *   arg    unused
 * Outputs:
 *   NULL.  Hits go to segment_done, as from the CPU workers.
 * Side effects:
 *   Claims segments; queues GPU work; notes GPU failures and list growth
 *   (note, log_note); completes segments (segment_done: output, --first
 *   candidates, the frontier); decrements g_active when it returns.
 * Failure modes:
 *   GPU failures are retried and then left to the CPU, as above, so they
 *   cost time, not results; that includes a failed submission and
 *   survivors that cannot be read back (cu_list).  Lists that cannot grow
 *   send the unit to the CPU and leave the slot its old lists.  If the
 *   scratch for CPU searches cannot be allocated, die_oom ends the program
 *   before any unit is claimed.
 * Thread safety:
 *   One GPU worker per process: the slots, g_bq and gapsieve_cuda.cu's
 *   state are its alone.  It shares only claim_segments and segment_done,
 *   and what they lock, with the CPU workers.
 */
static void *gpu_worker(void *arg)
{
    (void)arg;
    struct scratch x;                   /* for segments the GPU gives up on */
    if (scratch_init(&x))
        die_oom("the GPU thread's scratch");
    struct hit *hits = NULL;
    size_t nh = 0, ch = 0;
    /* head: the oldest slot in flight; nfly: units in flight; more: claims
       may still succeed */
    int head = 0, nfly = 0, more = 1;

    for (;;) {
        /*
         * Fill the ring: claim the next unit into the slot after the last
         * one in flight and queue it.  A unit starting above g_hi (possible
         * only when the whole range lies below the sieve region) has no GPU
         * work, but still takes its turn in the ring.
         */
        while (more && nfly < g_gdepth) {
            int k = (head + nfly) % g_gdepth;
            struct gpu_slot *X = &g_slot[k];
            if (!claim_segments(&X->s, &X->ns, (uint64_t)g_gunit, X->need)) {
                more = 0;
                break;
            }
            X->base = g_sieve_lo + (u128)X->s * g_segsize;
            X->tries = 0;
            X->queued = 0;
            if (X->base <= g_hi && gpu_encode(k) != 0)
                X->queued = -1;         /* submit failed: counts as a failure */
            nfly++;
        }
        /* nothing to claim and nothing in flight: done */
        if (!nfly)
            break;

        /*
         * The oldest unit.  gpu: it had GPU work (a failed submission
         * included).  r: 0 done (or no GPU work), 1 a list overflowed, -1
         * failed, and below, -2 for lists that can't grow.
         */
        int k = head;
        struct gpu_slot *X = &g_slot[k];
        uint32_t stat[2] = { 0, 0 }, nfin[2] = { 0, 0 };
        int gpu = X->queued != 0;
        int r = X->queued < 0 ? -1 : gpu ? gpu_wait(k, stat, nfin) : 0;
        if (r == 1) {
            /*
             * The sieve counts every candidate, even past the lists' end, so
             * stat is the exact size the redone unit needs: grow the lists
             * to the largest needed shape's count plus a quarter plus 1024.
             * The redo is not counted as a failure.  A failed cu_grow keeps
             * the old lists, X->cap keeps the old capacity, and the slot
             * takes the next unit as usual.
             */
            uint32_t need = X->cap;
            for (int d = 0; d < 2; d++)
                if (X->need[d] && stat[d] > need)
                    need = stat[d];
            uint64_t cap = (uint64_t)need + need / 4 + 1024;
            if (cap > UINT32_MAX / 2 || cu_grow(k, (uint32_t)cap)) {
                note("gapsieve: GPU candidate lists cannot grow to %" PRIu64
                     "; searching segments %" PRIu64 "-%" PRIu64 " on the CPU\n",
                     cap, X->s, X->s + X->ns - 1);
                r = -2;
            } else {
                X->cap = (uint32_t)cap;
                log_note("GPU candidate lists enlarged to %" PRIu64 "\n", cap);
                if (gpu_encode(k) != 0)
                    X->queued = -1;
                continue;
            }
        }
        /*
         * The survivors of each needed shape that has any.  If they cannot
         * be read (the copy back failed, or no host memory for a long
         * list), the unit counts as a failed try, like a failed run.
         */
        const uint64_t *lst[2] = { NULL, NULL };
        for (int d = 0; d < 2 && r == 0 && gpu; d++)
            if (X->need[d] && nfin[d] && !(lst[d] = cu_list(k, d, nfin[d])))
                r = -1;
        /*
         * A failed unit is queued again, behind the units in flight, up to
         * GPU_RETRIES times: 1 + GPU_RETRIES attempts in all.  After the
         * last it falls through to the CPU.
         */
        if (r == -1 && ++X->tries <= GPU_RETRIES) {
            log_note("GPU work failed on segments %" PRIu64 "-%" PRIu64
                     "; redoing them (try %d)\n", X->s, X->s + X->ns - 1, X->tries + 1);
            if (gpu_encode(k) != 0)
                X->queued = -1;
            continue;
        }
        if (r == -1)
            note("gapsieve: the GPU failed segments %" PRIu64 "-%" PRIu64
                 " %d times; searching them on the CPU\n", X->s, X->s + X->ns - 1,
                 X->tries);
        /*
         * Complete the unit's segments in order.  After a failure (r < 0)
         * each is searched on the CPU; one that a stop interrupts is left
         * unfinished.  Otherwise segment 0's
         * strip below the sieve region, if this is segment 0, is scanned
         * directly, and the GPU's survivors in the segment are proved.
         * need is a copy because cpu_segment drops a shape that a lower
         * --first hit has made pointless.
         */
        for (uint64_t g = 0; g < X->ns; g++) {
            int need[2] = { X->need[0], X->need[1] };
            int complete = 1;
            nh = 0;
            if (r < 0) {
                complete = cpu_segment(&x, X->s + g, need, &hits, &nh, &ch);
            } else {
                segment_strip(X->s + g, need, &hits, &nh, &ch);
                if (gpu)
                    gpu_results(k, g, nfin, lst, &hits, &nh, &ch);
            }
            if (complete)
                segment_done(X->s + g, need, hits, nh);
        }
        head = (head + 1) % g_gdepth;
        nfly--;
    }
    free(hits);
    scratch_free(&x);
    /* tells the monitor in main this worker is done */
    __atomic_sub_fetch(&g_active, 1, __ATOMIC_RELEASE);
    return NULL;
}
