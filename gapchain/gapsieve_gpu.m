/*
 * gapsieve_gpu.m -- gapsieve with a Metal GPU search, for macOS.  This file
 * is the whole program: it includes gapsieve.c, which declares the three
 * functions below when GAPSIEVE_GPU is defined (gpu_setup, gpu_name and
 * gpu_worker), and adds one worker thread that feeds segments to the GPU
 * from the same queue the CPU threads use, so checkpoints, --first,
 * statistics and the status line are unchanged.
 *
 * The GPU takes a unit of GPU_UNIT consecutive segments at a time: for each
 * shape it sieves every class of every segment and screens every candidate
 * with the base-2 strong test (gapsieve.metal, embedded at build time); the
 * CPU then proves the rare survivors with chain_verify, exactly as it does
 * its own, and completes the unit's segments one by one.  A segment alone
 * left the GPU waiting on dispatches and barriers for about half its time,
 * and on an M2 Ultra its speed swung with the load on the CPU; units give
 * each dispatch several times the work.  GPU_SPLIT screening rounds compact
 * the list member by member, then one kernel tests the members left.  Two
 * units stay in flight, so the next one is always queued while the host
 * collects the last.  One's sieve overlaps the other's screening only when
 * units are free to overlap (GAPSIEVE_GPU_ORDER=0 or 2): by default they
 * run one after the other (see gpu_encode).  Every command buffer's status
 * is checked.  A failed unit is redone, up to GPU_RETRIES times, and if it
 * fails once more (GPU_RETRIES + 1 failures in all) its segments are
 * searched on the CPU instead; a candidate list that overflows is enlarged
 * and the unit redone.
 *
 * Tuning: GAPSIEVE_GPU_UNIT, GAPSIEVE_GPU_SPLIT, GAPSIEVE_GPU_DEPTH and
 * GAPSIEVE_GPU_DENSE override the four defaults below (GAPSIEVE_GPU_ORDER
 * too, see gpu_encode), and GAPSIEVE_GPU_PROF=1 reports where the GPU's time
 * went.  Test hooks: GAPSIEVE_GPU_FAIL=N treats every Nth unit the host
 * waits for as failed (every Nth command buffer, while a unit has only
 * one), and GAPSIEVE_GPU_CAP=N starts with N-entry candidate lists.  The
 * details are under Environment, below.
 *
 * Build (macOS): make.  The Makefile embeds gapsieve.metal with xxd (see
 * Build, below).
 *
 * Where it plugs in.  With --gpu, gapsieve.c's main calls gpu_setup once,
 * after wheel_init, sieve_primes_init, presieve_init and any resume, and
 * before any worker starts; if it returns a message, main prints
 * "gapsieve: cannot use the GPU: <message>" and exits with status 1.
 * gpu_name names the device in the opening banner.  main then runs
 * gpu_worker as thread 0, beside -t CPU worker threads (by default all the
 * online cores but two; -t 0 leaves the GPU's thread alone), counts it in
 * g_active like the others and joins it at the end.
 *
 * Units.  claim_segments gives gpu_worker the next g_gunit segment numbers
 * at once (fewer at the end of the range) from g_next_seg, the counter the
 * CPU workers take one segment at a time from, with one need[] for them
 * all: the shapes searched, less, under --first, any whose best candidate
 * so far lies at or below the unit's first segment.  A segment is KBLOCKS
 * turns of the wheel, so a unit's segments all have the same classes, and
 * a unit is one longer stretch of each class.  g_gunit is GPU_UNIT, or
 * GAPSIEVE_GPU_UNIT, shrunk by gpu_setup if need be so that a unit's
 * expected candidates plus 25% fit in about GPU_LIST list entries (but
 * never below one segment).
 *
 * The pipeline.  gpu_encode records a unit's work with no host round trip.
 * The host first writes bq, each segment's base mod each sieve prime; then,
 * for each shape the unit needs, in order:
 *
 *   host            sp[d] = the shape's gpu_params; c0[d] = 0
 *   roffs_kernel    bq -> roff[d]: where each class of each segment starts
 *                   in each pattern group's pattern
 *   sieve_kernel    roff[d] and the patterns -> l0[d], c0[d]: every
 *                   candidate no pattern rules out, as an offset from the
 *                   unit's base
 *
 * Then, shape by shape, the screening, member by member: GPU_SPLIT rounds
 * of
 *
 *   prep_kernel     input count -> args[d], the next dispatch's size; the
 *                   output count = 0; in the first round, stat[d] = the
 *                   sieve's raw count
 *   pass_kernel     input list -> output list: the candidates whose member
 *                   passes the base-2 strong test
 *
 * and a last round of prep_kernel and tail_kernel, which tests all the
 * members left, stopping at each candidate's first failure.  Each round
 * reads one list (l0/c0 or l1/c1) and writes the other, so the two swap
 * roles every round, and fin[d] records which one ends with the
 * survivors.  The screening kernels take their size from args[d] (indirect
 * dispatch), so the GPU sizes every round itself.  Buffer memory barriers
 * separate dependent dispatches.  It is all one command buffer, except
 * under GAPSIEVE_GPU_PROF or GAPSIEVE_GPU_ORDER=2, which give the sieves
 * (both shapes' roffs_kernel and sieve_kernel) a command buffer of their
 * own.
 *
 * Order.  Units that ran side by side slowed each other badly, so by
 * default every unit writes the one-word buffer g_bOrder (in roffs_kernel
 * and in every prep_kernel), and Metal's hazard tracking starts each unit
 * only once the one before it is done.  The next unit is committed before
 * the host waits for the current one (with GPU_DEPTH of 2 or more), so the
 * GPU has work queued while the host collects results.  GAPSIEVE_GPU_ORDER=0
 * lets units overlap; 2 orders only their sieves, so one unit's screening
 * can overlap the next one's sieve.
 *
 * Completion.  gpu_worker waits for its units in the order it claimed them
 * (gpu_wait).  For a unit that succeeded it completes the segments in
 * order: segment_strip (the direct scan below the sieve region, which only
 * segment 0 can own), gpu_results (each GPU survivor in the segment proved
 * on the CPU with chain_verify_inc or chain_verify_dec and kept with
 * add_hit), then segment_done, which prints and counts the hits, or under
 * --first records the segment's best candidate, and advances the frontier
 * that checkpoints save.  So a segment is finished only after its whole
 * unit is: a checkpoint never counts a segment still on the GPU, and a
 * resume searches such segments again.
 *
 * Failures.  A unit fails when Metal makes no command buffer or encoder
 * for it, when a command buffer's status is not Completed, or when
 * GAPSIEVE_GPU_FAIL says so; it is then redone, up to GPU_RETRIES times
 * (each redo logged with log_note), and after one more failure its
 * segments are searched by cpu_segment on the GPU's thread (with a note on
 * stderr and in the log).  No failure lets a unit's segments be completed
 * unsearched.  A list overflow (the sieve's raw count, kept in stat[d],
 * above cap) grows the slot's lists to that count plus 25% plus 1024
 * entries and redoes the unit; if they cannot grow (past UINT32_MAX / 2
 * entries, or out of memory), the unit goes to the CPU and the slot keeps
 * its old lists.  A failure in gpu_setup ends the run before the search
 * starts, and running out of host memory ends it through die_oom.
 *
 * Memory.  Every buffer comes from gpu_buf: shared storage, which the host
 * reads and writes in place through .contents, with Metal's default hazard
 * tracking.  gpu_setup makes them all, and they last until the process
 * exits:
 *
 *   g_bGroups       per pattern group, 4 uint32: P, first, n, and the
 *                   offset in 64-bit words of its pattern in g_bPat[d]
 *   g_bQ, g_bQinv, g_bCrt   per sieve prime i, a uint32: g_q[i],
 *                   W^-1 mod g_q[i], and g_crt[i] (below P <= 2^24)
 *   g_bPat[d]       shape d's patterns, back to back, each P + KBLOCKS +
 *                   128 bits rounded up to 64-bit words; a set bit allows
 *   g_bRes[d]       shape d's A admissible residues mod W, uint32
 *   g_bOrder        one uint32 that every ordered unit writes; nobody
 *                   reads it
 *
 * and, in each of the g_gdepth slots (struct gpu_slot), buffers sized for
 * g_gunit segments: bq, own, and per shape sp, roff, l0, c0, l1, c1, args
 * and stat, described with the struct.
 *
 * Limits.  The host's positions are 128-bit (u128); the GPU gets the unit's
 * base as two 64-bit words and candidates as 64-bit offsets from it (a unit
 * spans under 2^48).  Every number the GPU tests is odd and below
 * PSI13 < 2^82, since main lowers --end so that every member is, and sprp3,
 * the GPU's base-2 test, is valid below 2^94.  Counts are 32-bit, and a
 * list grows to at most UINT32_MAX / 2 entries.  W (below W_CAP, 3e7) and
 * each pattern period (at most 2^24) travel as 32-bit words.  The GPU has
 * no strike stage, so every sieve prime up to --depth must be pre-sieved
 * (gpu_setup checks; in practice --depth equals --presieve, as by
 * default).  roffs_kernel's threadgroups are g_ngroups threads wide, and
 * Apple GPUs allow at most 1024, so --presieve of 10859 or more (over 1024
 * pattern groups) would make an invalid dispatch; nothing checks for it.
 *
 * Environment, read once, by gpu_setup.  For the first six, unset or empty
 * means the default, a value outside the range is clamped to it, and text
 * that is not a number reads as 0 before clamping; the two test hooks are
 * read as unsigned numbers and not clamped.
 *
 *   GAPSIEVE_GPU_UNIT=N    segments per unit, 1..64 (GPU_UNIT, 16), before
 *                          the shrinking above
 *   GAPSIEVE_GPU_SPLIT=N   one-member rounds before tail_kernel, 0..1000
 *                          (GPU_SPLIT, 3); 0 leaves every member to
 *                          tail_kernel, and N at or above the chain length
 *                          gives every member a round and no tail
 *   GAPSIEVE_GPU_DEPTH=N   units in flight, 1..8 (GPU_DEPTH, 2)
 *   GAPSIEVE_GPU_DENSE=N   pattern groups the sieve applies to every word
 *                          before it gathers the nonzero ones, 1..1000 and
 *                          at most the number of groups (GPU_DENSE, 3)
 *   GAPSIEVE_GPU_ORDER=N   1 (default): units one at a time; 0: free to
 *                          overlap; 2: only their sieves in order
 *   GAPSIEVE_GPU_PROF=1    note the expected candidates and the unit and list
 *                          sizes at the start; time each unit's sieves and
 *                          screening apart, and report per segment when the
 *                          search ends
 *   GAPSIEVE_GPU_FAIL=N    test hook: every Nth unit waited for fails, its
 *                          results unread (0, empty or unset: none)
 *   GAPSIEVE_GPU_CAP=N     test hook: lists of N entries to start with, in
 *                          place of the estimate (empty or unset: the
 *                          estimate; 0 or not a number: 1 entry; past
 *                          32 bits: clamped)
 *
 * None of them changes the results (README_SIEVE.md).
 *
 * Build (macOS): make runs
 *
 *   xxd -i gapsieve.metal > gapsieve_metal.h
 *   $(CC) $(CFLAGS) -fobjc-arc -pthread -o gapsieve gapsieve_gpu.m
 *       -framework Metal -framework Foundation
 *
 * and make GPU=0 builds the CPU-only program from gapsieve.c alone.  The
 * generated gapsieve_metal.h holds gapsieve.metal's text as
 * gapsieve_metal[] and gapsieve_metal_len; never edit it.  gpu_setup
 * compiles that text at run time, so the binary stands alone, and a
 * mistake in gapsieve.metal shows up only when gapsieve runs with --gpu.
 * The code relies on ARC (-fobjc-arc) to release Metal objects, as when
 * gpu_lists replaces a slot's lists.
 *
 * Threads.  gpu_setup runs on the main thread before any worker exists;
 * after that only gpu_worker's thread touches this file's state and the
 * GPU.  It meets the CPU workers only through gapsieve.c's own locked or
 * atomic calls (claim_segments, segment_done, note, log_note).
 */

/* gapsieve.c first, with only GAPSIEVE_GPU defined before it: that makes
   it declare gpu_setup, gpu_name and gpu_worker, and makes main use them */
#define GAPSIEVE_GPU 1
#include "gapsieve.c"

#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
/* gapsieve_metal[] and gapsieve_metal_len: gapsieve.metal's text, as bytes,
   generated by make with xxd -i */
#include "gapsieve_metal.h"

/*
 * Defaults and limits.  The first four are the defaults that
 * GAPSIEVE_GPU_UNIT, _SPLIT, _DEPTH and _DENSE override:
 *
 *   GPU_UNIT       segments per unit, before gpu_setup shrinks units to
 *                  keep their lists near GPU_LIST entries
 *   GPU_SPLIT      screening rounds of one member each (pass_kernel)
 *                  before tail_kernel tests all the members left; three
 *                  measured best (README_SIEVE.md)
 *   GPU_DEPTH      units in flight: committed and not yet collected
 *   GPU_DENSE      pattern groups sieve_kernel applies to every word before
 *                  it gathers the nonzero ones; three measured best
 *   GPU_MAXUNIT    the most segments GAPSIEVE_GPU_UNIT may ask for
 *   GPU_LIST       about the most entries a unit's lists need: the target
 *                  gpu_setup sizes units for.  It is not a cap: a unit of
 *                  one segment, GAPSIEVE_GPU_CAP or an overflow can make
 *                  the lists longer
 *   GPU_MAXDEPTH   the slots in g_slot, so the most GAPSIEVE_GPU_DEPTH may
 *                  ask for
 *   GPU_RETRIES    how many times a unit is redone after its command
 *                  buffer fails, before its segments go to the CPU
 */
#define GPU_UNIT 16             /* segments per unit */
#define GPU_SPLIT 3             /* screening rounds before tail_kernel */
#define GPU_DEPTH 2             /* units in flight */
#define GPU_DENSE 3             /* pattern groups sieved before compacting */
#define GPU_MAXUNIT 64
#define GPU_LIST (1u << 23)     /* about the most entries a unit's lists need */
#define GPU_MAXDEPTH 8
#define GPU_RETRIES 3

/*
 * struct gpu_params -- one unit of one shape, as the kernels see it.
 *
 * gpu_encode writes one per shape the unit needs into the slot's sp[d]
 * buffer, and roffs_kernel, sieve_kernel, pass_kernel and tail_kernel read
 * it as struct segparams (buffer 0).  The two must stay identical, field
 * for field: four 64-bit fields, then ten 32-bit ones, 72 bytes with no
 * hidden padding.
 *
 *   base_lo, base_hi   the unit's base (segment s's start), low and high
 *                      64 bits; candidates are offsets from it
 *   lim                the largest offset a listed candidate may have: the
 *                      smaller of g_hi - base (no head past --end) and the
 *                      unit's span less one
 *   segsize            g_segsize = KBLOCKS * W, a segment's length
 *   W                  the wheel modulus g_W (below W_CAP, so 32 bits do)
 *   bmodW              base mod W, which places every class in the unit
 *   A                  the shape's number of classes, g_sh[d].A
 *   ngroups            pattern groups, g_ngroups
 *   nps                sieve primes, g_nps (equal to g_nq here)
 *   k                  the chain length g_k; no kernel reads it
 *   cap                entries in each candidate list (the slot's cap)
 *   nseg               segments in the unit (the slot's ns); no kernel
 *                      reads it, since the grid's third dimension carries it
 *   dense              g_gdense, pattern groups sieved before compacting
 *   pad                0; brings the 32-bit fields to an even number
 */
struct gpu_params {             /* segparams in gapsieve.metal */
    uint64_t base_lo, base_hi, lim, segsize;
    uint32_t W, bmodW, A, ngroups, nps, k, cap, nseg;
    uint32_t dense, pad;
};

/*
 * struct gpu_slot -- one unit in flight, and the buffers it runs in.
 *
 * gpu_setup makes g_gdepth slots, with buffers sized for g_gunit segments;
 * gpu_worker uses them as a ring and reuses a slot only after its last
 * unit has been collected.  The arrays are indexed by shape, INC (0) or
 * DEC (1); a shape not searched has nil buffers.
 *
 *   bq          g_gunit x g_nps uint32: [g * g_nps + i] = segment g's base
 *               mod g_q[i]; written by gpu_encode, read by roffs_kernel
 *   own         one uint32 the kernels write in place of g_bOrder when the
 *               unit is not to be ordered (GAPSIEVE_GPU_ORDER=0, or =2 for
 *               prep_kernel); writing it orders nothing, since a slot's
 *               next unit is encoded only after its last one is collected
 *   sp[d]       the shape's gpu_params
 *   roff[d]     g_gunit x A x g_ngroups uint32: [(g * A + j) * g_ngroups +
 *               gi] = where class j of segment g starts in group gi's
 *               pattern; written by roffs_kernel, read by sieve_kernel
 *   l0[d], c0[d]   list 0, cap uint64 offsets from base in no particular
 *               order, and its count: the sieve's output (the host zeroes
 *               c0 first), then that of rounds 2, 4, ...
 *   l1[d], c1[d]   list 1 and its count: the output of rounds 1, 3, ...
 *   args[d]     3 uint32, MTLDispatchThreadgroupsIndirectArguments: the
 *               threadgroups prep_kernel asks for the next round
 *   stat[d]     the sieve's raw count, saved by the shape's first
 *               prep_kernel; above cap, list 0 overflowed
 *   cap         entries in each list, the same for both shapes
 *   cb          the unit's command buffer, or under GAPSIEVE_GPU_PROF or
 *               GAPSIEVE_GPU_ORDER=2 its screening alone; nil when the
 *               unit has no GPU work or its encoding failed, and again
 *               once gpu_wait is done
 *   cbs         the sieves' command buffer under GAPSIEVE_GPU_PROF or
 *               GAPSIEVE_GPU_ORDER=2, else nil
 *   s, ns       the unit: segments s .. s+ns-1, ns <= g_gunit
 *   base        segment s's base, g_sieve_lo + s * g_segsize
 *   need[d]     whether the unit searches shape d (claim_segments)
 *   fin[d]      which list holds shape d's survivors: 1 = l1/c1, 0 = l0/c0
 *   tries       how many times the unit's GPU work has failed
 *   gpu         1 if the unit has GPU work: its base is at most g_hi.  0
 *               only when the whole range lies below the sieve region, so
 *               the unit's one segment needs just its direct strip
 *   bad         1 if the last gpu_encode failed (Metal made no command
 *               buffer or encoder): the unit then counts as a failed try,
 *               never as one without GPU work
 */
/* one unit in flight; each shape has its own lists and counters */
struct gpu_slot {
    id<MTLBuffer> bq;           /* each segment's base mod each sieve prime */
    id<MTLBuffer> own;          /* written in place of g_bOrder */
    id<MTLBuffer> sp[2], roff[2], l0[2], c0[2], l1[2], c1[2], args[2], stat[2];
    uint32_t cap;               /* entries in each list */
    id<MTLCommandBuffer> cb;    /* nil: none committed (see gpu, bad) */
    id<MTLCommandBuffer> cbs;   /* GAPSIEVE_GPU_PROF: the sieves, apart */
    uint64_t s, ns;             /* segments s .. s+ns-1 */
    u128 base;                  /* segment s's base */
    int need[2], fin[2], tries; /* fin: the survivors are in list 1 */
    int gpu, bad;               /* has GPU work; its encoding failed */
};

/* the Metal device (MTLCreateSystemDefaultDevice) and the one command
   queue every unit's command buffers are committed to */
static id<MTLDevice> g_dev;
static id<MTLCommandQueue> g_queue;
/* the five kernels' compute pipelines, from gapsieve.metal */
static id<MTLComputePipelineState> g_pRoffs, g_pSieve, g_pPrep, g_pPass, g_pTail;
/* read-only once gpu_setup has filled them: the pattern groups, the sieve
   primes q, W^-1 mod q and their CRT coefficients, and per shape the
   patterns and the admissible residues mod W (see the header's Memory) */
static id<MTLBuffer> g_bGroups, g_bQ, g_bQinv, g_bCrt, g_bPat[2], g_bRes[2];
static id<MTLBuffer> g_bOrder;  /* written by every unit: see gpu_encode */
/* GAPSIEVE_GPU_ORDER: 1 orders whole units through g_bOrder, 2 only their
   sieves, 0 nothing */
static int g_gorder = 1;
/* the ring of units in flight; gpu_worker uses the first g_gdepth */
static struct gpu_slot g_slot[GPU_MAXDEPTH];
/* the settings in force: segments per unit, one-member screening rounds,
   units in flight, and pattern groups sieved before compacting */
static int g_gunit = GPU_UNIT, g_gsplit = GPU_SPLIT, g_gdepth = GPU_DEPTH;
static uint32_t g_gdense = GPU_DENSE;
/* the device's name, for gpu_name */
static char g_gpuname[128];
/* GAPSIEVE_GPU_FAIL's N (0: off), and the units gpu_wait has judged while
   it is on */
static uint64_t g_failevery, g_ncb;

/* GAPSIEVE_GPU_PROF: GPU seconds in the sieves and the screening, and the
   span from the first command buffer's start to the last one's end */
/* g_prof is the flag; g_tsieve and g_tpass sum the sieves' and the
   screening's GPU seconds; g_tspan0 (-1 until the first unit) and
   g_tspan1 are the earliest sieve start and the latest screening end;
   g_nprof counts the segments timed and g_ncand the sieve's raw
   candidates in them, both shapes together */
static int g_prof;
static double g_tsieve, g_tpass, g_tspan0 = -1, g_tspan1;
static uint64_t g_nprof, g_ncand;

/*
 * gpu_name -- the Metal device's name, for gapsieve.c's banner.
 *
 * main calls it once, after gpu_setup succeeds, for its opening line "GPU
 * (<name>) plus N CPU threads".
 *
 * Inputs:
 *   None.
 * Outputs:
 *   g_gpuname: the name gpu_setup copied from the device, cut to 127
 *   bytes; empty if gpu_setup never got that far.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread; g_gpuname does not change after gpu_setup.
 */
static const char *gpu_name(void)
{
    return g_gpuname;
}

/*
 * gpu_buf -- a new buffer that the CPU and the GPU share.
 *
 * Every buffer in this file comes from here.  Shared storage means the host
 * reads and writes the buffer in place through .contents, with no copies
 * (Apple GPUs use the CPU's memory).  The options leave Metal's hazard
 * tracking at its default, so Metal keeps work that writes the same buffer
 * in order, which gpu_encode's use of g_bOrder relies on.
 *
 * Inputs:
 *   len      bytes; 0 asks for 16 instead, so an empty array still gets a
 *            buffer
 * Outputs:
 *   the buffer, owned under ARC; nil if Metal could not make it.
 * Side effects:
 *   allocates memory on g_dev, which must be set.
 * Failure modes:
 *   returns nil, without a message.  Only gpu_lists checks the result.
 * Thread safety:
 *   Main thread (gpu_setup), or the GPU's thread (gpu_lists).
 */
static id<MTLBuffer> gpu_buf(size_t len)
{
    return [g_dev newBufferWithLength:len ? len : 16
                              options:MTLResourceStorageModeShared];
}

/*
 * gpu_lists -- give a slot new candidate lists of cap entries per shape.
 *
 * Each shape searched gets two lists, l0 and l1, of cap 64-bit offsets
 * (cap * 8 bytes each), which the screening rounds ping-pong between.  The
 * counts (c0, c1) are untouched.  gpu_setup calls it for every slot, and
 * gpu_worker to enlarge a slot's lists after an overflow.
 *
 * Inputs:
 *   X        the slot, with no unit on the GPU
 *   cap      entries per list, at least 1
 * Outputs:
 *   0, with X->cap = cap; -1 if a buffer could not be made.
 * Side effects:
 *   on success, replaces X->l0[d] and X->l1[d] for every shape with
 *   g_sh[d].on (ARC releases the old ones) and sets X->cap.  The new lists
 *   are all made before any old one is let go, so both sets exist for a
 *   moment.
 * Failure modes:
 *   returns -1, without a message, if Metal cannot make a buffer.  The slot
 *   is then untouched: its old lists and X->cap stay valid, so its later
 *   units still run (and the unit that wanted the bigger lists goes to the
 *   CPU).
 * Thread safety:
 *   Only for a slot with no unit on the GPU: gpu_setup's, or the one
 *   gpu_worker has just waited for.
 */
static int gpu_lists(struct gpu_slot *X, uint32_t cap)
{
    id<MTLBuffer> n0[2] = { nil, nil }, n1[2] = { nil, nil };
    for (int d = 0; d < 2; d++) {
        if (!g_sh[d].on)
            continue;
        n0[d] = gpu_buf((size_t)cap * 8);
        n1[d] = gpu_buf((size_t)cap * 8);
        if (!n0[d] || !n1[d])
            return -1;              /* the slot keeps its old lists */
    }
    for (int d = 0; d < 2; d++) {
        X->l0[d] = n0[d];
        X->l1[d] = n1[d];
    }
    X->cap = cap;
    return 0;
}

/*
 * gpu_expect -- the sieve's expected candidates per segment for one shape.
 *
 * the sieve's expected candidates per segment for shape d: the classes,
 * times the fraction of each pattern's period left standing.  A segment
 * holds A * KBLOCKS numbers in the shape's classes; group g's pattern lets
 * through the set bits among its first P, out of P, and the groups'
 * periods are coprime to each other and to W, so the fractions multiply.
 * It ignores the cut at --end.  The estimate is exact on average
 * (README_SIEVE.md: 102,968 predicted against 102,958 measured per segment
 * at -l 17).  gpu_setup sizes the units and lists from it.
 *
 * Inputs:
 *   d        INC or DEC, a shape being searched (g_sh[d].on): only then
 *            do its patterns exist
 *   globals  g_sh[d].A, g_groups (P, pat[d]), g_ngroups, KBLOCKS
 * Outputs:
 *   the expected number of sieve survivors in one segment.
 * Side effects:
 *   None.
 * Failure modes:
 *   None; for a shape not searched it would read NULL patterns, which is
 *   why gpu_setup tests g_sh[d].on first.
 * Thread safety:
 *   Main thread (gpu_setup); it reads setup data only.
 */
static double gpu_expect(int d)
{
    double f = (double)g_sh[d].A * KBLOCKS;
    for (uint32_t g = 0; g < g_ngroups; g++) {
        const uint64_t *p = g_groups[g].pat[d];
        uint64_t P = g_groups[g].P, n = 0;
        /* set bits in the first P: whole words, then the partial last one
           masked to its P % 64 low bits */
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
 *   def, or the variable read with atoi and clamped to [lo, hi]; text that
 *   is not a number reads as 0 before clamping.
 * Side effects:
 *   None.
 * Failure modes:
 *   None reported: a bad or out-of-range value is clamped silently.
 * Thread safety:
 *   Main thread (gpu_setup).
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
 * gpu_setup -- open the GPU, build the kernels and make every buffer.
 *
 * Called once by main under --gpu, on the main thread, after wheel_init,
 * sieve_primes_init, presieve_init and any resume, before the workers
 * start.  In order, it checks that every sieve prime is pre-sieved (the
 * GPU has no strike stage); opens the default Metal device; compiles the
 * kernel source embedded from gapsieve.metal and makes a pipeline for each
 * of the five kernels; makes the command queue; copies the pattern groups,
 * the sieve primes with their constants, and each shape's patterns and
 * residues into shared buffers; reads the GAPSIEVE_GPU_* settings; sizes
 * the units and the candidate lists from gpu_expect; and makes g_gdepth
 * slots of per-unit buffers.
 *
 * Inputs:
 *   globals  from gapsieve.c's setup: g_nps, g_nq, g_q, g_qinv, g_crt,
 *            g_groups, g_ngroups, g_sh[d] (on, A, res); gapsieve_metal[]
 *            and gapsieve_metal_len
 *   environment  GAPSIEVE_GPU_UNIT, _SPLIT, _DEPTH, _DENSE, _PROF, _ORDER,
 *            _CAP and _FAIL (see the header)
 * Outputs:
 *   NULL on success; otherwise why the GPU cannot be used, a string
 *   constant or the static msg, which main prints as "gapsieve: cannot use
 *   the GPU: ..." before it exits with status 1.
 * Side effects:
 *   sets g_dev, g_gpuname, g_queue, the five pipelines, g_bGroups, g_bQ,
 *   g_bQinv, g_bCrt, g_bPat[d], g_bRes[d], g_bOrder, g_gunit, g_gsplit,
 *   g_gdepth, g_gdense, g_prof, g_gorder, g_failevery and g_slot[0 ..
 *   g_gdepth-1]; allocates GPU memory that is never freed; under
 *   GAPSIEVE_GPU_PROF, notes the expected candidates, the unit size and
 *   the list size (stderr and the log).
 * Failure modes:
 *   returns a message when a sieve prime is not pre-sieved ("the GPU sieve
 *   needs --depth equal to --presieve"), when there is no Metal device,
 *   when the kernels do not compile (with Metal's error text), when a
 *   kernel or its pipeline is missing (without Metal's text), when the
 *   pattern groups would make roffs_kernel's threadgroups larger than the
 *   device allows (a --presieve in the tens of thousands) or the device
 *   allows fewer than 256 threads a threadgroup, when Metal makes no
 *   command queue, and when any buffer or the host table cannot be
 *   allocated ("out of GPU memory", "out of memory").  An early return
 *   leaves what it made so far; main exits at once.
 * Thread safety:
 *   Main thread only, before any worker exists.
 */
static const char *gpu_setup(void)
{
    static char msg[512];
    /* the GPU has no strike stage: every sieve prime must be in a pattern */
    if (g_nps != g_nq)
        return "the GPU sieve needs --depth equal to --presieve";
    g_dev = MTLCreateSystemDefaultDevice();
    if (!g_dev)
        return "no Metal device";
    snprintf(g_gpuname, sizeof g_gpuname, "%s", g_dev.name.UTF8String);

    /* the kernels, compiled now from the text make embedded */
    NSError *err = nil;
    NSString *src = [[NSString alloc] initWithBytes:gapsieve_metal
                                             length:gapsieve_metal_len
                                           encoding:NSUTF8StringEncoding];
    id<MTLLibrary> lib = [g_dev newLibraryWithSource:src options:nil error:&err];
    if (!lib) {
        snprintf(msg, sizeof msg, "kernel compile failed: %s",
                 err.localizedDescription.UTF8String);
        return msg;
    }
    /* a pipeline per kernel, stored through pointers to the (strong)
       globals */
    id<MTLComputePipelineState> __strong *pp[] = {
        &g_pRoffs, &g_pSieve, &g_pPrep, &g_pPass, &g_pTail };
    const char *names[] = {
        "roffs_kernel", "sieve_kernel", "prep_kernel", "pass_kernel", "tail_kernel" };
    for (int i = 0; i < 5; i++) {
        id<MTLFunction> f = [lib newFunctionWithName:@(names[i])];
        *pp[i] = f ? [g_dev newComputePipelineStateWithFunction:f error:&err] : nil;
        if (!*pp[i]) {
            snprintf(msg, sizeof msg, "no pipeline for %s", names[i]);
            return msg;
        }
    }
    /* roffs_kernel runs threadgroups g_ngroups threads wide (see
       gpu_encode), the others threadgroups of 256: the pipelines must allow
       that many.  Many pattern groups (a --presieve in the tens of
       thousands) can pass the device's limit */
    unsigned long tg = (unsigned long)g_ngroups * (256 / g_ngroups ? 256 / g_ngroups : 1);
    if (tg > g_pRoffs.maxTotalThreadsPerThreadgroup) {
        snprintf(msg, sizeof msg, "%u pattern groups need %lu-thread threadgroups, "
                 "more than the GPU's %lu; use a smaller --presieve", g_ngroups,
                 tg, (unsigned long)g_pRoffs.maxTotalThreadsPerThreadgroup);
        return msg;
    }
    if (g_pSieve.maxTotalThreadsPerThreadgroup < 256 ||
        g_pPass.maxTotalThreadsPerThreadgroup < 256 ||
        g_pTail.maxTotalThreadsPerThreadgroup < 256)
        return "the GPU allows fewer than the 256 threads a threadgroup the kernels need";
    g_queue = [g_dev newCommandQueue];
    if (!g_queue)
        return "Metal could not make a command queue";

    /* the pattern groups; each shape's patterns back to back */
    /* group g's entry is P, first, n and its pattern's offset in 64-bit
       words.  A pattern is P + KBLOCKS + 128 bits, as presieve_init made
       it, so a class can read KBLOCKS bits from any rotation below P; the
       offsets are the same in both shapes' buffers */
    uint32_t *gi = calloc((size_t)g_ngroups * 4, sizeof *gi);
    if (!gi)
        return "out of memory";
    size_t words = 0;
    for (uint32_t g = 0; g < g_ngroups; g++) {
        gi[4 * g] = g_groups[g].P;
        gi[4 * g + 1] = g_groups[g].first;
        gi[4 * g + 2] = g_groups[g].n;
        gi[4 * g + 3] = (uint32_t)words;
        words += (size_t)(g_groups[g].P + KBLOCKS + 128 + 63) / 64;
    }
    g_bGroups = gpu_buf((size_t)g_ngroups * 16);
    if (!g_bGroups) {
        free(gi);
        return "out of GPU memory";
    }
    memcpy(g_bGroups.contents, gi, (size_t)g_ngroups * 16);
    free(gi);
    /* the sieve primes, W^-1 mod q and the CRT coefficients; g_crt is
       64-bit, but each is below its group's P <= 2^24, so 32 bits keep it
       exactly */
    g_bQ = gpu_buf(g_nps * 4);
    g_bQinv = gpu_buf(g_nps * 4);
    g_bCrt = gpu_buf(g_nps * 4);
    if (!g_bQ || !g_bQinv || !g_bCrt)
        return "out of GPU memory";
    memcpy(g_bQ.contents, g_q, g_nps * 4);
    memcpy(g_bQinv.contents, g_qinv, g_nps * 4);
    for (uint32_t i = 0; i < g_nps; i++)
        ((uint32_t *)g_bCrt.contents)[i] = (uint32_t)g_crt[i];
    /* per shape searched: its patterns at the offsets above, and its
       admissible residues mod W */
    for (int d = 0; d < 2; d++) {
        if (!g_sh[d].on)
            continue;
        g_bPat[d] = gpu_buf(words * 8);
        g_bRes[d] = gpu_buf(g_sh[d].A * 4);
        if (!g_bPat[d] || !g_bRes[d])
            return "out of GPU memory";
        for (uint32_t g = 0, w = 0; g < g_ngroups; g++) {
            uint32_t n = (uint32_t)((g_groups[g].P + KBLOCKS + 128 + 63) / 64);
            memcpy((uint64_t *)g_bPat[d].contents + w, g_groups[g].pat[d], (size_t)n * 8);
            w += n;
        }
        memcpy(g_bRes[d].contents, g_sh[d].res, g_sh[d].A * 4);
    }

    /* the settings (see the header's Environment) */
    g_gunit = gpu_env("GAPSIEVE_GPU_UNIT", GPU_UNIT, 1, GPU_MAXUNIT);
    g_gsplit = gpu_env("GAPSIEVE_GPU_SPLIT", GPU_SPLIT, 0, 1000);
    g_gdepth = gpu_env("GAPSIEVE_GPU_DEPTH", GPU_DEPTH, 1, GPU_MAXDEPTH);
    g_gdense = (uint32_t)gpu_env("GAPSIEVE_GPU_DENSE", GPU_DENSE, 1, 1000);
    if (g_gdense > g_ngroups)
        g_gdense = g_ngroups;
    g_prof = gpu_env("GAPSIEVE_GPU_PROF", 0, 0, 1);
    g_gorder = gpu_env("GAPSIEVE_GPU_ORDER", 1, 0, 2);
    g_bOrder = gpu_buf(4);
    if (!g_bOrder)
        return "out of GPU memory";
    /* short chains leave tens of millions of candidates a segment, so a
       unit's lists are sized from the patterns, with 25% to spare, and the
       unit shrinks to keep them near GPU_LIST entries */
    /* est is the larger shape's expectation, since both shapes share the
       list size; fit is how many segments' worth, plus 25%, fill GPU_LIST
       (the + 1 keeps an estimate of 0 harmless) */
    double est = 0;
    for (int d = 0; d < 2; d++)
        if (g_sh[d].on && gpu_expect(d) > est)
            est = gpu_expect(d);
    double fit = GPU_LIST / (1.25 * est + 1);
    if (g_gunit > fit)
        g_gunit = fit < 1 ? 1 : (int)fit;
    /* the list size: GAPSIEVE_GPU_CAP, or a unit's expected candidates plus
       25% and 4096 more.  That fits in 32 bits: 1.25 * est * g_gunit stays
       below GPU_LIST unless the unit is one segment, and est is at most
       A * KBLOCKS <= 24000 * 2^17, so 1.25 * est + 4096 < 3.94e9 */
    const char *e = getenv("GAPSIEVE_GPU_CAP");
    unsigned long long ecap = e && *e ? strtoull(e, NULL, 10) : 0;
    uint32_t cap = e && *e ? (ecap > UINT32_MAX ? UINT32_MAX : (uint32_t)ecap)
                           : (uint32_t)(1.25 * est * g_gunit) + 4096;
    if (g_prof)
        note("gapsieve: GPU expects %.0f candidates a segment; %d-segment units, "
             "lists of %u\n", est, g_gunit, cap);
    e = getenv("GAPSIEVE_GPU_FAIL");
    g_failevery = e ? strtoull(e, NULL, 10) : 0;
    /* each slot: bq for g_gunit segments, own, and per shape searched the
       params, the rotations (g_gunit x A x g_ngroups), the two counts, the
       indirect arguments (3 uint32) and stat; then the lists */
    for (int k = 0; k < g_gdepth; k++) {
        struct gpu_slot *X = &g_slot[k];
        X->bq = gpu_buf((size_t)g_gunit * g_nps * 4);
        X->own = gpu_buf(4);
        for (int d = 0; d < 2; d++) {
            if (!g_sh[d].on)
                continue;
            X->sp[d] = gpu_buf(sizeof(struct gpu_params));
            X->roff[d] = gpu_buf((size_t)g_gunit * g_sh[d].A * g_ngroups * 4);
            X->c0[d] = gpu_buf(4);
            X->c1[d] = gpu_buf(4);
            X->args[d] = gpu_buf(12);
            X->stat[d] = gpu_buf(4);
            if (!X->sp[d] || !X->roff[d] || !X->c0[d] || !X->c1[d] ||
                !X->args[d] || !X->stat[d])
                return "out of GPU memory";
        }
        if (!X->bq || !X->own || gpu_lists(X, cap ? cap : 1))
            return "out of GPU memory";
    }
    return NULL;
}

/*
 * gpu_encode -- encode and commit one unit's GPU work.
 *
 * Encode and commit one unit: for each shape it needs, the offsets, the
 * sieve and the screening, with no host round trip in between.  Units that
 * ran side by side slowed each other badly (an M2 Ultra fell from 735 to
 * 263 T/s), but a unit queued behind the running one keeps the GPU busy
 * while the host collects results.  So every unit writes g_bOrder, and
 * Metal's hazard tracking starts each one only once the one before it is
 * done.  (GAPSIEVE_GPU_ORDER=0 lets them overlap; 2 orders just the sieves.)
 *
 * The host first writes bq, each segment's base mod every sieve prime.
 * Then, per shape needed, it writes the shape's gpu_params, zeroes its
 * sieve count, and encodes roffs_kernel and sieve_kernel; then, per shape
 * needed, the screening: round after round of prep_kernel and a test
 * kernel, pass_kernel for each of the first g_gsplit members and
 * tail_kernel once for all the rest, each round reading one list and
 * writing the other.  A buffer memory
 * barrier follows every dispatch.  Every unit has one command buffer, or
 * two under GAPSIEVE_GPU_PROF or GAPSIEVE_GPU_ORDER=2 (the sieves, then
 * the screening).  Whether a unit is ordered is just which buffer its
 * kernels' order argument gets: g_bOrder, which every unit writes, or the
 * slot's own.  roffs_kernel writes g_bOrder unless GAPSIEVE_GPU_ORDER=0,
 * prep_kernel only when it is 1.
 *
 * Inputs:
 *   X        a slot with no unit on the GPU, with s, ns, base and need[]
 *            set, base <= g_hi, and lists of X->cap entries
 *   globals  g_hi, g_segsize, g_nps, g_q, g_W, g_k, g_ngroups, g_sh[d]
 *            (A, offs), g_gdense, g_gsplit, g_gorder, g_prof, the
 *            pipelines and the shared buffers
 * Outputs:
 *   0, with X->cb, and under profiling or GAPSIEVE_GPU_ORDER=2 X->cbs,
 *   committed, and X->fin[d] set for each shape needed.  Once the GPU is
 *   done: shape d's survivors, offsets from X->base, in list fin[d] (l1/c1
 *   if 1, else l0/c0); stat[d] = the sieve's raw count; roff[d], args[d]
 *   and the other list hold intermediate results.
 *   -1 if Metal made no command buffer or no encoder: X->cb and X->cbs are
 *   nil and nothing of the unit is left on the GPU.
 * Side effects:
 *   writes X->bq, X->sp[d] and X->c0[d] through shared memory; sets X->cb,
 *   X->cbs and X->fin[d]; commits one or two command buffers to g_queue;
 *   the GPU writes g_bOrder or X->own.
 * Failure modes:
 *   A command buffer that fails on the GPU says so in its status, which
 *   gpu_wait checks.  If Metal returns nil for a command buffer or an
 *   encoder, gpu_encode returns -1, and gpu_worker counts the unit as a
 *   failed try: it is redone, and after GPU_RETRIES redos searched on the
 *   CPU.  (Unchecked, a nil there would make every message to it do
 *   nothing and leave the unit's segments to be completed unsearched.)
 *   When the sieves' command buffer is already committed and the second
 *   one cannot be made, it waits for the sieves first, since they write
 *   this slot's buffers.
 * Thread safety:
 *   GPU worker thread only.  Writing X's buffers is safe because X's last
 *   command buffers have completed (gpu_wait); other slots' units use
 *   other buffers, apart from the read-only ones and g_bOrder.
 */
static int gpu_encode(struct gpu_slot *X)
{
    /* lim: the largest offset a candidate may have, so its head is at most
       g_hi and it lies in the unit (the span fits in 64 bits even when
       room does not) */
    u128 room = g_hi - X->base;                 /* base <= g_hi here */
    uint64_t span = X->ns * g_segsize - 1;
    uint64_t lim = room > span ? span : (uint64_t)room;
    /* bq row g: segment g's base mod each sieve prime, for roffs_kernel */
    for (uint64_t g = 0; g < X->ns; g++)
        for (uint32_t i = 0; i < g_nps; i++)
            ((uint32_t *)X->bq.contents)[g * g_nps + i] =
                mod_small(X->base + (u128)g * g_segsize, g_q[i]);

    /* one command buffer and one compute encoder (serial dispatch, the
       default) for the unit; Metal may return nil for either, and then the
       unit has failed (see above) */
    X->cb = X->cbs = nil;
    id<MTLCommandBuffer> cb = [g_queue commandBuffer];
    id<MTLComputeCommandEncoder> e = cb ? [cb computeCommandEncoder] : nil;
    if (!e)
        return -1;
    for (int d = 0; d < 2; d++) {
        if (!X->need[d])
            continue;
        const struct shape *S = &g_sh[d];
        /* the shape's parameters, in gpu_params order, and its sieve count
           zeroed: the GPU only adds to it */
        *(struct gpu_params *)X->sp[d].contents = (struct gpu_params){
            (uint64_t)X->base, (uint64_t)(X->base >> 64), lim, g_segsize,
            (uint32_t)g_W, mod_small(X->base, (uint32_t)g_W), S->A, g_ngroups,
            g_nps, (uint32_t)g_k, X->cap, (uint32_t)X->ns, g_gdense, 0 };
        *(uint32_t *)X->c0[d].contents = 0;

        /* roffs_kernel, buffers 0-8 as gapsieve.metal declares them: one
           thread per (group, class, segment), in threadgroups g_ngroups
           wide and 256 / g_ngroups (at least 1) tall, about 256 threads.
           Buffer 8 is g_bOrder unless GAPSIEVE_GPU_ORDER=0 */
        [e setComputePipelineState:g_pRoffs];
        [e setBuffer:X->sp[d] offset:0 atIndex:0];
        [e setBuffer:g_bRes[d] offset:0 atIndex:1];
        [e setBuffer:X->bq offset:0 atIndex:2];
        [e setBuffer:g_bQ offset:0 atIndex:3];
        [e setBuffer:g_bQinv offset:0 atIndex:4];
        [e setBuffer:g_bCrt offset:0 atIndex:5];
        [e setBuffer:g_bGroups offset:0 atIndex:6];
        [e setBuffer:X->roff[d] offset:0 atIndex:7];
        [e setBuffer:g_gorder ? g_bOrder : X->own offset:0 atIndex:8];
        [e dispatchThreads:MTLSizeMake(g_ngroups, S->A, X->ns)
            threadsPerThreadgroup:MTLSizeMake(g_ngroups, 256 / g_ngroups ? 256 / g_ngroups : 1, 1)];
        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];

        /* sieve_kernel, into list 0: KBLOCKS / 32 / 4 = 1024 threads per
           class and segment, 4 words each, in threadgroups of 256, so four
           threadgroups per class bitmap.  The 4 and the 256 must match
           WPT and TPG in gapsieve.metal */
        [e setComputePipelineState:g_pSieve];
        [e setBuffer:X->sp[d] offset:0 atIndex:0];
        [e setBuffer:g_bRes[d] offset:0 atIndex:1];
        [e setBuffer:g_bPat[d] offset:0 atIndex:2];
        [e setBuffer:g_bGroups offset:0 atIndex:3];
        [e setBuffer:X->roff[d] offset:0 atIndex:4];
        [e setBuffer:X->l0[d] offset:0 atIndex:5];
        [e setBuffer:X->c0[d] offset:0 atIndex:6];
        [e dispatchThreads:MTLSizeMake(KBLOCKS / 32 / 4, S->A, X->ns)
            threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
        [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
    }
    /* profiling, or ordering only the sieves: the sieves end their own
       command buffer, cbs, committed first, and the screening starts
       another.  Hazard tracking on l0 and c0, which the screening reads,
       keeps it after them */
    if (g_prof || g_gorder == 2) {
        [e endEncoding];
        [cb commit];
        X->cbs = cb;
        cb = [g_queue commandBuffer];
        e = cb ? [cb computeCommandEncoder] : nil;
        if (!e) {
            /* the sieves are running and write this slot's buffers: let
               them finish before the slot is used again */
            [X->cbs waitUntilCompleted];
            X->cbs = nil;
            return -1;
        }
    }
    /*
     * The screening, shape by shape.  li/ci is the list and count a round
     * reads, lo/co those it writes; they swap after every round.  Members
     * go in order: while m < g_gsplit a round tests member m alone
     * (pass_kernel); then one round tests members m .. g_k - 1
     * (tail_kernel), and m jumps to g_k.  So there are min(g_gsplit, g_k)
     * rounds, plus one if g_gsplit < g_k.
     */
    for (int d = 0; d < 2; d++) {
        if (!X->need[d])
            continue;
        const struct shape *S = &g_sh[d];
        id<MTLBuffer> li = X->l0[d], ci = X->c0[d], lo = X->l1[d], co = X->c1[d];
        uint32_t cap = X->cap;
        int rounds = 0;
        for (int m = 0; m < g_k; rounds++) {
            /* prep_kernel, one thread: sizes the round from ci, zeroes co,
               and in the first round copies the sieve's raw count to stat.
               Its order buffer is g_bOrder only when whole units are
               ordered (GAPSIEVE_GPU_ORDER=1) */
            uint32_t first = m == 0;
            [e setComputePipelineState:g_pPrep];
            [e setBuffer:ci offset:0 atIndex:0];
            [e setBuffer:co offset:0 atIndex:1];
            [e setBuffer:X->args[d] offset:0 atIndex:2];
            [e setBytes:&cap length:4 atIndex:3];
            [e setBuffer:X->stat[d] offset:0 atIndex:4];
            [e setBytes:&first length:4 atIndex:5];
            [e setBuffer:g_gorder == 1 ? g_bOrder : X->own offset:0 atIndex:6];
            [e dispatchThreads:MTLSizeMake(1, 1, 1) threadsPerThreadgroup:MTLSizeMake(1, 1, 1)];
            [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
            /* the test kernel's buffers 0-4: params, the list and count it
               reads, the list and count it writes */
            [e setBuffer:X->sp[d] offset:0 atIndex:0];
            [e setBuffer:li offset:0 atIndex:1];
            [e setBuffer:ci offset:0 atIndex:2];
            [e setBuffer:lo offset:0 atIndex:3];
            [e setBuffer:co offset:0 atIndex:4];
            /* setBytes copies the member offsets at once: one, or at most
               1000 * 4 bytes for tail_kernel, within the 4 KB setBytes is
               meant for */
            if (m < g_gsplit) {                 /* one member */
                uint32_t moff = S->offs[m++];
                [e setComputePipelineState:g_pPass];
                [e setBytes:&moff length:4 atIndex:5];
            } else {                            /* all the rest */
                uint32_t nm = (uint32_t)(g_k - m);
                [e setComputePipelineState:g_pTail];
                [e setBytes:&S->offs[m] length:nm * 4 atIndex:5];
                [e setBytes:&nm length:4 atIndex:6];
                m = g_k;
            }
            /* as many threadgroups of 256 as prep_kernel wrote into args;
               the 256 must match prep_kernel's rounding */
            [e dispatchThreadgroupsWithIndirectBuffer:X->args[d] indirectBufferOffset:0
                                threadsPerThreadgroup:MTLSizeMake(256, 1, 1)];
            [e memoryBarrierWithScope:MTLBarrierScopeBuffers];
            id<MTLBuffer> t = li; li = lo; lo = t;
            t = ci; ci = co; co = t;
        }
        /* after an odd number of rounds the survivors are in list 1 */
        X->fin[d] = rounds % 2;
    }
    [e endEncoding];
    [cb commit];
    X->cb = cb;
    return 0;
}

/*
 * gpu_wait -- wait for a slot's unit and judge its result.
 *
 * wait for a slot: 0 done, -1 failed, 1 a candidate list overflowed.  It
 * blocks until the unit's command buffer, and the sieves' own one if there
 * is one (cbs), have finished, and checks each one's status.  When there
 * are two and both succeeded, their GPU times and the sieve's raw counts
 * go into the profile totals.  Under GAPSIEVE_GPU_FAIL=N every Nth call
 * counts as a failure, whatever the GPU did.  Last, a list overflowed if,
 * for a shape the unit searched, the sieve's raw count (stat, saved by the
 * first prep_kernel) is above cap: the sieve then dropped candidates, and
 * the screening saw only the first cap of them.
 *
 * Inputs:
 *   X        a slot whose unit has been committed (X->cb not nil)
 * Outputs:
 *   0 when the unit finished and every list held all its candidates;
 *   -1 when a command buffer's status is not Completed, or by
 *   GAPSIEVE_GPU_FAIL; 1 when a list overflowed (checked only if the unit
 *   did not fail).
 * Side effects:
 *   sets X->cb and X->cbs to nil, releasing them; counts the call in g_ncb
 *   when GAPSIEVE_GPU_FAIL is set; adds to g_tsieve, g_tpass, g_tspan0,
 *   g_tspan1, g_nprof and g_ncand whenever there was a cbs and the unit
 *   is kept (both command buffers completed, and GAPSIEVE_GPU_FAIL did not
 *   throw it away), even without GAPSIEVE_GPU_PROF (nothing prints them
 *   then).
 * Failure modes:
 *   None of its own: it reports the unit's.  The results of a failed unit
 *   are not looked at.
 * Thread safety:
 *   GPU worker thread only.  Reading stat through shared memory is safe
 *   once waitUntilCompleted has returned.
 */
static int gpu_wait(struct gpu_slot *X)
{
    [X->cb waitUntilCompleted];
    int failed = X->cb.status != MTLCommandBufferStatusCompleted;
    if (X->cbs) {
        [X->cbs waitUntilCompleted];
        failed |= X->cbs.status != MTLCommandBufferStatusCompleted;
    }
    /* GAPSIEVE_GPU_FAIL: throw away every Nth unit's work, as if it had
       failed */
    if (g_failevery && ++g_ncb % g_failevery == 0)
        failed = 1;
    if (X->cbs) {
        if (!failed) {
            /* GPUStartTime and GPUEndTime are in seconds */
            double s0 = X->cbs.GPUStartTime, s1 = X->cbs.GPUEndTime;
            double p0 = X->cb.GPUStartTime, p1 = X->cb.GPUEndTime;
            g_tsieve += s1 - s0;
            g_tpass += p1 - p0;
            if (g_tspan0 < 0 || s0 < g_tspan0)
                g_tspan0 = s0;
            if (p1 > g_tspan1)
                g_tspan1 = p1;
            g_nprof += X->ns;
            for (int d = 0; d < 2; d++)
                if (X->need[d])
                    g_ncand += *(uint32_t *)X->stat[d].contents;
        }
        X->cbs = nil;
    }
    X->cb = nil;
    if (failed)
        return -1;
    for (int d = 0; d < 2; d++)
        if (X->need[d] && *(uint32_t *)X->stat[d].contents > X->cap)
            return 1;
    return 0;
}

/*
 * gpu_results -- prove the GPU's survivors in one segment of a unit.
 *
 * prove the GPU's survivors in the unit's segment g on the CPU, as
 * cpu_segment does its own: every offset in the survivor list (list fin[d]
 * of each shape searched) that falls in segment g is checked exactly with
 * chain_verify_inc or chain_verify_dec, and each real chain becomes a hit
 * whose p is the chain's first prime and whose key is the pattern's head.
 * The list is in no particular order, so it is scanned whole for every
 * segment; it is short, since few candidates pass the base-2 screen.
 *
 * Inputs:
 *   X        a slot whose unit succeeded (gpu_wait returned 0): base, need,
 *            fin, and the lists and counts
 *   g        the segment's index in the unit, 0 .. X->ns - 1
 *   hits, nh, ch   the hit array, its length and its capacity (add_hit's)
 * Outputs:
 *   the segment's hits appended to *hits; *nh and *ch updated.
 * Side effects:
 *   reads the survivor lists through shared memory; add_hit may grow the
 *   array.
 * Failure modes:
 *   None reported: a survivor that is no chain head is dropped (length 0).
 *   add_hit exits the program if out of memory.
 * Thread safety:
 *   GPU worker thread, after gpu_wait.  chain_verify_* read only setup
 *   data.
 */
static void gpu_results(struct gpu_slot *X, uint64_t g, struct hit **hits,
                        size_t *nh, size_t *ch)
{
    for (int d = 0; d < 2; d++) {
        if (!X->need[d])
            continue;
        id<MTLBuffer> l = X->fin[d] ? X->l1[d] : X->l0[d];
        id<MTLBuffer> c = X->fin[d] ? X->c1[d] : X->c0[d];
        /* n <= cap: a screening round keeps at most what it reads */
        uint32_t n = *(uint32_t *)c.contents;
        const uint64_t *off = l.contents;
        for (uint32_t i = 0; i < n; i++) {
            if (off[i] / g_segsize != g)
                continue;
            /* head starts as p; chain_verify_dec moves it back to the
               first prime of a longer decreasing chain */
            u128 p = X->base + off[i], head = p;
            int plus, len = d == INC ? chain_verify_inc(p, &plus)
                                     : chain_verify_dec(p, &head, &plus);
            if (len)
                add_hit(hits, nh, ch, (struct hit){ head, p, len, plus, d });
        }
    }
}

/*
 * gpu_worker -- the thread that feeds the GPU and finishes its segments.
 *
 * main runs it as thread 0 under --gpu, beside the CPU workers.  It keeps
 * up to g_gdepth units in flight in the ring g_slot (head is the oldest,
 * nfly how many are in flight) and loops:
 *
 *   1. Fill the ring: claim units with claim_segments, g_gunit segments at
 *      a time from the queue the CPU workers share, and commit each one's
 *      GPU work (gpu_encode).  A unit whose base lies past --end, which
 *      happens only when the whole range lies below the sieve region and
 *      its one segment needs just its direct strip, gets none.
 *   2. Wait for the oldest unit (gpu_wait).  After an overflow, grow the
 *      slot's lists and redo the unit; after a failure, redo it, up to
 *      GPU_RETRIES times.  A redone unit stays at the head, so it is
 *      collected next.
 *   3. Complete the unit's segments in order: segment_strip and
 *      gpu_results, or cpu_segment when the GPU gave up on the unit; then
 *      segment_done.
 *   4. Free the slot for the next claim.
 *
 * It ends once claim_segments has returned 0 (no segments left, a stop
 * requested, or under --first no shape needing more) and nothing is in
 * flight.  Units already in flight when a stop comes are still finished.
 *
 * Inputs:
 *   arg      unused
 *   globals  g_slot, g_gdepth, g_gunit, g_sieve_lo, g_segsize, g_hi,
 *            g_prof and the profile totals, and what gpu_encode reads
 * Outputs:
 *   NULL.  Its results reach gapsieve.c through segment_done.
 * Side effects:
 *   claims segments (g_next_seg) and completes them (hits on stdout, the
 *   frontier, the counts, --first candidates); log_note for every redo and
 *   enlargement, note when a unit goes to the CPU and, under
 *   GAPSIEVE_GPU_PROF, the profile at the end; allocates and frees its own
 *   CPU scratch and hit array (die_oom if the scratch cannot be had);
 *   decrements g_active as it ends.
 * Failure modes:
 *   - Overflow: the lists grow to the largest raw count plus 25% plus 1024
 *     and the unit is redone, as often as it takes.  If they cannot grow
 *     (past UINT32_MAX / 2 entries, or out of memory), the unit goes to
 *     the CPU, and the slot keeps its old lists and capacity for its later
 *     units.
 *   - A failed command buffer, no command buffer or encoder from Metal
 *     (gpu_encode returns -1, recorded in X->bad), or GAPSIEVE_GPU_FAIL:
 *     the unit is redone up to GPU_RETRIES times, and after one more
 *     failure goes to the CPU.  Only a unit with X->gpu == 0 is completed
 *     without GPU results, and it needs only its direct strip.
 *   - If scratch_init fails, die_oom ends the program before any unit is
 *     claimed, so a unit the GPU gives up on can always be searched on
 *     the CPU.
 *   - A stop (g_stop) inside cpu_segment leaves that segment unfinished,
 *     as on the CPU workers.
 *   - add_hit and segment_done end the program through die_oom when out
 *     of memory.
 * Thread safety:
 *   Runs on its own thread, the only one that touches the slots, the GPU
 *   objects and the profile totals after gpu_setup.  It meets the CPU
 *   workers only in gapsieve.c's synchronized calls: claim_segments
 *   (atomic), segment_done (g_lock and g_out), note and log_note (g_out).
 *   It blocks in waitUntilCompleted rather than using completion handlers.
 *   Each turn runs in its own autorelease pool, which releases the command
 *   buffers and encoders Metal returns autoreleased.
 */
static void *gpu_worker(void *arg)
{
    (void)arg;
    struct scratch x;                   /* for segments the GPU gives up on */
    if (scratch_init(&x))
        die_oom("the GPU thread's scratch");
    struct hit *hits = NULL;
    size_t nh = 0, ch = 0;
    int head = 0, nfly = 0, more = 1;

    for (;;) {
        @autoreleasepool {
            /* fill the ring: claim and commit units until g_gdepth are in
               flight or claim_segments has no more */
            while (more && nfly < g_gdepth) {
                struct gpu_slot *X = &g_slot[(head + nfly) % g_gdepth];
                if (!claim_segments(&X->s, &X->ns, (uint64_t)g_gunit, X->need)) {
                    more = 0;
                    break;
                }
                X->base = g_sieve_lo + (u128)X->s * g_segsize;
                X->tries = 0;
                X->cb = nil;
                /* base > g_hi only when g_hi is below the sieve region:
                   segment 0 then needs only its direct strip */
                X->gpu = X->base <= g_hi;
                X->bad = X->gpu && gpu_encode(X) != 0;
                nfly++;
            }
            if (!nfly)
                break;

            /* collect the oldest unit; one whose encoding failed counts as
               a failed try, never as a unit without GPU work */
            struct gpu_slot *X = &g_slot[head];
            int gpu = X->gpu;
            int r = !gpu ? 0 : X->bad ? -1 : gpu_wait(X);
            /* overflow: grow the lists to the largest raw count (or cap)
               plus 25% plus 1024 and redo the unit, without counting a
               try; r = -2 sends the unit to the CPU instead */
            if (r == 1) {
                uint32_t need = X->cap;
                for (int d = 0; d < 2; d++)
                    if (X->need[d] && *(uint32_t *)X->stat[d].contents > need)
                        need = *(uint32_t *)X->stat[d].contents;
                uint64_t cap = (uint64_t)need + need / 4 + 1024;
                if (cap > UINT32_MAX / 2 || gpu_lists(X, (uint32_t)cap)) {
                    note("gapsieve: GPU candidate lists cannot grow to %" PRIu64
                         "; searching segments %" PRIu64 "-%" PRIu64 " on the CPU\n",
                         cap, X->s, X->s + X->ns - 1);
                    r = -2;
                } else {
                    log_note("GPU candidate lists enlarged to %" PRIu64 "\n", cap);
                    X->bad = gpu_encode(X) != 0;
                    continue;
                }
            }
            /* failure: redo the unit, GPU_RETRIES times at most; it stays
               at the head and is waited for again */
            if (r == -1 && ++X->tries <= GPU_RETRIES) {
                log_note("GPU %s on segments %" PRIu64 "-%" PRIu64
                         "; redoing them (try %d)\n",
                         X->bad ? "had no command buffer" : "command buffer failed",
                         X->s, X->s + X->ns - 1, X->tries + 1);
                X->bad = gpu_encode(X) != 0;
                continue;
            }
            if (r == -1)
                note("gapsieve: the GPU failed segments %" PRIu64 "-%" PRIu64
                     " %d times; searching them on the CPU\n",
                     X->s, X->s + X->ns - 1, X->tries);
            /* complete the unit's segments in order: on the CPU if the GPU
               gave up (r < 0), else the direct strip and the GPU's
               survivors.  need is copied for each segment, since
               cpu_segment clears a shape a lower --first hit has made
               unnecessary; a segment it leaves unfinished is not done */
            for (uint64_t g = 0; g < X->ns; g++) {
                int need[2] = { X->need[0], X->need[1] };
                int complete = 1;
                nh = 0;
                if (r < 0) {
                    complete = cpu_segment(&x, X->s + g, need, &hits, &nh, &ch);
                } else {
                    segment_strip(X->s + g, need, &hits, &nh, &ch);
                    if (gpu)
                        gpu_results(X, g, &hits, &nh, &ch);
                }
                if (complete)
                    segment_done(X->s + g, need, hits, nh);
            }
            head = (head + 1) % g_gdepth;
            nfly--;
        }
    }
    /* GAPSIEVE_GPU_PROF: per segment, the sieves' and the screening's GPU
       time, the span from the first sieve's start to the last screening's
       end, the share of that span the GPU was busy (above 100% if units
       overlapped), and the sieve's raw candidates */
    if (g_prof && g_nprof)
        note("gapsieve: GPU profile, %d-segment units, %d rounds then the tail, "
             "%d in flight: %" PRIu64 " segments; per segment %.3f ms sieving, "
             "%.3f ms screening, %.3f ms of span (GPU busy %.1f%%), %.0f candidates\n",
             g_gunit, g_gsplit, g_gdepth, g_nprof, 1e3 * g_tsieve / g_nprof,
             1e3 * g_tpass / g_nprof, 1e3 * (g_tspan1 - g_tspan0) / g_nprof,
             100 * (g_tsieve + g_tpass) / (g_tspan1 - g_tspan0),
             (double)g_ncand / g_nprof);
    free(hits);
    scratch_free(&x);
    __atomic_sub_fetch(&g_active, 1, __ATOMIC_RELEASE);
    return NULL;
}
