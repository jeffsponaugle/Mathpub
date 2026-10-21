/*
 * gapsieve_cuda.h -- the interface between gapsieve_cuda_host.c (the host
 * side, which includes gapsieve.c) and gapsieve_cuda.cu (the CUDA kernels and
 * the device memory they use).  C linkage, so either side compiles alone.
 *
 * Only plain C types cross this interface, so the host side needs no CUDA
 * header.  make CUDA=1 compiles gapsieve_cuda_host.c with the C compiler and
 * gapsieve_cuda.cu with nvcc, which compiles it as C++; the extern "C" block
 * below gives the functions C linkage there, so the C object can call them.
 *
 * How gapsieve_cuda_host.c uses it:
 *
 *   once, in gpu_setup (the main thread, before any worker starts):
 *     cu_init        select the device and create the stream
 *     cu_tables      the tables every unit and shape share
 *     cu_shape       one shape's patterns, residues and member offsets, for
 *                    each shape the run searches
 *     cu_slot        the buffers of one slot, for each unit kept in flight
 *   for each unit, in gpu_worker (the thread that feeds the GPU):
 *     cu_submit      queue the unit in its slot
 *     cu_wait        wait for it: the sieve's raw counts, the survivors'
 *                    counts
 *     cu_grow        after an overflow: larger lists, then cu_submit again
 *     cu_list        the survivors, which the CPU then proves
 *   not called by gapsieve:
 *     cu_sprp_batch  the kernels' base-2 test on given numbers, for tests
 *
 * Errors: the int functions return 0 on success and -1 when a CUDA call
 * fails (cu_shape also when k > CU_MAXK); cu_list returns NULL when a CUDA
 * call or host memory fails.  Nothing is printed, and nothing already
 * allocated is freed on the way out: the caller decides what a failure
 * means.  A fault while a unit's kernels run
 * (an illegal address, say) is reported by cu_wait, or by whichever CUDA
 * call comes first after it; CUDA treats such faults as sticky, so every
 * later call fails too.
 *
 * Threads: the functions share static state without locks.  The setup
 * functions run in the main thread before the workers start, and the rest
 * in the one GPU worker thread.
 */
#ifndef GAPSIEVE_CUDA_H
#define GAPSIEVE_CUDA_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * CU_MAXSLOT: the most slots, so the most units in flight; the host clamps
 * GAPSIEVE_GPU_DEPTH to it.  CU_MAXK: the most member offsets per shape, so
 * the longest chain the GPU can screen; gapsieve_cuda.cu keeps CU_MAXK
 * offsets per shape in constant memory, and gapsieve's --length is at most
 * 1000.
 */
#define CU_MAXSLOT 8            /* units in flight, at most */
#define CU_MAXK 1024            /* member offsets per shape, at most */

/*
 * One unit of one shape, as the kernels see it.  gpu_encode fills one for
 * each shape the unit needs, and cu_submit hands it to every kernel by
 * value, so the caller's copy may go once cu_submit returns.  A unit is
 * nseg consecutive segments from base; the kernels hold each candidate as
 * its 64-bit offset from base, and add base back only to test a member.
 *
 *   base_lo, base_hi  the unit's start, its first segment's base: the low
 *               and high 64-bit words of a number below 2^82
 *   lim         the largest candidate offset in range: the smaller of
 *               g_hi - base (g_hi is the last chain head searched) and the
 *               unit's last offset, nseg * segsize - 1.  The sieve drops
 *               candidates beyond it.
 *   segsize     a segment's length, KBLOCKS * W: whole turns of the wheel,
 *               so every segment of a unit has the same base mod W
 *   W           the wheel modulus (gapsieve.c keeps it below 3e7)
 *   bmodW       base mod W
 *   A           the shape's admissible residues mod W: its classes
 *   ngroups     pattern groups, as given to cu_tables
 *   nps         pre-sieve primes, as given to cu_tables
 *   k           the chain length: member offsets to test, at most CU_MAXK
 *   cap         capacity of each candidate list, in entries; at most what
 *               the slot's lists were allocated with (cu_slot, cu_grow)
 *   nseg        segments in the unit, 1 to the slot's unit size
 *   dense       pattern groups sieved before compacting, at most ngroups
 */
struct cu_params {
    uint64_t base_lo, base_hi;  /* the unit's start */
    uint64_t lim;               /* the largest candidate offset in range */
    uint64_t segsize;           /* a unit is nseg segments of this length */
    uint32_t W, bmodW, A, ngroups, nps, k;
    uint32_t cap;               /* capacity of each candidate list */
    uint32_t nseg;
    uint32_t dense;             /* pattern groups sieved before compacting */
};

/*
 * cu_init -- select the device; its name goes in name.  0 on success.
 *
 * Selects device 0, copies its name, sizes the grid of the screening kernels
 * from its multiprocessors, and creates the one stream every unit runs on.
 * gpu_setup calls it first.
 *
 * Inputs:
 *   name, n   a buffer of n bytes for the device's name
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.  name holds the device's name,
 *   cut to fit, once the device's properties have been read.
 * Side effects:
 *   Makes device 0 current for the calling thread (device 0 is also what a
 *   thread that never selects one, like the GPU worker, uses); creates the
 *   stream.
 * Failure modes:
 *   -1 for any CUDA error, such as no device or no driver; gpu_setup then
 *   reports "no CUDA device" and gapsieve exits.
 * Thread safety:
 *   Call once, before every other function here.
 */
int cu_init(char *name, size_t n);

/*
 * cu_tables -- copy to the GPU the tables every unit shares: pattern groups
 * (P, first, n, 64-bit word offset for each), the sieve primes with W^-1
 * mod q and CRT coefficients.  0 on success.
 *
 * roffs_kernel combines them into where each class starts in each group's
 * pattern, as class_bitmap does on the CPU, and sieve_kernel finds each
 * group's pattern by its word offset.
 *
 * Inputs:
 *   ngroups  pattern groups (gapsieve.c's g_ngroups)
 *   ginfo    4 * ngroups words, four per group: its period P (the product
 *            of its primes), the index in q of its first prime, its number
 *            of primes n, and the offset, in 64-bit words, of its pattern
 *            in each shape's pattern buffer (cu_shape)
 *   nps      pre-sieve primes (g_nps): all of gapsieve's sieve primes,
 *            since gpu_setup requires --depth equal to --presieve
 *   q        the primes, nps of them
 *   qinv     W^-1 mod q[i], for each
 *   crt      the CRT coefficient of q[i] in its group, below the group's P
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.
 * Side effects:
 *   Allocates the device tables, kept until the process exits, and fills
 *   them with synchronous copies; records ngroups and nps, which size
 *   cu_slot's buffers.
 * Failure modes:
 *   -1 for any CUDA error, with tables allocated before it left in place;
 *   gpu_setup then gives up on the GPU and gapsieve exits.
 * Thread safety:
 *   Setup: call once, after cu_init and before cu_slot.
 */
int cu_tables(uint32_t ngroups, const uint32_t *ginfo, uint32_t nps,
              const uint32_t *q, const uint32_t *qinv, const uint32_t *crt);

/*
 * cu_shape -- copy to the GPU one shape's patterns (npat 32-bit words),
 * admissible residues and member offsets.  0 on success.
 *
 * gpu_setup calls it for each shape the run searches.  A shape it never
 * loads gets no buffers from cu_slot or cu_grow, so no unit may be submitted
 * for it.
 *
 * Inputs:
 *   d      the shape: 0 for INC (gaps 2, 4, 6, ...), 1 for DEC (gapsieve.c's
 *          enum)
 *   pat    npat 32-bit words: each group's pattern for this shape, back to
 *          back, each at the word offset cu_tables was given for it.
 *          gapsieve.c's patterns are 64-bit words; read as 32-bit words they
 *          keep their bit order, since host and GPU are little-endian.
 *   npat   pat's length in 32-bit words
 *   res    the shape's admissible residues mod W, A of them
 *   A      the number of residues: the shape's classes
 *   offs   the k member offsets from a chain's head
 *   k      the chain length, at most CU_MAXK
 * Outputs:
 *   0 on success; -1 if k > CU_MAXK (checked before anything is touched) or
 *   a CUDA call failed.
 * Side effects:
 *   Allocates the shape's pattern and residue buffers, kept until the
 *   process exits, and fills them with synchronous copies; writes offs into
 *   the shape's row of the kernels' constant table of member offsets.
 * Failure modes:
 *   -1 as above, with buffers allocated before a failure left in place;
 *   gpu_setup then gives up on the GPU and gapsieve exits.
 * Thread safety:
 *   Setup: call once per shape, after cu_init and before cu_slot.
 */
int cu_shape(int d, const uint32_t *pat, size_t npat, const uint32_t *res,
             uint32_t A, const uint32_t *offs, uint32_t k);

/*
 * cu_slot -- buffers for one unit in flight: up to unit segments, lists of
 * cap entries.  0 on success.
 *
 * A slot holds what one unit needs from cu_submit until the host has read
 * its results: the segments' residues, each loaded shape's rotations (where
 * its classes start in the patterns) and two candidate lists, the counters,
 * pinned host buffers for the counts and the first survivors, and an event
 * that marks the unit's end.  gpu_setup sets up slots 0 to
 * GAPSIEVE_GPU_DEPTH - 1.
 *
 * Inputs:
 *   slot   the slot, 0 to CU_MAXSLOT - 1
 *   unit   the most segments a unit in this slot may have
 *   cap    entries in each candidate list (gpu_setup passes at least 1)
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.
 * Side effects:
 *   Allocates device memory, pinned host memory and an event for the slot,
 *   kept until the process exits (cu_grow replaces the lists).
 * Failure modes:
 *   -1 for any CUDA error, such as running out of device or pinned memory,
 *   with what was allocated left in place; gpu_setup then reports "out of
 *   GPU memory" and gapsieve exits.  A second call for the same slot leaks
 *   the first call's buffers.
 * Thread safety:
 *   Setup: once per slot, after cu_tables and every cu_shape.
 */
int cu_slot(int slot, uint32_t unit, uint32_t cap);

/*
 * cu_grow -- reallocate a slot's candidate lists with cap entries.  0 on
 * success.
 *
 * Allocates two new lists of cap entries for each loaded shape and, once all
 * of them exist, frees the old ones; whatever the old lists held is lost.
 * cu_slot calls it for the first lists, and gpu_worker after a unit's lists
 * overflowed, before it submits the unit again.
 *
 * Inputs:
 *   slot   a slot set up by cu_slot, with no unit in flight
 *   cap    entries in each new list
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.  After a success, units in the
 *   slot may have cu_params.cap up to cap.
 * Side effects:
 *   Allocates and frees device memory; records cap as the slot's capacity.
 * Failure modes:
 *   -1 if an allocation fails.  The slot is then unchanged: its old lists
 *   and capacity stay in use, and the allocation's error has been cleared,
 *   so later submissions are not affected.
 * Thread safety:
 *   One thread, with the slot idle.
 */
int cu_grow(int slot, uint32_t cap);

/*
 * cu_submit -- queue a unit: bq holds each segment's base mod each sieve
 * prime; p[d] is NULL for a shape the unit doesn't need; split rounds of one
 * member each, then one kernel for the rest.  Units run one after another,
 * in order.  0 if everything was queued.
 *
 * For each shape with p[d] set, it queues roffs_kernel (where each class
 * starts in each pattern group), sieve_kernel (the candidates, counted past
 * the lists' capacity), split rounds (at most k) of pass_kernel (members 0,
 * 1, ..., one per round) and tail_kernel (the members left, if any), then
 * copies of the counts and the first survivors back to the host, and
 * finally the slot's event.
 * Everything goes on one stream, so units run in the order submitted, with
 * no round trip to the host inside a unit.  It returns once the work is
 * queued, without waiting for any of it.
 *
 * Inputs:
 *   slot    a slot from cu_slot with no unit in flight (its last unit has
 *           been waited for), since the unit reuses its buffers
 *   bq      nseg * nps words: bq[g * nps + i] is the base of the unit's
 *           segment g mod pre-sieve prime i; copied before cu_submit returns
 *   nseg    segments in the unit, 1 to the slot's unit size; equal to
 *           p[d]->nseg
 *   nps     pre-sieve primes, as given to cu_tables
 *   p       p[d] describes the unit for shape d, or is NULL.  At least one
 *           is set, and only for shapes cu_shape loaded; p[d]->cap must not
 *           exceed the slot's list capacity.
 *   split   rounds of one member each before the tail kernel tests the
 *           rest: 0 (or less) leaves every member to the tail kernel, and
 *           k or more gives every member a round of its own and no tail
 * Outputs:
 *   0 if everything was queued, -1 if a CUDA call failed.  The results come
 *   from cu_wait and cu_list.
 * Side effects:
 *   Copies bq into the slot's pinned buffer; queues copies, kernels and the
 *   slot's event on the stream; notes which list will hold each shape's
 *   survivors.
 * Failure modes:
 *   -1 if queueing a copy or the event fails, or a kernel launch was
 *   rejected (checked once, after everything is queued).  Work queued before
 *   a failure stays queued, and the event is not recorded, so cu_wait would
 *   not wait for this unit: gapsieve_cuda_host.c counts the unit as failed
 *   without waiting, then submits it again or searches it on the CPU.
 *   Faults while the kernels run surface later, in cu_wait.
 * Thread safety:
 *   One thread.
 */
int cu_submit(int slot, const uint32_t *bq, uint32_t nseg, uint32_t nps,
              const struct cu_params *p[2], int split);

/*
 * cu_wait -- wait for a slot: 0 done, -1 failed.  stat[d] is the sieve's raw
 * count (above cap: the lists overflowed), nfin[d] the survivors.
 *
 * Blocks until the slot's event, recorded after the unit's last copy, has
 * passed.  The stream runs in order, so every unit submitted before this one
 * is done too.
 *
 * Inputs:
 *   slot   a slot whose last cu_submit returned 0, not waited for since
 * Outputs:
 *   0 when the unit is done, -1 if the wait failed or a CUDA error was
 *   pending.
 *   stat[d]   shape d's sieve count: every candidate that survived the
 *             sieve, including any past the lists' capacity, which were
 *             dropped.  Above cu_params.cap the unit's results are
 *             incomplete, and it must be redone with larger lists.
 *   nfin[d]   shape d's survivors: candidates all of whose members passed
 *             the base-2 strong test; at most cap
 *   Only the shapes submitted with p[d] set get fresh values; the others'
 *   are stale.  On failure both arrays are left alone.
 * Side effects:
 *   Blocks the calling thread.  The event is made without the
 *   cudaEventBlockingSync flag, which CUDA documents as busy-waiting.
 * Failure modes:
 *   -1 if a kernel or copy of this or an earlier unit failed (a fault is
 *   sticky: every later call fails too), or an error from an earlier call
 *   in this thread was still pending.  Nothing is printed.
 * Thread safety:
 *   One thread.
 */
int cu_wait(int slot, uint32_t stat[2], uint32_t nfin[2]);

/*
 * cu_list -- shape d's survivors after cu_wait: n of them.
 *
 * The survivors are 64-bit offsets from the unit's base, in no particular
 * order.  The first 4096 (HLIST in gapsieve_cuda.cu) come back with every
 * unit in a pinned buffer, so usually this costs nothing; more than that
 * (short chains) are copied from the GPU now.
 *
 * Inputs:
 *   slot   a slot whose cu_wait returned 0, not submitted again since
 *   d      a shape the unit was submitted for
 *   n      how many: at most nfin[d] from cu_wait
 * Outputs:
 *   n offsets, or NULL if more than 4096 were asked for and either host
 *   memory or the copy failed.  For up to 4096 the pointer is good until the
 *   slot's next cu_submit; for more, until the next call for shape d that
 *   asks for more than 4096, from any slot.
 * Side effects:
 *   For more than 4096: grows a buffer kept for shape d (never freed) and
 *   copies the list into it synchronously, on the default stream.
 * Failure modes:
 *   NULL as above; gapsieve_cuda_host.c counts that as a failed try for
 *   the unit, which is then redone and in the end searched on the CPU.
 * Thread safety:
 *   One thread.
 */
const uint64_t *cu_list(int slot, int d, uint32_t n);

/*
 * cu_sprp_batch -- the base-2 strong test on count numbers (lo, hi pairs):
 * for checking the kernels' arithmetic against the CPU's.  0 on success.
 *
 * Runs sprp_kernel, the same test (sprp3) that pass_kernel and tail_kernel
 * use, one thread per number, synchronously and on the default stream
 * rather than the search's.  gapsieve itself never calls it; it is for test
 * programs that compare it with the CPU's test (README_SIEVE.md describes
 * such a check against gapsieve.c's sprp2w).
 *
 * Inputs:
 *   n       2 * count words: number i is n[2i] (low) and n[2i + 1] (high);
 *           each must be odd, above 2 and below 2^94 for its verdict to mean
 *           anything
 *   count   how many, at least 1
 *   ok      room for count verdicts
 * Outputs:
 *   0 on success, -1 if a CUDA call failed.  ok[i] is 1 if number i is a
 *   base-2 strong probable prime, and 0 if not, which proves it composite.
 * Side effects:
 *   Allocates device memory for the call, freed again before it returns.
 * Failure modes:
 *   -1 for any CUDA error, with the device memory freed all the same; a
 *   count of 0 returns -1 too (CUDA rejects an empty launch).  A number outside
 *   the valid range gets a meaningless verdict, not an error.
 * Thread safety:
 *   Uses neither the slots nor the search's stream.
 */
int cu_sprp_batch(const uint64_t *n, size_t count, uint8_t *ok);

#ifdef __cplusplus
}
#endif

#endif
