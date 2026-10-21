/*
 * gapsieve.c -- constellation sieve for chains of consecutive primes with
 * gaps 2, 4, 6, ...  Same search and same CLI as gapchain_ps.c, but instead
 * of enumerating every prime it hunts the pattern directly:
 *
 *   A chain head p needs p + m(m+1) prime for m = 0..L-1.  Small primes
 *   forbid most residues of p outright (p = 2 mod 3 is forced, only 2 of 5
 *   residues survive mod 5, ...), so a wheel over the first several primes
 *   leaves only a fraction of integers as candidates.  Each wheel class is
 *   then sieved against every member for primes up to the pre-sieve limit,
 *   the rare survivors get batched base-2 strong tests, and a full hit is
 *   verified exactly: every member deterministically prime, no interloper
 *   prime between members, then extended to its true length.
 *
 * The sieve can only ever strike a candidate whose member p+o is a genuine
 * multiple of a sieve prime q < p+o, so no true chain is ever lost -- with
 * one exception: p+o equal to q itself.  That is only possible for p below
 * the sieve depth, and that strip is searched exactly by a direct scan over
 * a small local prime sieve (which also keeps tiny cases like 3,5 correct).
 *
 * The sieve runs as precomputed bit patterns, not bit-by-bit strikes: which
 * candidates a prime q kills is the same set in every class up to a
 * rotation, so each q (and, by CRT, each group of q's) is one pattern read
 * at a per-class offset and ANDed a whole word at a time.  That makes
 * sieving against all L members nearly free, so every small prime removes
 * up to L/q of candidates instead of the J/q a strike loop could afford.
 * Primes between --presieve and --depth, if any, are still struck bit by
 * bit against the first J = min(L,6) members; at the defaults there are
 * none, because once the patterns have run, striking costs more than
 * screening the few survivors it would remove.
 *
 * --gaps dec searches the mirror image, gaps 2(L-1), ..., 4, 2 (OEIS
 * A263049), and --gaps both does both.  A decreasing chain from p has members
 * p + m(2L-1-m), the increasing pattern reflected, so it rules out as many
 * residues at every wheel prime.  It shares the wheel, the segment grid and
 * the pattern groups, with its own residues, patterns and final check, which
 * extends backwards: the pattern ends in a gap of 2, so a longer decreasing
 * chain can only grow at its front.  Each shape costs the same, so both
 * together take as long as two runs.
 *
 * Checkpointing, --first ordering, progress and stats work as in
 * gapchain_ps.c: segments are handed out in ascending order, a checkpoint is
 * the count of leading finished segments, and --first lets in-flight lower
 * segments finish before declaring a winner.  One difference: gapsieve
 * finishes the segment holding a --first hit, so the checkpoint must also
 * record the hit, or a resume would skip past the answer.
 *
 * Positions are 128-bit, so the search runs past 2^64.  A segment whose
 * numbers all stay below 2^64 is screened with one-word Montgomery arithmetic;
 * any other uses two words.  The ceiling is PSI13, about 3.317e24, below
 * which Miller-Rabin with the 13 smallest prime bases is a proven primality
 * test.  Every reported chain is certified by is_prime: below 2^64 with the
 * 12 smallest prime bases (2..37, proven correct below 3.18e23, so for every
 * 64-bit number), and from 2^64 up with the 13 (2..41, proven below PSI13).
 *
 * Terms.  L is the chain length (--length, g_k).  A chain's members are
 * p + offs[m], m = 0..L-1, from its head p.  A hit's key is the head of the
 * L-prime pattern searched for: the chain's first prime for INC, but a DEC
 * chain extended backwards starts before its key.  --start, --end, segments
 * and --first all go by key.  W is the wheel modulus, a class is one
 * admissible residue of p mod W, and a segment is KBLOCKS = 2^17
 * consecutive turns of the wheel, so every class has 2^17 candidates in
 * every segment.  The GPU takes a unit of consecutive segments at a time.
 *
 * Data flow.  main builds the tables once.  wheel_init grows W prime by
 * prime from 2 while the modulus stays at most W_CAP and the class count at
 * most A_CAP: W = 9699690 = 19#, the product of the primes 2 through 19,
 * for L >= 7 (12,960 classes from L = 10 up), and 510510 = 17# for L <= 6.
 * sieve_primes_init lists the sieve primes above the wheel up to --depth,
 * and presieve_init builds the bit patterns for those up to --presieve.
 * Then every segment goes through cpu_segment (or the GPU, below):
 *
 *   1. sieve       class_bitmap: per shape and class, a 2^17-bit map of the
 *                  candidates p = base + s0 + k*W whose members all survive
 *                  the patterns (and the strike stage, if any)
 *   2. candidates  the set bits, as 64-bit offsets from the segment's base;
 *                  heads past --end are dropped
 *   3. screen      screen_member: one member at a time across the class,
 *                  LANES base-2 strong tests interleaved; a candidate drops
 *                  out at its first composite member
 *   4. verify      chain_verify_inc or chain_verify_dec: exact interloper
 *                  checks and deterministic tests, then the chain is
 *                  extended to its true length
 *   5. report      segment_done: print the segment's chains, sorted
 *                  (flush_hits), or under --first record each shape's
 *                  smallest key (record_candidate); then seg_complete
 *                  advances the frontier and the totals
 *
 * Segment 0 also searches the strip below g_sieve_lo, with direct_scan.
 * Stages 1 and 3 remove a candidate only with a proof that a member is
 * composite, and stage 4 reports only what the deterministic test proves.
 *
 * Threads.  main starts the CPU workers (worker(); --threads, by default
 * one per online CPU, or all but two with --gpu) and, with --gpu, one
 * thread that feeds the GPU.  It then runs monitor() itself: on a terminal
 * the status line four times a second, once a minute a status line for the
 * log (and for stderr when that is not a terminal), and a checkpoint every
 * --interval seconds.  Once the workers have finished, or a signal has set
 * g_stop, main joins them, writes a final checkpoint and prints the
 * statistics.  SIGINT and SIGTERM are blocked while the workers start, so
 * the workers inherit the block and the main thread takes the signals.
 * Shared state: the queue g_next_seg is claimed with an atomic fetch-add,
 * never a lock; g_lock guards the frontier, the pending segments and every
 * shape's counts and --first candidate, whose best_seg the workers also
 * read lock-free; g_out serializes stdout, stderr and the log; g_active
 * counts the running workers.  The only nesting is g_out inside g_lock (an
 * out-of-memory message in seg_complete), never the reverse.
 *
 * Segments.  Segment s holds the keys from g_sieve_lo + s*g_segsize up to
 * the next segment's, clipped at --end; g_segsize = 2^17 * W, about 1.27e12
 * for W = 19#.  Segments are claimed in ascending order and may finish in
 * any order.  A segment is complete once every class of every shape it
 * needs is done; one cut short by a stop is never completed, and is
 * searched again after a resume.  seg_complete holds segments that finish
 * early until all below them are done, so the frontier (g_frontier) and the
 * totals always describe a contiguous prefix of the range.  Under --first a
 * shape stops needing segments at or above the one holding its candidate:
 * claims end once no shape needs the next segment, and a segment in
 * progress drops a shape as soon as a lower hit for it appears.
 *
 * Checkpoints (write_checkpoint, read_checkpoint) hold the search's
 * identity, the segment grid, the frontier, the histogram of exactly the
 * finished prefix and, under --first, each shape's candidate.  The frontier
 * is sampled, then stdout is flushed, then the file is written to F.tmp,
 * fsynced and renamed over F: the file is never left damaged, and every
 * chain it counts has been flushed.  A resume restarts at the frontier, so
 * nothing is skipped, but segments that had finished beyond it are searched
 * again (in counting mode their chains print twice).  Under --first a hit
 * is recorded before its segment completes, so a frontier past a hit is
 * always saved together with the hit.
 *
 * GPU back ends.  gapsieve_gpu.m (Metal, macOS) and gapsieve_cuda_host.c
 * (CUDA) each define GAPSIEVE_GPU, #include this file, and define
 * gpu_setup, gpu_name and gpu_worker (declared under GAPSIEVE_GPU below).
 * gpu_worker claims units of consecutive segments (16 by default) with
 * claim_segments, sieves and screens them on the GPU, proves the survivors
 * here with chain_verify_inc and chain_verify_dec, and finishes each
 * segment with segment_strip and segment_done; a unit the GPU cannot
 * finish is searched with cpu_segment instead.  The back ends also read
 * the tables directly -- g_W, g_segsize, g_sieve_lo, g_hi, g_k, g_q,
 * g_qinv, g_crt, g_groups and their patterns, g_ngroups, g_nps, and
 * g_sh[].on, .res, .A and .offs, with KBLOCKS -- and need g_nps == g_nq,
 * that is, no strike stage.
 *
 * Numbers and limits.  Heads run from --start (at least 3) to --end, and
 * main lowers --end so that everything checked for a head p stays below
 * PSI13: up to p + (L+EXT_CAP)(L+EXT_CAP+1) when increasing chains are
 * searched, p + (L-1)L for decreasing ones alone.  --length is 2..1000,
 * --depth 32..2^27 and --presieve 0..2^16.  Candidates are 64-bit offsets
 * within their segment and the sieve needs only the residues of the
 * segment's base, so it works the same at any height.  Chains are followed
 * to at most L + EXT_CAP + 1 primes; one still alive there is printed with
 * a "+".
 *
 * Errors.  A bad command line gets a message and exit status 2.  A
 * checkpoint that cannot be used, a GPU that cannot be set up, or no worker
 * thread gets a message and status 1.  Running out of memory anywhere
 * ends the run at once through die_oom: a message, status 1, the last
 * checkpoint left as it was.  A failed checkpoint write is reported and the
 * run goes on, the previous file intact.  A failed write to stdout ends the
 * run through check_stdout (status 1) before any checkpoint can count the
 * lost chains.  The first SIGINT or SIGTERM stops the run cleanly, with a
 * final checkpoint (given -c) and status 130; a second one exits 130 at
 * once.  A run that ends short of its range with no signal, which only a
 * failure could cause, says so and exits 1 (search_done).  Errors writing
 * the log are not checked.
 *
 * Build (no dependencies):
 *   cc -O3 -pthread gapsieve.c -o gapsieve
 * Any C compiler with unsigned __int128 and pthreads (gcc, clang) on macOS
 * or Linux.  The Makefile adds -Wall -Wextra and -march=native (or
 * -mcpu=native).  On a Mac, make builds the Metal version through
 * gapsieve_gpu.m (make GPU=0 builds this file alone); make CUDA=1 builds
 * the CUDA version.  -DLANES=N changes how many strong tests run
 * interleaved (default 4).
 */

/* for glibc: declare the POSIX interfaces used here (sigaction,
   localtime_r, nanosleep, fsync, ...) even under a strict -std */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/ioctl.h>
#include <time.h>
#include <unistd.h>

/*
 * Sizes and limits:
 *   KBLOCKS     candidates per class per segment, that is, wheel turns per
 *               segment (2^17).  A class's bitmap is KBLOCKS bits (16 KB),
 *               and a segment is KBLOCKS * W integers.  It fixes the segment
 *               grid that checkpoints record; the GPU back ends use it too.
 *   NBUCKET     length histogram buckets: one each for lengths L .. L+7,
 *               and the last for L+8 and longer
 *   A_CAP       the wheel stops growing before its class count would pass
 *               this ...
 *   W_CAP       ... or its modulus this, so 23 never joins: the wheel is at
 *               most the product of the primes 2 through 19
 *   EXT_CAP     how far a chain is followed past L: to at most
 *               L + EXT_CAP + 1 primes.  A chain still alive there is
 *               printed with "+", and main keeps p + (L+EXT_CAP)(L+EXT_CAP+1)
 *               below PSI13.
 *   CKPT_MAGIC  the first line of a checkpoint file
 *   NO_SEG      "no segment": the best_seg of a shape with no --first
 *               candidate yet
 */
#define KBLOCKS  (1u << 17)          /* candidates per class per segment */
#define NBUCKET  9                   /* stats buckets: len l .. l+8 and up */
#define A_CAP    24000               /* max admissible residues in wheel */
#define W_CAP    30000000ULL         /* max wheel modulus */
#define EXT_CAP  80                  /* extension steps past l before "+" */
#define CKPT_MAGIC "gapsieve-checkpoint 1"
#define NO_SEG UINT64_MAX

/*
 * Positions (range bounds, chain heads, members) are 128-bit: unsigned
 * __int128, a gcc and clang extension.  U128_MAX = 2^128 - 1 is also what
 * "max" parses to.
 */
typedef unsigned __int128 u128;
#define U128_MAX (~(u128)0)

/*
 * PSI13 = 3317044064679887385961981: Miller-Rabin with the 13 smallest prime
 * bases is correct for every n below it (Sorenson and Webster, 2015), so no
 * number the search checks may reach it.  It is written as 179817 * 2^64 +
 * 0x51adc5b22410a5fd and is about 2^81.46, so every number checked is also
 * below 2^82, the bound mont_one2 needs.
 */
#define PSI13 ((u128)179817 << 64 | 0x51adc5b22410a5fdULL)

/*
 * The search.  main sets these (read_checkpoint adjusts g_sieve_lo and
 * g_nseg on --resume) before any worker starts; afterwards they are
 * read-only, except g_next_seg.
 *   g_lo, g_hi    keys (chain heads; for DEC the pattern's head) searched,
 *                 inclusive: --start, raised to at least 3, and --end,
 *                 lowered by main so that every number checked stays below
 *                 PSI13
 *   g_segsize     integers per segment, KBLOCKS * g_W
 *   g_nseg        number of segments; the last one holds g_hi (1 if the
 *                 whole range lies below g_sieve_lo)
 *   g_next_seg    the next segment to hand out, advanced atomically by
 *                 claim_segments; it may run past g_nseg
 *   g_sieve_lo    first value covered by the sieve, max(--depth + 512,
 *                 --start) in a fresh run: segment s starts at g_sieve_lo +
 *                 s * g_segsize, and heads below it are the direct strip
 *   g_k           chain length L (--length, 2..1000)
 *   g_J           how many leading members the strike stage sieves,
 *                 min(L, 6)
 *   g_progress    live status line: stderr is a terminal and no --quiet
 *   g_quiet       --quiet
 *   g_first       --first
 *   g_gpu         --gpu
 *   g_depth       --depth, the largest sieve prime (32..2^27)
 */
static u128 g_lo, g_hi;              /* chain heads searched */
static uint64_t g_segsize, g_nseg, g_next_seg;
static u128 g_sieve_lo;              /* first value covered by the sieve */
static int g_k, g_J;                 /* chain length; sieved offsets */
static int g_progress, g_quiet, g_first, g_gpu;
static uint32_t g_depth = 199;

/*
 * The wheel modulus W, set by wheel_init: the product of the primes from 2
 * up, as far as W_CAP and A_CAP allow (9699690 = 19# for L >= 7, 510510 =
 * 17# for L <= 6).  At most W_CAP = 3e7, so it fits the 32 bits it is
 * narrowed to for mod_small.
 */
static uint64_t g_W;                 /* wheel modulus */

/*
 * Sieve primes above the wheel, up to g_depth: every prime up to --depth
 * that does not divide W, ascending (sieve_primes_init).  g_q[i] is the
 * prime and g_qinv[i] = W^-1 mod g_q[i], for i < g_nq.  The first g_nps of
 * them are the pre-sieve primes, the rest are struck bit by bit.
 */
static uint32_t *g_q, *g_qinv;       /* q and W^-1 mod q */
static uint32_t g_nq;

/*
 * The two chain shapes.  INC has gaps 2, 4, ..., 2(L-1) (OEIS A016045) and
 * members p + m(m+1); DEC has gaps 2(L-1), ..., 4, 2 (OEIS A263049) and
 * members p + m(2L-1-m).  DEC is INC's mirror image, so it has exactly as
 * many wheel classes and sieve survivors and costs the same to search.
 * found/hist/best are guarded by g_lock; workers read best_seg lock-free.
 *
 * INC and DEC index g_sh[] and give a hit's dir.  One struct shape per
 * shape: main sets on, wheel_init offs, res and A, sieve_primes_init dtab;
 * the counts and the --first candidate change during the run.
 *   on         searched in this run (--gaps)
 *   tag        "inc" or "dec", the tag on output lines, candidate notes
 *              and status fields when DEC is searched
 *   oeis       the shape's OEIS sequence, for the summaries
 *   offs[m]    member m's offset from the head, m < L; filled for both
 *              shapes.  At most (L-1)L = 999000, so 32 bits suffice.
 *   res, A     the admissible residues of the head mod W, ascending, and
 *              their count: the shape's classes (NULL and 0 when off)
 *   dtab       strike table, dtab[i*J + oi] = W^-1 * offs[oi] mod g_q[i]:
 *              how far member oi shifts the struck index k.  Filled for
 *              every sieve prime, used only for those above --presieve.
 *   found      counting mode: chains in the finished prefix, the segments
 *              below g_frontier (the checkpoint's "found")
 *   hist[b]    the same chains by length L + b, the last bucket holding
 *              L+8 and longer
 *   best_seg   --first: the segment of the best candidate so far, or
 *              NO_SEG.  It only decreases; written under g_lock with a
 *              release store, read by the workers with acquire loads.
 *   best_p     that candidate's key (for DEC the pattern's head, not the
 *              chain's first prime)
 *   best_len   its chain's true length (for DEC, including any backward
 *              extension)
 *   best_plus  1 if that chain was still alive at the extension cap
 */
enum { INC, DEC };
struct shape {
    int on;                          /* searched in this run */
    const char *tag, *oeis;
    uint32_t offs[1000];             /* member offsets from the head */
    uint32_t *res, A;                /* admissible residues mod W */
    uint32_t *dtab;                  /* strike table, [i*J + oi] */
    uint64_t found, hist[NBUCKET];   /* counting: finished prefix only */
    uint64_t best_seg;               /* --first: best candidate so far */
    u128 best_p;
    int best_len, best_plus;
};
/* both shapes start switched off with no candidate; main switches on INC,
   or the shapes --gaps names */
static struct shape g_sh[2] = {
    { .tag = "inc", .oeis = "A016045", .best_seg = NO_SEG },
    { .tag = "dec", .oeis = "A263049", .best_seg = NO_SEG },
};

/*
 * Pre-sieve: the first g_nps sieve primes are applied as precomputed bit
 * patterns against all L offsets, several primes per pattern (CRT), with
 * whole-word ANDs.  The remaining primes up to g_depth are struck bit by
 * bit against the first J offsets only.
 *
 * struct psgroup, one per group of consecutive pre-sieve primes, built by
 * presieve_init and read-only afterwards:
 *   pat[d]     shape d's pattern (NULL if the shape is off).  Bit x is 1,
 *              "allowed", unless x = -W^-1 * o (mod q) for a prime q of
 *              the group and a member offset o.  It has period P and is
 *              stored P + KBLOCKS + 128 bits long, so a class can read
 *              KBLOCKS bits, plus the word its shifts need, from any start
 *              below P.  The GPU back ends copy it at exactly that length.
 *   P          the period, the product of the group's primes (at most
 *              g_pscap)
 *   first, n   the group's primes are g_q[first .. first+n)
 * and the tables around it:
 *   g_groups, g_ngroups   the groups
 *   g_nps        how many sieve primes are pre-sieved: those up to
 *                --presieve
 *   g_crt[i]     CRT coefficient of g_q[i] in its group: 1 mod g_q[i] and
 *                0 mod the group's other primes, so a sum of r_q * g_crt
 *                is the residue R with R = r_q mod every q
 *   g_presieve   --presieve (default 199, at most 2^16)
 *   g_pscap      maximum pattern period in bits (2^24, the best measured:
 *                about 4 MB of patterns at the defaults)
 */
struct psgroup {
    uint64_t *pat[2];                /* per shape: 1 = allowed; period P,
                                        then +K bits */
    uint32_t P, first, n;            /* period; primes g_q[first..first+n) */
};
static struct psgroup *g_groups;
static uint32_t g_ngroups, g_nps;
static uint64_t *g_crt;              /* CRT coefficient of g_q[i] in its group */
static uint32_t g_presieve = 199;
static uint32_t g_pscap = 1u << 24;  /* max pattern period, bits */

/*
 * Frontier bookkeeping, identical to gapchain_ps, all guarded by g_lock
 * and kept by seg_complete:
 *   g_frontier   how many leading segments are finished: every segment
 *                below it is complete and counted in the shapes' found and
 *                hist.  It only increases; checkpoints save it as "done".
 *   struct pend  a segment that finished while a lower one was still
 *                unfinished: its number and its histogram per shape, held
 *                until the frontier reaches it
 *   g_pend, g_npend, g_cpend   those pending segments, how many, capacity
 * g_lock also guards each shape's found, hist and best_* fields.
 */
static pthread_mutex_t g_lock = PTHREAD_MUTEX_INITIALIZER;
static uint64_t g_frontier;
struct pend { uint64_t seg, hist[2][NBUCKET]; };
static struct pend *g_pend;
static size_t g_npend, g_cpend;

/*
 *   g_out      serializes output: chains on stdout, messages and the status
 *              line on stderr, and the log
 *   g_stop     set by the first SIGINT or SIGTERM (on_signal); the workers
 *              and claim_segments poll it
 *   g_active   worker threads still running, the GPU feeder included;
 *              set by main, decremented atomically by each worker as it
 *              exits, and monitor() returns when it reaches 0
 */
static pthread_mutex_t g_out = PTHREAD_MUTEX_INITIALIZER;
static volatile sig_atomic_t g_stop;
static int g_active;

/*
 *   g_ckfile   --checkpoint file, or NULL
 *   g_cktmp    g_ckfile with ".tmp" appended: written, then renamed over it
 *   g_ckint    --interval, seconds between checkpoints; 0 = only at exit
 *   g_t0       now_s() when the workers started (or when an already
 *              complete checkpoint is reported), for elapsed time and rate
 *   g_base     the frontier when this run started, so the rate counts only
 *              this run's work
 */
static const char *g_ckfile;
static char *g_cktmp;
static unsigned g_ckint = 60;
static double g_t0;
static uint64_t g_base;

/*
 * now_s -- the monotonic clock, in seconds.
 *
 * CLOCK_MONOTONIC measures intervals and ignores changes to the wall
 * clock: the elapsed time, rate and ETA (g_t0, format_progress, the
 * summaries) and monitor()'s schedule.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   Seconds since an arbitrary fixed point, with nanosecond resolution.
 * Side effects:
 *   None.
 * Failure modes:
 *   clock_gettime's return value is not checked; with this clock and a
 *   valid pointer it does not fail.
 * Thread safety:
 *   Any thread.
 */
static double now_s(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/* opened by main in append mode, NULL without --log; written under g_out */
static FILE *g_log;                  /* --log: timestamped copy of messages */

/*
 * term_width -- the width of the terminal on stderr, in columns.
 *
 * The status line must fit on one screen line: a longer status line would
 * wrap and stop overwriting, since "\r" only returns to the start of the
 * last screen line.  note() and main use it to blank the line, monitor()
 * to fit the line to the screen.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   The column count TIOCGWINSZ reports, if above 1; otherwise 80 (stderr
 *   is not a terminal, or the ioctl failed).
 * Side effects:
 *   One ioctl on stderr.
 * Failure modes:
 *   None: every failure gives 80.
 * Thread safety:
 *   Any thread.
 */
static int term_width(void)
{
    struct winsize ws;
    if (ioctl(STDERR_FILENO, TIOCGWINSZ, &ws) == 0 && ws.ws_col > 1)
        return ws.ws_col;
    return 80;
}

/*
 * log_time -- the local time as "YYYY-MM-DD HH:MM:SS", the log's timestamp.
 *
 * Inputs:
 *   ts       output buffer
 *   n        its size, at least 20 bytes (callers pass 32)
 * Outputs:
 *   ts, NUL-terminated.
 * Side effects:
 *   Reads the clock and the local time zone.
 * Failure modes:
 *   With n below 20, strftime fails and ts is left indeterminate.
 * Thread safety:
 *   Any thread (localtime_r).
 */
static void log_time(char *ts, size_t n)
{
    time_t now = time(NULL);
    struct tm tm;
    localtime_r(&now, &tm);
    strftime(ts, n, "%Y-%m-%d %H:%M:%S", &tm);
}

/*
 * log_locked -- append text to the --log file, one timestamped line per
 * line.
 *
 * Append text to the log, one timestamped line per non-empty line, so
 * messages that open with a blank line (the summaries) still log cleanly.
 * Caller holds g_out.  All lines of one call share a timestamp, and the
 * log is flushed after each call.  Used by note(), log_note() and
 * monitor().
 *
 * Inputs:
 *   text     NUL-terminated, possibly several lines; a last line without
 *            "\n" is logged too
 * Outputs:
 *   None.
 * Side effects:
 *   Writes and flushes g_log; nothing at all without --log.
 * Failure modes:
 *   Write errors on the log are ignored.
 * Thread safety:
 *   The caller must hold g_out.
 */
static void log_locked(const char *text)
{
    if (!g_log)
        return;
    char ts[32];
    log_time(ts, sizeof ts);
    for (const char *s = text; *s; ) {
        size_t n = strcspn(s, "\n");
        if (n)
            fprintf(g_log, "%s  %.*s\n", ts, (int)n, s);
        s += n + (s[n] == '\n');
    }
    fflush(g_log);
}

/*
 * note -- a message for the terminal and the log, clearing any status line
 * first.
 *
 * printf-style.  With the live status line on (g_progress), the line is
 * blanked first, so the message replaces it and the next repaint starts
 * on the line below.  Every human-readable message goes through here:
 * errors, candidates, the header, resume notices and the summaries.
 * --quiet does not silence it; it only suppresses progress output.
 *
 * Inputs:
 *   fmt, ...  printf format and arguments; the text should end in "\n"
 * Outputs:
 *   None.
 * Side effects:
 *   Writes and flushes stderr; appends to the log through log_locked.
 * Failure modes:
 *   The text is cut at 4095 bytes.  Write errors are ignored.
 * Thread safety:
 *   Any thread; takes g_out, so never call it with g_out held.  Not
 *   async-signal-safe.  seg_complete calls it with g_lock held, the one
 *   place the two locks nest.
 */
static void note(const char *fmt, ...)
{
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    pthread_mutex_lock(&g_out);
    if (g_progress)
        fprintf(stderr, "\r%*s\r", term_width() - 1, "");
    fputs(buf, stderr);
    fflush(stderr);
    log_locked(buf);
    pthread_mutex_unlock(&g_out);
}

/*
 * log_note -- a message for the log only.
 *
 * For records that belong in the log but would clutter the terminal: the
 * command line and process ID at startup and the exit status; the GPU
 * back ends also log enlarged lists and retried units with it.
 *
 * Inputs:
 *   fmt, ...  printf format and arguments
 * Outputs:
 *   None.
 * Side effects:
 *   Appends to the log through log_locked; nothing without --log.
 * Failure modes:
 *   The text is cut at 4095 bytes.  Write errors are ignored.
 * Thread safety:
 *   Any thread; takes g_out, so never call it with g_out held.
 */
static void log_note(const char *fmt, ...)
{
    char buf[4096];
    va_list ap;
    va_start(ap, fmt);
    vsnprintf(buf, sizeof buf, fmt, ap);
    va_end(ap);
    pthread_mutex_lock(&g_out);
    log_locked(buf);
    pthread_mutex_unlock(&g_out);
}

/*
 * die_oom -- report that memory ran out, and end the program at once.
 *
 * Every allocation the search cannot do without ends here when it fails,
 * in setup or in any thread.  The chains printed so far are flushed first;
 * no new checkpoint is written, so the last one stands and a resume repeats
 * the work done since.
 *
 * Inputs:
 *   what     what was being allocated, for the message
 * Outputs:
 *   None; it does not return.
 * Side effects:
 *   Flushes stdout under g_out; prints "gapsieve: out of memory (WHAT)" on
 *   stderr and in the log; ends the process with _exit(1), which skips
 *   atexit handlers and stops every other thread where it is.
 * Failure modes:
 *   None of its own: it allocates nothing (note formats into a stack
 *   buffer).
 * Thread safety:
 *   Any thread that does not hold g_out, which it takes to flush stdout and
 *   again through note.  seg_complete calls it with g_lock held, which is
 *   the allowed nesting.
 */
static __attribute__((noreturn)) void die_oom(const char *what)
{
    pthread_mutex_lock(&g_out);
    fflush(stdout);
    pthread_mutex_unlock(&g_out);
    note("gapsieve: out of memory (%s)\n", what);
    _exit(1);
}

/*
 * check_stdout -- flush the chains, and stop the program if writing them
 * has failed.
 *
 * A write error on stdout (a full disk, say) means chain lines may be lost,
 * so the search cannot go on, and no checkpoint may count the segments
 * whose chains were lost.  write_checkpoint calls this before it writes
 * the file, and main before and after the summary.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None; it returns only if every write so far succeeded.
 * Side effects:
 *   Flushes stdout under g_out.  On an error: prints why on stderr and in
 *   the log and ends the process with _exit(1), leaving the last checkpoint
 *   as it was, so a resume repeats the work since.
 * Failure modes:
 *   The reason shown is the flush's own error; an earlier write error
 *   (ferror) is reported without one, since its errno is gone.  A closed
 *   pipe usually ends the process with SIGPIPE before this sees it.
 * Thread safety:
 *   Any thread that does not hold g_out.
 */
static void check_stdout(void)
{
    pthread_mutex_lock(&g_out);
    int err = fflush(stdout) ? errno : 0;
    int bad = err || ferror(stdout);
    pthread_mutex_unlock(&g_out);
    if (bad) {
        note("gapsieve: writing the chains to standard output failed%s%s; "
             "stopping\n", err ? ": " : "", err ? strerror(err) : "");
        _exit(1);
    }
}

/*
 * fmt_dur -- a duration as HH:MM:SS, or as DdHH:MM:SS from one day up
 * ("1d10:14:58").
 *
 * For the ETA and elapsed fields of the status line and the summaries.
 * Fractions of a second are dropped.
 *
 * Inputs:
 *   buf, n   output buffer and its size (callers pass 32)
 *   s        duration in seconds
 * Outputs:
 *   buf holds the text, or "--:--:--" when s is negative, NaN or above
 *   3e8 s (about 9.5 years), as for an ETA before there is a rate.
 * Side effects:
 *   None.
 * Failure modes:
 *   snprintf cuts the text if n is too small.
 * Thread safety:
 *   Any thread.
 */
static void fmt_dur(char *buf, size_t n, double s)
{
    if (!(s >= 0.0) || s > 3.0e8) {
        snprintf(buf, n, "--:--:--");
        return;
    }
    uint64_t t = (uint64_t)s, d = t / 86400;
    t %= 86400;
    if (d)
        snprintf(buf, n, "%" PRIu64 "d%02" PRIu64 ":%02" PRIu64 ":%02" PRIu64,
                 d, t / 3600, (t / 60) % 60, t % 60);
    else
        snprintf(buf, n, "%02" PRIu64 ":%02" PRIu64 ":%02" PRIu64,
                 t / 3600, (t / 60) % 60, t % 60);
}

/*
 * fmt_rate -- a rate in integers per second with a decimal prefix, as in
 * "144.10T/s".
 *
 * Inputs:
 *   buf, n   output buffer and its size
 *   v        the rate, per second, >= 0
 * Outputs:
 *   buf holds v divided by 1000 per prefix (K, M, G, T, P), with two
 *   decimals.
 * Side effects:
 *   None.
 * Failure modes:
 *   Rates of 1000P/s and up stay in P.  snprintf cuts the text if n is
 *   too small.
 * Thread safety:
 *   Any thread.
 */
static void fmt_rate(char *buf, size_t n, double v)
{
    static const char *unit[] = { "", "K", "M", "G", "T", "P" };
    int i = 0;
    while (v >= 1000.0 && i < 5) {
        v /= 1000.0;
        i++;
    }
    snprintf(buf, n, "%.2f%s/s", v, unit[i]);
}

/*
 * parse_num -- parse a number exactly into 128 bits.
 *
 * Parse N exactly.  Plain digits, e-notation (2.5e15) and magnitude suffixes
 * (300T) all go through integer arithmetic, since floating point cannot hold
 * numbers this large exactly; a fractional value rounds half up.  Separators
 * , _ and space are ignored.  "max" is the largest value, which main lowers
 * to what the search can reach.
 *
 * Accepted, once the separators are gone: "max", or digits with at most
 * one decimal point, then optionally e or E with an optional sign and
 * digits, then optionally one suffix K (1e3), M (1e6), G or B (1e9), T
 * (1e12) or P (1e15) in either case.  The digits are collected as an
 * integer mantissa and the point, the exponent and the suffix as one power
 * of ten, so the value is exact and rounded once, at the end.  Used by
 * main (--start, --end), parse_u64 (--depth, --presieve) and
 * read_checkpoint (the 128-bit fields).
 *
 * Inputs:
 *   arg      NUL-terminated text
 *   out      where the value goes
 * Outputs:
 *   0 with *out set; -1 on any error, *out untouched.
 * Side effects:
 *   None.
 * Failure modes:
 *   -1 for: no characters, or more than 127, after removing separators; no
 *   digits; a sign on the number (negatives are not accepted); a second
 *   decimal point; an exponent with no digits or above 1000 in size; an
 *   unknown suffix, or anything after one; other characters, tabs
 *   included; a mantissa or result that does not fit in 128 bits.
 * Thread safety:
 *   Any thread.
 */
static int parse_num(const char *arg, u128 *out)
{
    char buf[128];
    size_t n = 0;
    for (const char *s = arg; *s; s++) {
        if (*s == ',' || *s == '_' || *s == ' ')
            continue;
        if (n + 1 >= sizeof buf)
            return -1;
        buf[n++] = *s;
    }
    buf[n] = '\0';
    if (!n)
        return -1;
    if (!strcmp(buf, "max")) {
        *out = U128_MAX;
        return 0;
    }

    /* the mantissa's digits, with its decimal point moved into exp */
    u128 m = 0;
    int exp = 0, digits = 0, point = 0;
    const char *s = buf;
    for (; *s; s++) {
        if (*s == '.' && !point) {
            point = 1;
            continue;
        }
        if (!isdigit((unsigned char)*s))
            break;
        unsigned dg = (unsigned)(*s - '0');
        if (m > (U128_MAX - dg) / 10)
            return -1;
        m = m * 10 + dg;
        digits++;
        exp -= point;
    }
    if (!digits)
        return -1;
    if (*s == 'e' || *s == 'E') {
        int neg = 0, e = 0, ed = 0;
        s++;
        if (*s == '+' || *s == '-')
            neg = *s++ == '-';
        for (; isdigit((unsigned char)*s); s++, ed++)
            if ((e = e * 10 + (*s - '0')) > 1000)
                return -1;
        if (!ed)
            return -1;
        exp += neg ? -e : e;
    }
    if (*s) {
        switch (toupper((unsigned char)*s)) {
        case 'K': exp += 3;  break;
        case 'M': exp += 6;  break;
        case 'B':
        case 'G': exp += 9;  break;
        case 'T': exp += 12; break;
        case 'P': exp += 15; break;
        default:  return -1;
        }
        if (*++s)
            return -1;
    }
    for (; exp > 0; exp--) {
        if (m > U128_MAX / 10)
            return -1;
        m *= 10;
    }
    /*
     * the last digit dropped is the most significant one: round on it.  It
     * alone decides whether the dropped fraction is at least 1/2, so this
     * is exact round-half-up.
     */
    int up = 0;
    for (; exp < 0; exp++) {
        up = m % 10 >= 5;
        m /= 10;
    }
    *out = m + (u128)up;
    return 0;
}

/*
 * parse_u64 -- parse_num for a value that must fit in 64 bits.
 *
 * Used for --depth and --presieve, which main then range-checks.
 *
 * Inputs:
 *   arg      text, as for parse_num
 *   out      where the value goes
 * Outputs:
 *   0 with *out set, else -1.
 * Side effects:
 *   None.
 * Failure modes:
 *   -1 for anything parse_num rejects and for values above UINT64_MAX,
 *   "max" included.
 * Thread safety:
 *   Any thread.
 */
static int parse_u64(const char *arg, uint64_t *out)
{
    u128 v;
    if (parse_num(arg, &v) || v > UINT64_MAX)
        return -1;
    *out = (uint64_t)v;
    return 0;
}

/*
 * u128_str -- decimal text of v into buf, which needs 40 bytes.
 *
 * printf has no 128-bit conversion, so v is cut into 19-digit pieces with
 * 10^19: one piece up to 2^64 - 1, two below 10^19 * 2^64, and three, 39
 * digits with the first 1..3, above that.
 *
 * Inputs:
 *   buf      output, 40 bytes: 39 digits for U128_MAX and the NUL
 *   v        the value
 * Outputs:
 *   buf, NUL-terminated, which is also returned so the call can be a
 *   printf argument.
 * Side effects:
 *   None.
 * Failure modes:
 *   A smaller buffer is overrun: the size 40 is assumed, not passed.
 * Thread safety:
 *   Any thread.
 */
static char *u128_str(char *buf, u128 v)
{
    const uint64_t e19 = 10000000000000000000ULL;
    if (v <= UINT64_MAX) {
        snprintf(buf, 40, "%" PRIu64, (uint64_t)v);
        return buf;
    }
    u128 hi = v / e19;                          /* below 3.5e19 */
    uint64_t lo = (uint64_t)(v % e19);
    if (hi <= UINT64_MAX) {
        snprintf(buf, 40, "%" PRIu64 "%019" PRIu64, (uint64_t)hi, lo);
    } else {                                    /* 39 digits, the first 1..3 */
        buf[0] = (char)('0' + (int)(hi / e19));
        snprintf(buf + 1, 39, "%019" PRIu64 "%019" PRIu64,
                 (uint64_t)(hi % e19), lo);
    }
    return buf;
}

/*
 * U128S -- u128_str into a temporary that lives until the end of the
 * enclosing block.
 *
 * The temporary is a compound literal, so each U128S in one printf call has
 * its own buffer; the pointer must not be kept beyond the block.
 *
 * Inputs:
 *   v        a u128 expression, evaluated once
 * Outputs:
 *   A char * to the decimal text.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Any thread; the buffer is automatic.
 */
#define U128S(v) u128_str((char[40]){ 0 }, (v))

/* ---------- primality: Montgomery arithmetic, deterministic MR ---------- */

/*
 * Three kinds of test, all Miller-Rabin in Montgomery form:
 *   the screen     base 2 only, LANES numbers at a time (sprp2_xN,
 *                  sprp2w_xN), over the sieve's survivors member by member
 *   the cheap test trial division by 3..37 plus base 2 (probable_prime),
 *                  for members and interlopers during verification
 *   the proof      is_prime: 12 bases below 2^64 (is_prime64), 13 above
 *                  (is_prime_wide)
 * The first two can only prove a number composite; "prime" from them is
 * provisional until is_prime agrees.  Below 2^64 the arithmetic is one
 * word with R = 2^64; the two-word versions with R = 2^128 follow.
 */

/*
 * struct mont -- a one-word Montgomery context, R = 2^64, filled by
 * mont_init and used by mont_mul and sprp (the 12-base proof below 2^64):
 *   n      the modulus, odd, >= 3
 *   ninv   -n^-1 mod 2^64, the REDC multiplier
 *   r2     R^2 mod n = 2^128 mod n; mont_mul(x, r2) = x*R mod n puts x
 *          into Montgomery form
 *   one    R mod n = 2^64 mod n, the Montgomery form of 1
 */
struct mont { uint64_t n, ninv, r2, one; };

/*
 * mont_mul -- Montgomery product a*b/2^64 mod n, one word (REDC).
 *
 * t = a*b, plus the multiple lo*n of n that makes its low word zero, is
 * divided by 2^64; the quotient is below 2n, and one conditional
 * subtraction finishes.  A REDC sum needing 129 bits was one of two
 * silent bugs testing caught (README_SIEVE.md); the comment inside shows
 * how it is handled.
 *
 * Inputs:
 *   m        context from mont_init
 *   a, b     operands below n (in Montgomery form for a Montgomery product)
 * Outputs:
 *   a*b*2^-64 mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   The bound needs a*b < n*2^64, which a, b < n guarantees; larger
 *   operands can give an unreduced or wrong result.
 * Thread safety:
 *   Any thread.
 */
static uint64_t mont_mul(const struct mont *m, uint64_t a, uint64_t b)
{
    /* t + lo*n can need 129 bits when n > 2^63, so sum the halves: the low
     * 64 bits cancel by construction, leaving only their carry. */
    __uint128_t t = (__uint128_t)a * b;
    uint64_t lo = (uint64_t)t * m->ninv;
    __uint128_t mn = (__uint128_t)lo * m->n;
    __uint128_t r = (t >> 64) + (mn >> 64) + ((uint64_t)t != 0);
    if (r >= m->n)
        r -= m->n;
    return (uint64_t)r;
}

/*
 * mont_init -- set up a one-word Montgomery context for odd n.
 *
 * ninv by Newton's iteration: inv = n is already n^-1 to 3 bits (n*n = 1
 * mod 8 for odd n), and each step doubles the correct bits, so five steps
 * give 96 >= 64.  one = 2^64 mod n takes a 64-bit remainder, r2 = 2^128
 * mod n a 128-bit one.  The remainder for one must be unsigned, as here: a
 * signed 2^64 mod n was the other early bug, and it disabled the primality
 * test entirely (README_SIEVE.md).  Used by is_prime64.
 *
 * Inputs:
 *   m        context to fill
 *   n        odd modulus, >= 3
 * Outputs:
 *   *m.
 * Side effects:
 *   None.
 * Failure modes:
 *   An even n has no inverse mod 2^64, and the context is meaningless;
 *   n = 0 divides by zero.
 * Thread safety:
 *   Any thread.
 */
static void mont_init(struct mont *m, uint64_t n)
{
    m->n = n;
    uint64_t inv = n;                 /* Newton: inverse of n mod 2^64 */
    for (int i = 0; i < 5; i++)
        inv *= 2 - n * inv;
    m->ninv = (uint64_t)0 - inv;      /* -n^-1 mod 2^64 */
    m->one = (0 - n) % n;             /* unsigned: (2^64 - n) mod n = 2^64 mod n */
    __uint128_t r2 = ((__uint128_t)m->one << 64) % n;
    m->r2 = (uint64_t)r2;             /* 2^128 mod n */
}

/*
 * sprp -- strong probable-prime (Miller-Rabin) test of n = m->n to base a.
 *
 * n - 1 = d * 2^s with d odd; a^d by right-to-left binary exponentiation
 * in Montgomery form; n passes if a^d = 1 or -1, or a^(d*2^i) = -1 for
 * some 0 < i < s.  Used by is_prime64 with the bases 2..37.
 *
 * Inputs:
 *   m        context from mont_init, odd n >= 3
 *   a        the base; one at or above n is reduced mod n first
 * Outputs:
 *   0: n is certainly composite.  1: n is a strong probable prime to base
 *   a, or a = 0 mod n (no information, counted as a pass).
 * Side effects:
 *   None.
 * Failure modes:
 *   None for a valid context.
 * Thread safety:
 *   Any thread.
 */
static int sprp(const struct mont *m, uint64_t a)
{
    uint64_t n = m->n;
    if (a >= n) {
        a %= n;
        if (!a)
            return 1;
    }
    uint64_t d = n - 1;
    int s = __builtin_ctzll(d);
    d >>= s;

    uint64_t x = mont_mul(m, a, m->r2);          /* a in Montgomery form */
    uint64_t r = m->one, nm1 = mont_mul(m, n - 1, m->r2);
    for (uint64_t e = d; e; e >>= 1) {
        if (e & 1)
            r = mont_mul(m, r, x);
        x = mont_mul(m, x, x);
    }
    if (r == m->one || r == nm1)
        return 1;
    while (--s > 0) {
        r = mont_mul(m, r, r);
        if (r == nm1)
            return 1;
    }
    return 0;
}

/*
 * The 12 smallest primes, 2..37: is_prime64's trial divisors and
 * Miller-Rabin bases, and from 3 on probable_prime's trial divisors.
 */
static const uint32_t small_primes[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23,
                                         29, 31, 37 };

/*
 * is_prime64 -- deterministic primality test for any 64-bit n.
 *
 * deterministic for all n < 2^64 (12-base bound is 3.18e23).  Trial
 * division by 2..37 settles every multiple of those primes, and every n
 * below 41^2 = 1681, which with no factor up to 37 is prime.  Anything
 * else gets Miller-Rabin to the 12 bases 2..37, which is correct for all n
 * below 3.18e23, so for every 64-bit n.  This is is_prime below 2^64.
 *
 * Inputs:
 *   n        any value
 * Outputs:
 *   1 if n is prime, else 0 (0 and 1 are not prime).
 * Side effects:
 *   None.
 * Failure modes:
 *   None: exact for every input.
 * Thread safety:
 *   Any thread.
 */
static int is_prime64(uint64_t n)
{
    if (n < 2)
        return 0;
    for (int i = 0; i < 12; i++) {
        if (n % small_primes[i] == 0)
            return n == small_primes[i];
    }
    if (n < 41 * 41)
        return 1;
    struct mont m;
    mont_init(&m, n);
    for (int i = 0; i < 12; i++)
        if (!sprp(&m, small_primes[i]))
            return 0;
    return 1;
}

/*
 * mmul -- mont_mul with the modulus and -n^-1 passed directly, inline, for
 * the base-2 tests' inner loops.
 *
 * The same REDC as mont_mul.  t + lo*n can need 129 bits when n > 2^63, so
 * the high halves are added and the low halves contribute only their carry:
 * they sum to 0 mod 2^64 by construction, which makes the carry 1 exactly
 * when the low word of t is nonzero.
 *
 * Inputs:
 *   a, b     operands below n
 *   n        odd modulus below 2^64
 *   ninv     -n^-1 mod 2^64
 * Outputs:
 *   a*b*2^-64 mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   As mont_mul: the bound needs a*b < n*2^64.
 * Thread safety:
 *   Any thread.
 */
static inline uint64_t mmul(uint64_t a, uint64_t b, uint64_t n, uint64_t ninv)
{
    __uint128_t t = (__uint128_t)a * b;
    uint64_t lo = (uint64_t)t * ninv;
    __uint128_t mn = (__uint128_t)lo * n;
    __uint128_t r = (t >> 64) + (mn >> 64) + ((uint64_t)t != 0);
    if (r >= n)
        r -= n;
    return (uint64_t)r;
}

/*
 * sprp2 -- base-2 strong probable-prime test for one odd n, 2 < n < 2^64.
 *
 * Base-2 strong probable-prime test for odd n > 2, specialised: left-to-right
 * exponentiation where "multiply by the base" is a modular doubling, and no
 * R^2 (so no 128-bit division) because the base never enters Montgomery form
 * through a multiply.  A "composite" verdict is a proof.
 *
 * The base's Montgomery form, 2R mod n, is just R mod n doubled, and R mod
 * n = 2^64 mod n is one 64-bit remainder.  Used by probable_prime below
 * 2^64; sprp2_xN is the batched version the screen uses.
 *
 * Inputs:
 *   n        odd, 2 < n < 2^64
 * Outputs:
 *   0: n is composite (certain).  1: n is a base-2 strong probable prime;
 *   every odd prime passes, and so do base-2 strong pseudoprimes such as
 *   2047.
 * Side effects:
 *   None.
 * Failure modes:
 *   n = 1 is undefined (d = 0, and __builtin_ctzll(0) is undefined); an
 *   even n gives a meaningless answer.
 * Thread safety:
 *   Any thread.
 */
static int sprp2(uint64_t n)
{
    uint64_t inv = n;
    for (int i = 0; i < 5; i++)
        inv *= 2 - n * inv;
    uint64_t ninv = (uint64_t)0 - inv;
    uint64_t one = ((uint64_t)0 - n) % n;        /* 2^64 mod n */
    uint64_t nm1 = n - one;                      /* Montgomery form of -1 */
    uint64_t d = n - 1;
    int s = __builtin_ctzll(d);
    d >>= s;

    /*
     * Starting at 2 accounts for d's top bit; each lower bit squares, then
     * doubles if the bit is set.  A doubling compares r with n - r rather
     * than forming r + r, which could overflow when n > 2^63.
     */
    int b = 63 - __builtin_clzll(d);
    uint64_t r = one >= n - one ? one - (n - one) : one + one;   /* 2 */
    while (--b >= 0) {
        r = mmul(r, r, n, ninv);
        if ((d >> b) & 1)
            r = r >= n - r ? r - (n - r) : r + r;
    }
    if (r == one || r == nm1)
        return 1;
    while (--s > 0) {
        r = mmul(r, r, n, ninv);
        if (r == nm1)
            return 1;
    }
    return 0;
}

/*
 * LANES -- how many independent base-2 tests sprp2_xN and sprp2w_xN run in
 * lockstep, and so the batch size of screen_member.  4 measured best: two
 * leave throughput unused and eight was slower (README_SIEVE.md).  Set it
 * at build time with -DLANES=N, N >= 1.
 */
#ifndef LANES
#define LANES 4
#endif

/*
 * sprp2_xN -- sprp2 on LANES numbers at once, for the screen below 2^64.
 *
 * sprp2 on LANES independent odd n > 2 in lockstep.  One test is a chain of
 * ~60 dependent Montgomery squarings, so a single test leaves the multipliers
 * mostly idle; interleaved chains keep them busy (4 measured best).  Selects
 * replace the per-bit branch, which is unpredictable.  ok[l] = 1 iff n[l] is
 * a base-2 strong probable prime -- exactly sprp2(n[l]).
 *
 * Every lane starts at 1 and runs the same bit positions, from the highest
 * top bit of any lane's d down to bit 0; a lane with a shorter d squares 1
 * until its own top bit, where 1 squared and doubled gives 2, as in sprp2.
 * Called by screen_member for segments whose members stay below 2^64.
 *
 * Inputs:
 *   nv       LANES odd numbers, each 2 < n < 2^64
 *   ok       LANES results
 * Outputs:
 *   ok[l] as above.
 * Side effects:
 *   None.
 * Failure modes:
 *   As sprp2, lane by lane: n = 1 is undefined, an even n meaningless.
 * Thread safety:
 *   Any thread.
 */
static void sprp2_xN(const uint64_t *nv, int *ok)
{
    uint64_t n[LANES], ninv[LANES], one[LANES], nm1[LANES], d[LANES], r[LANES];
    int s[LANES], top = 0;

    for (int l = 0; l < LANES; l++) {
        uint64_t inv = n[l] = nv[l];
        for (int i = 0; i < 5; i++)
            inv *= 2 - n[l] * inv;
        ninv[l] = (uint64_t)0 - inv;
        one[l] = ((uint64_t)0 - n[l]) % n[l];
        nm1[l] = n[l] - one[l];
        d[l] = n[l] - 1;
        s[l] = __builtin_ctzll(d[l]);
        d[l] >>= s[l];
        int b = 63 - __builtin_clzll(d[l]);
        top = b > top ? b : top;
        r[l] = one[l];                /* squaring 1 is harmless above top */
    }
    /*
     * Square every lane, then double the lanes whose bit b of d is set:
     * the mask m is all ones there, and selects the doubled value without
     * a branch.
     */
    for (int b = top; b >= 0; b--) {
        for (int l = 0; l < LANES; l++)
            r[l] = mmul(r[l], r[l], n[l], ninv[l]);
        for (int l = 0; l < LANES; l++) {
            uint64_t y = n[l] - r[l];
            uint64_t dbl = r[l] >= y ? r[l] - y : r[l] + r[l];
            uint64_t m = (uint64_t)0 - ((d[l] >> b) & 1);
            r[l] = (dbl & m) | (r[l] & ~m);
        }
    }
    /* r = 2^d: pass on 1 or -1, else square up to s-1 times seeking -1 */
    for (int l = 0; l < LANES; l++) {
        uint64_t x = r[l];
        int good = x == one[l] || x == nm1[l];
        for (int i = 1; i < s[l] && !good; i++) {
            x = mmul(x, x, n[l], ninv[l]);
            good = x == nm1[l];
        }
        ok[l] = good;
    }
}

/* ---------- two-word arithmetic, for numbers from 2^64 up to PSI13 ---------- */

/*
 * Montgomery arithmetic over two 64-bit words, R = 2^128.  A segment that
 * reaches 2^64 is screened with it throughout, so it also sees numbers
 * just below 2^64.  The tests here take odd moduli below 2^82 (PSI13 is
 * about 2^81.46), the bound of mont_one2; mmul2 itself allows n < 2^127.
 */

/*
 * ctz128 -- the number of trailing zero bits of a nonzero 128-bit value.
 *
 * Inputs:
 *   x        nonzero
 * Outputs:
 *   0..127.
 * Side effects:
 *   None.
 * Failure modes:
 *   x = 0 is undefined (__builtin_ctzll(0)).
 * Thread safety:
 *   Any thread.
 */
static inline int ctz128(u128 x)                /* x != 0 */
{
    uint64_t lo = (uint64_t)x;
    return lo ? __builtin_ctzll(lo) : 64 + __builtin_ctzll((uint64_t)(x >> 64));
}

/*
 * top128 -- the index of the highest set bit of a nonzero 128-bit value.
 *
 * Inputs:
 *   x        nonzero
 * Outputs:
 *   0..127.
 * Side effects:
 *   None.
 * Failure modes:
 *   x = 0 is undefined (__builtin_clzll(0)).
 * Thread safety:
 *   Any thread.
 */
static inline int top128(u128 x)                /* top set bit; x != 0 */
{
    uint64_t hi = (uint64_t)(x >> 64);
    return hi ? 127 - __builtin_clzll(hi) : 63 - __builtin_clzll((uint64_t)x);
}

/*
 * mod_small -- x mod q for q < 2^32, without a 128-bit division.
 *
 * With x = hi*2^64 + lo, x mod q = ((hi mod q)*(2^64 mod q) + lo mod q)
 * mod q, and for q < 2^32 the sum stays below q*q < 2^64.  Used for a
 * segment's base mod W and mod each sieve prime (cpu_segment and the GPU
 * back ends), and for trial division above 2^64.
 *
 * Inputs:
 *   x        any value
 *   q        the divisor, 1 <= q < 2^32
 * Outputs:
 *   x mod q.
 * Side effects:
 *   None.
 * Failure modes:
 *   q = 0 divides by zero.
 * Thread safety:
 *   Any thread.
 */
static inline uint32_t mod_small(u128 x, uint32_t q)
{
    uint64_t r64 = ((uint64_t)0 - q) % q;       /* 2^64 mod q */
    return (uint32_t)(((uint64_t)(x >> 64) % q * r64 + (uint64_t)x % q) % q);
}

/*
 * neg_inv64 -- -n^-1 mod 2^64 for odd n, from its low word.
 *
 * The REDC multiplier of the two-word arithmetic.  The inverse mod 2^64
 * depends only on n mod 2^64; Newton's iteration as in mont_init.
 *
 * Inputs:
 *   n        odd
 * Outputs:
 *   -n^-1 mod 2^64.
 * Side effects:
 *   None.
 * Failure modes:
 *   An even n has no inverse; the result is then meaningless.
 * Thread safety:
 *   Any thread.
 */
static inline uint64_t neg_inv64(u128 n)
{
    uint64_t n0 = (uint64_t)n, inv = n0;         /* Newton, as in mont_init */
    for (int i = 0; i < 5; i++)
        inv *= 2 - n0 * inv;
    return (uint64_t)0 - inv;
}

/*
 * mmul2 -- two-word Montgomery product (CIOS), the inner loop of every test
 * above 2^64.
 *
 * Montgomery product a*b/2^128 mod n, for odd n < 2^127 and a, b < n: CIOS
 * over two 64-bit words, ninv = -n^-1 mod 2^64.  Each pass adds one word of
 * a*b, then a multiple of n that clears the low word, and drops that word.
 * Every sum fits in 128 bits, and the result is below n.  The running value
 * is kept in three words t2:t1:t0; after both passes it is below 2n, and
 * one conditional subtraction, done mod 2^128, reduces it.
 *
 * Inputs:
 *   a, b     operands below n
 *   n        odd modulus, n < 2^127
 *   ninv     neg_inv64(n)
 * Outputs:
 *   a*b*2^-128 mod n, below n.
 * Side effects:
 *   None.
 * Failure modes:
 *   Operands at or above n, or n >= 2^127, break those bounds and can give
 *   an unreduced or wrong result.
 * Thread safety:
 *   Any thread.
 */
static inline u128 mmul2(u128 a, u128 b, u128 n, uint64_t ninv)
{
    uint64_t a0 = (uint64_t)a, a1 = (uint64_t)(a >> 64);
    uint64_t b0 = (uint64_t)b, b1 = (uint64_t)(b >> 64);
    uint64_t n0 = (uint64_t)n, n1 = (uint64_t)(n >> 64);
    uint64_t t0, t1, t2, m;
    u128 c;

    c = (u128)a0 * b0;                          /* t = a*b0 */
    t0 = (uint64_t)c;
    c = (u128)a1 * b0 + (c >> 64);
    t1 = (uint64_t)c;
    t2 = (uint64_t)(c >> 64);
    m = t0 * ninv;                              /* t = (t + m*n) / 2^64 */
    c = ((u128)m * n0 + t0) >> 64;
    c += (u128)m * n1 + t1;
    t0 = (uint64_t)c;
    c = (c >> 64) + t2;
    t1 = (uint64_t)c;
    t2 = (uint64_t)(c >> 64);

    c = (u128)a0 * b1 + t0;                     /* t += a*b1 */
    t0 = (uint64_t)c;
    c = (u128)a1 * b1 + t1 + (c >> 64);
    t1 = (uint64_t)c;
    c = (c >> 64) + t2;
    t2 = (uint64_t)c;
    m = t0 * ninv;                              /* t = (t + m*n) / 2^64 */
    c = ((u128)m * n0 + t0) >> 64;
    c += (u128)m * n1 + t1;
    t0 = (uint64_t)c;
    c = (c >> 64) + t2;
    t1 = (uint64_t)c;
    t2 = (uint64_t)(c >> 64);

    u128 t = (u128)t1 << 64 | t0;               /* t < 2n */
    return t2 || t >= n ? t - n : t;
}

/*
 * mont_one2 -- 2^128 mod n, the two-word Montgomery form of 1.
 *
 * 2^128 mod n, the Montgomery form of 1, for odd n < 2^82.  A 128-bit
 * remainder is a slow library loop, so above 2^64 the quotient comes from
 * floating point: 2^128/n in double precision is within 2^13 of the truth,
 * the leftover multiple of n is small enough to estimate the same way, and
 * a final step either way makes the remainder exact.
 *
 * In detail: q, the double-precision estimate of 2^128/n (clamped below
 * 2^64), can miss on either side; r = 2^128 - q*n is computed mod 2^128
 * and read as signed, which is exact because |r| < 2^13 n < 2^95; a second
 * estimate of r/n removes almost all of r, and the loops bring it into
 * [0, n).  The library division had taken 13% of the time at -l 17, and
 * replacing it raised the two-word search from 103 to about 115 T/s
 * (README_SIEVE.md).  Called once per number by sprp2w, sprp2w_xN and
 * is_prime_wide.
 *
 * Inputs:
 *   n        odd, 1 < n < 2^82 (every number below PSI13 qualifies)
 * Outputs:
 *   2^128 mod n.
 * Side effects:
 *   None.
 * Failure modes:
 *   n >= 2^82 is outside the bound above and the result is not guaranteed;
 *   n = 0 divides by zero.
 * Thread safety:
 *   Any thread.
 */
static inline u128 mont_one2(u128 n)
{
    uint64_t n1 = (uint64_t)(n >> 64);
    if (!n1)                                    /* only in the segment at 2^64 */
        return ((u128)0 - n) % n;
    double dn = (double)n1 * 0x1p64 + (double)(uint64_t)n;
    double qd = 0x1p128 / dn;
    uint64_t q = qd < 0x1p64 ? (uint64_t)qd : UINT64_MAX;
    /* 2^128 - q*n, exact as a signed number: |it| < 2^13 n < 2^95 */
    __int128 r = (__int128)((u128)0 - (u128)q * n), sn = (__int128)n;
    double rd = (double)(int64_t)(r >> 64) * 0x1p64 + (double)(uint64_t)r;
    r -= (__int128)(int64_t)(rd / dn) * sn;
    while (r < 0)
        r += sn;
    while (r >= sn)
        r -= sn;
    return (u128)r;
}

/*
 * addmod2 -- a + b mod n, for a, b < n < 2^127.
 *
 * Compares a with n - b instead of comparing a + b with n, the same
 * overflow-safe form as the one-word doubling.  Used for the base-2
 * doublings and to build a base's Montgomery form in sprpw.
 *
 * Inputs:
 *   a, b     below n
 *   n        the modulus, n < 2^127
 * Outputs:
 *   (a + b) mod n.
 * Side effects:
 *   None.
 * Failure modes:
 *   Operands at or above n give an unreduced or wrong result.
 * Thread safety:
 *   Any thread.
 */
static inline u128 addmod2(u128 a, u128 b, u128 n)
{
    u128 y = n - b;
    return a >= y ? a - y : a + b;
}

/*
 * sprp2w -- base-2 strong probable-prime test for one odd n, two words.
 *
 * sprp2 for odd n > 2 below 2^127, in two-word Montgomery form.  The 2^127
 * is mmul2's bound; mont_one2 needs n < 2^82, which every number below
 * PSI13 meets.  The same left-to-right exponentiation with doublings as
 * sprp2.  Used by probable_prime above 2^64.
 *
 * Inputs:
 *   n        odd, 2 < n < 2^82
 * Outputs:
 *   0: n is composite (certain).  1: n is a base-2 strong probable prime.
 * Side effects:
 *   None.
 * Failure modes:
 *   n = 1 is undefined (ctz128(0)); an even n gives a meaningless answer;
 *   n >= 2^82 inherits mont_one2's limit.
 * Thread safety:
 *   Any thread.
 */
static int sprp2w(u128 n)
{
    uint64_t ninv = neg_inv64(n);
    u128 one = mont_one2(n);                    /* 2^128 mod n */
    u128 nm1 = n - one;
    u128 d = n - 1;
    int s = ctz128(d);
    d >>= s;

    int b = top128(d);
    u128 r = addmod2(one, one, n);              /* 2 */
    while (--b >= 0) {
        r = mmul2(r, r, n, ninv);
        if ((d >> b) & 1)
            r = addmod2(r, r, n);
    }
    if (r == one || r == nm1)
        return 1;
    while (--s > 0) {
        r = mmul2(r, r, n, ninv);
        if (r == nm1)
            return 1;
    }
    return 0;
}

/*
 * sprp2w_xN -- sprp2w on LANES numbers in lockstep, like sprp2_xN.
 *
 * Same scheme as sprp2_xN in two-word arithmetic: every lane starts at 1,
 * all lanes run the same bit positions, and a mask selects the doubled
 * value.  Four lanes are still best here (two measured within noise,
 * eight 17% slower; README_SIEVE.md).  Called by screen_member for a
 * segment that reaches 2^64.
 *
 * Inputs:
 *   nv       LANES odd numbers, each 2 < n < 2^82
 *   ok       LANES results
 * Outputs:
 *   ok[l] = sprp2w(nv[l]).
 * Side effects:
 *   None.
 * Failure modes:
 *   As sprp2w, lane by lane.
 * Thread safety:
 *   Any thread.
 */
static void sprp2w_xN(const u128 *nv, int *ok)
{
    u128 n[LANES], one[LANES], nm1[LANES], d[LANES], r[LANES];
    uint64_t ninv[LANES];
    int s[LANES], top = 0;

    for (int l = 0; l < LANES; l++) {
        n[l] = nv[l];
        ninv[l] = neg_inv64(n[l]);
        one[l] = mont_one2(n[l]);
        nm1[l] = n[l] - one[l];
        d[l] = n[l] - 1;
        s[l] = ctz128(d[l]);
        d[l] >>= s[l];
        int b = top128(d[l]);
        top = b > top ? b : top;
        r[l] = one[l];                /* squaring 1 is harmless above top */
    }
    for (int b = top; b >= 0; b--) {
        for (int l = 0; l < LANES; l++)
            r[l] = mmul2(r[l], r[l], n[l], ninv[l]);
        for (int l = 0; l < LANES; l++) {
            u128 dbl = addmod2(r[l], r[l], n[l]);
            u128 m = (u128)0 - (u128)((d[l] >> b) & 1);
            r[l] = (dbl & m) | (r[l] & ~m);
        }
    }
    for (int l = 0; l < LANES; l++) {
        u128 x = r[l];
        int good = x == one[l] || x == nm1[l];
        for (int i = 1; i < s[l] && !good; i++) {
            x = mmul2(x, x, n[l], ninv[l]);
            good = x == nm1[l];
        }
        ok[l] = good;
    }
}

/*
 * sprpw -- strong probable-prime test to a small base, two-word Montgomery.
 *
 * strong probable-prime test to base a < n, n odd, two-word Montgomery.
 * The base enters Montgomery form, a*2^128 mod n, by doubling and adding
 * `one` along a's bits, with no multiply and no division; then a^d by
 * right-to-left binary exponentiation and the strong test's checks.  ninv
 * and one are computed once per n by the caller, is_prime_wide, for all
 * 13 bases.
 *
 * Inputs:
 *   n        odd, n < 2^127; one must be exact, so in practice n < 2^82
 *   ninv     neg_inv64(n)
 *   one      mont_one2(n) = 2^128 mod n
 *   a        the base, 1 <= a < 2^32, a < n
 * Outputs:
 *   0: n is composite (certain).  1: n is a strong probable prime to base
 *   a.
 * Side effects:
 *   None.
 * Failure modes:
 *   a = 0 is undefined (__builtin_clz(0)).  A base that is a multiple of
 *   n becomes 0 and gives "composite" even for a prime n.
 * Thread safety:
 *   Any thread.
 */
static int sprpw(u128 n, uint64_t ninv, u128 one, uint32_t a)
{
    u128 nm1 = n - one, d = n - 1;
    int s = ctz128(d);
    d >>= s;

    u128 x = 0;                                 /* a*2^128 mod n */
    for (int b = 31 - __builtin_clz(a); b >= 0; b--) {
        x = addmod2(x, x, n);
        if ((a >> b) & 1)
            x = addmod2(x, one, n);
    }
    u128 r = one;
    for (u128 e = d; e; e >>= 1) {
        if (e & 1)
            r = mmul2(r, x, n, ninv);
        x = mmul2(x, x, n, ninv);
    }
    if (r == one || r == nm1)
        return 1;
    while (--s > 0) {
        r = mmul2(r, r, n, ninv);
        if (r == nm1)
            return 1;
    }
    return 0;
}

/*
 * is_prime_wide -- deterministic primality test above 2^64.
 *
 * deterministic for 41 < n < PSI13: the 13 smallest prime bases.  Trial
 * division by those 13 primes comes first (a hit means composite, as n
 * exceeds them all), then Miller-Rabin to each base, 2..41.  Sorenson and
 * Webster (2015) proved these 13 bases correct for every n below PSI13.
 *
 * Inputs:
 *   n        41 < n < PSI13; is_prime passes it only n >= 2^64
 * Outputs:
 *   1 if n is prime, else 0.
 * Side effects:
 *   None.
 * Failure modes:
 *   n <= 41 is outside its range: the prime bases themselves would be
 *   reported composite.  At or above PSI13 the test is unproven, and a
 *   strong pseudoprime to all 13 bases would be reported prime; main keeps
 *   every number checked below PSI13.
 * Thread safety:
 *   Any thread.
 */
static int is_prime_wide(u128 n)
{
    static const uint32_t base[13] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29,
                                       31, 37, 41 };
    for (int i = 0; i < 13; i++)
        if (mod_small(n, base[i]) == 0)
            return 0;
    uint64_t ninv = neg_inv64(n);
    u128 one = mont_one2(n);
    for (int i = 0; i < 13; i++)
        if (!sprpw(n, ninv, one, base[i]))
            return 0;
    return 1;
}

/*
 * is_prime -- the deterministic test every reported prime passes.
 *
 * exact, below PSI13: is_prime64 (12 bases, 2..37) up to 2^64 - 1, and
 * is_prime_wide (13 bases, 2..41) from 2^64 up.  The chain verifiers
 * certify every member with it and confirm every possible interloper.
 *
 * Inputs:
 *   n        n < PSI13
 * Outputs:
 *   1 if n is prime, else 0.
 * Side effects:
 *   None.
 * Failure modes:
 *   Unproven at or above PSI13 (see is_prime_wide); main lowers --end so
 *   that no number checked reaches it.
 * Thread safety:
 *   Any thread.
 */
static int is_prime(u128 n)
{
    return n <= UINT64_MAX ? is_prime64((uint64_t)n) : is_prime_wide(n);
}

/*
 * screen_member -- drop every candidate whose member at offset off fails
 * the base-2 strong test.
 *
 * Keep the candidates c[0..cnt), offsets from base, whose member
 * base + c + off passes the base-2 strong test, in order; returns the new
 * count.  Pads the last batch by repeating an entry.  wide says some member
 * in the segment reaches 2^64, so the two-word test is needed.
 *
 * Candidates go LANES at a time to sprp2_xN or sprp2w_xN and are compacted
 * in place: the write index never passes the read index, so no unread
 * entry is overwritten.  The padding lanes' verdicts are ignored.
 * cpu_segment calls it once per member, so a candidate drops out at its
 * first failing member.
 *
 * Inputs:
 *   c        candidate offsets from base, each below the segment size
 *   cnt      how many (0 is allowed)
 *   base     the segment's first chain head
 *   off      the member's offset, offs[m] of the shape being screened
 *   wide     nonzero if some member in the segment reaches 2^64; if zero,
 *            every base + c[i] + off must be below 2^64
 * Outputs:
 *   The number kept; c[0..kept) holds them in their original order.
 * Side effects:
 *   Rewrites c.
 * Failure modes:
 *   "Composite" verdicts are proofs, so no true chain is dropped.  wide = 0
 *   with a member at or above 2^64 would wrap the 64-bit sum and test the
 *   wrong number.  Members must be odd and above 2, which they are: heads
 *   are odd and offsets even.
 * Thread safety:
 *   Any thread; touches only c.
 */
static uint32_t screen_member(uint64_t *c, uint32_t cnt, u128 base,
                              uint64_t off, int wide)
{
    uint32_t kept = 0;
    int ok[LANES];
    if (!wide) {
        uint64_t b = (uint64_t)base + off;
        for (uint32_t i = 0; i < cnt; i += LANES) {
            uint64_t nv[LANES];
            for (int l = 0; l < LANES; l++)
                nv[l] = b + c[i + l < cnt ? i + l : cnt - 1];
            sprp2_xN(nv, ok);
            for (int l = 0; l < LANES && i + l < cnt; l++)
                if (ok[l])
                    c[kept++] = c[i + l];
        }
        return kept;
    }
    u128 b = base + off;
    for (uint32_t i = 0; i < cnt; i += LANES) {
        u128 nv[LANES];
        for (int l = 0; l < LANES; l++)
            nv[l] = b + c[i + l < cnt ? i + l : cnt - 1];
        sprp2w_xN(nv, ok);
        for (int l = 0; l < LANES && i + l < cnt; l++)
            if (ok[l])
                c[kept++] = c[i + l];
    }
    return kept;
}

/*
 * probable_prime -- the cheap test of the chain verifiers.
 *
 * cheap screen for n > 37: tiny trial division, then one base-2 strong
 * test.  The trial division is by 3..37 only, as callers pass odd numbers.
 * Both steps reject only composites, so 0 is a proof; 1 means "probably
 * prime", and the verifiers confirm with is_prime wherever it matters.
 *
 * Inputs:
 *   n        odd, 37 < n < PSI13
 * Outputs:
 *   0: composite (certain).  1: no factor up to 37, and a base-2 strong
 *   probable prime.
 * Side effects:
 *   None.
 * Failure modes:
 *   n <= 37 can be misjudged (3..37 themselves report composite); an even
 *   n is outside its contract (2 is not tried, and the strong test needs
 *   odd n).
 * Thread safety:
 *   Any thread.
 */
static int probable_prime(u128 n)
{
    if (n <= UINT64_MAX) {
        uint64_t v = (uint64_t)n;
        for (int i = 1; i < 12; i++)
            if (v % small_primes[i] == 0)
                return 0;
        return sprp2(v);
    }
    for (int i = 1; i < 12; i++)
        if (mod_small(n, small_primes[i]) == 0)
            return 0;
    return sprp2w(n);
}

/* ---------- exact chain verification ---------- */

/*
 * chain_verify_inc -- prove an increasing chain from p and measure its true
 * length.
 *
 * INC: p has passed screening for the first g_k members.  Verify exactly and
 * return the true chain length (extending past g_k), or 0 if p is not a
 * chain head.  Sets *plus if the chain is still alive at the extension cap.
 *
 * The walk uses cheap tests whose composite verdicts are exact (trial
 * division, base-2 strong test); only a number that survives both gets the
 * full deterministic test.  Members are provisionally prime during the walk
 * and certified at the end, truncating at a base-2 pseudoprime if one ever
 * slips through -- so the reported chain is deterministically correct.
 *
 * Step m, for m = 1 .. g_k + EXT_CAP, goes from member m-1 at offset
 * (m-1)m to member m at m(m+1): every odd number strictly between must be
 * composite (a possible interloper is confirmed with is_prime, so this
 * check is exact) and member m must pass probable_prime.  The walk stops
 * at the first failure, so it measures at most g_k + EXT_CAP + 1 members.
 * The certification then counts the leading members that is_prime
 * confirms, p included.  Nothing is checked before p: an increasing chain
 * starts with a gap of 2 and cannot grow at its front.  Called by
 * cpu_segment and the GPU back ends for each screened candidate.
 *
 * Inputs:
 *   p        candidate head, odd, at least g_sieve_lo; everything up to
 *            p + (g_k+EXT_CAP)(g_k+EXT_CAP+1) must be below PSI13, as
 *            main's limit on --end ensures
 *   plus     out: whether the chain was still alive at the cap
 * Outputs:
 *   The chain's true length, at least g_k, or 0.  *plus is cleared when
 *   the certification shortens the chain.
 * Side effects:
 *   None (reads g_k).
 * Failure modes:
 *   Exact below PSI13; at or above it is_prime is unproven.  p <= 37
 *   would break probable_prime's precondition, but the sieve region always
 *   starts far higher.
 * Thread safety:
 *   Any thread; g_k is fixed after setup.
 */
static int chain_verify_inc(u128 p, int *plus)
{
    *plus = 0;
    int len = 1;
    for (int m = 1; m <= g_k + EXT_CAP; m++) {
        u128 prev = p + (uint64_t)(m - 1) * m;
        u128 next = p + (uint64_t)m * (m + 1);
        /* no interloper prime strictly between the members */
        int clean = 1;
        for (u128 x = prev + 2; x < next && clean; x += 2)
            if (probable_prime(x) && is_prime(x))
                clean = 0;
        if (!clean || !probable_prime(next))
            break;
        len++;
        if (m == g_k + EXT_CAP)
            *plus = 1;
    }
    /*
     * Certify.  If a member proves composite, the members before it still
     * form a chain, as the gaps up to it were checked exactly, and that
     * chain ends there: nothing between its last member and the composite
     * one is prime.
     */
    int true_len = 0;
    while (true_len < len &&
           is_prime(p + (uint64_t)true_len * (true_len + 1)))
        true_len++;
    if (true_len < len)
        *plus = 0;
    return true_len >= g_k ? true_len : 0;
}

/*
 * chain_verify_dec -- prove a decreasing pattern from p, then extend it
 * backwards to its whole chain.
 *
 * DEC: p has passed screening as the head of the exact L-prime pattern
 * p, p+2(L-1), ..., p+(L-1)L.  Verify it exactly, then extend backwards: the
 * pattern ends in a gap of 2, so it can only be the tail of a longer
 * decreasing chain.  Returns the chain's true length, or 0 if p fails, and
 * the chain's first prime in *head.  Sets *plus if still alive at the cap.
 * Backward steps can reach small numbers, where only is_prime is exact.
 *
 * Order: the numbers between the pattern's members first (cheap screen,
 * confirmed with is_prime), then every member with is_prime.  Going back
 * from a chain of len primes needs a prime exactly 2*len below its first
 * prime with nothing prime in between; the walk stops when that fails,
 * when the step would go below 3, or at g_k + EXT_CAP + 1 primes.  Called
 * by cpu_segment and the GPU back ends, and by print_first_result to
 * recover a recorded chain's first prime.
 *
 * Inputs:
 *   p        candidate pattern head, odd, at least g_sieve_lo, with
 *            p + (g_k-1)g_k below PSI13
 *   head     out: the chain's first prime (p if it does not extend)
 *   plus     out: whether the backward walk was still alive at the cap
 * Outputs:
 *   The chain's true length, at least g_k, or 0; on 0, *head = p and
 *   *plus = 0.
 * Side effects:
 *   None (reads g_k and g_sh[DEC].offs).
 * Failure modes:
 *   Exact below PSI13.  p <= 37 would break probable_prime's precondition
 *   in the interloper check, but the sieve region always starts far higher.
 * Thread safety:
 *   Any thread; the tables it reads are fixed after setup.
 */
static int chain_verify_dec(u128 p, u128 *head, int *plus)
{
    const uint32_t *o = g_sh[DEC].offs;

    *plus = 0;
    *head = p;
    /* no interloper prime strictly between the pattern's members */
    for (int m = 0; m + 1 < g_k; m++)
        for (u128 x = p + o[m] + 2; x < p + o[m + 1]; x += 2)
            if (probable_prime(x) && is_prime(x))
                return 0;
    for (int m = 0; m < g_k; m++)
        if (!is_prime(p + o[m]))
            return 0;

    /*
     * Extend backwards: a chain of len primes opens with a gap of
     * 2(len-1), so the prime before it must be 2*len below its head.
     * That predecessor is odd (h is odd, the gap even), so it is at least
     * 3 if it is prime at all.
     */
    u128 h = p;
    int len = g_k;
    while (len < g_k + EXT_CAP + 1) {
        uint64_t gap = 2 * (uint64_t)len;
        if (h < gap + 3)
            break;
        u128 prev = h - gap;
        int ok = is_prime(prev);
        for (u128 x = prev + 2; ok && x < h; x += 2)
            ok = !is_prime(x);
        if (!ok)
            break;
        h = prev;
        len++;
    }
    *plus = len == g_k + EXT_CAP + 1;
    *head = h;
    return len;
}

/* ---------- shared reporting ---------- */

/*
 * A hit prints as its whole chain, from its first prime p.  Its key is the
 * head of the L-prime pattern that was searched for: p itself for INC, but
 * a DEC pattern ends its chain, so a longer DEC chain starts before its key.
 * --first ranks by key, the head A016045 and A263049 record.
 *
 *   p      the chain's first prime; the printed chain starts here
 *   key    the head of the L-prime pattern (p for INC, at least p for DEC);
 *          it lies in the segment that found the hit (below g_sieve_lo
 *          for the direct strip, which belongs to segment 0)
 *   len    the chain's true length in primes, at least g_k
 *   plus   1 if the chain was still alive at the extension cap, so it may
 *          be longer than len (printed as a trailing "+")
 *   dir    INC or DEC
 */
struct hit { u128 p, key; int len, plus, dir; };

/*
 * hit_cmp -- qsort order for a segment's hits: by first prime, then INC
 * before DEC.
 *
 * Inputs:
 *   a, b     pointers to struct hit
 * Outputs:
 *   Negative, 0 or positive as a sorts before, with or after b.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Any thread.
 */
static int hit_cmp(const void *a, const void *b)
{
    const struct hit *x = a, *y = b;
    if (x->p != y->p)
        return x->p < y->p ? -1 : 1;
    return x->dir - y->dir;
}

/*
 * add_hit -- append a hit to a growable per-thread array.
 *
 * The capacity starts at 64 and doubles.  Each worker keeps one array for
 * its whole life and empties it per segment by resetting *nh.  Used by
 * cpu_segment, direct_scan and the GPU back ends.
 *
 * Inputs:
 *   hits     the array (NULL with *ch = 0 at first)
 *   nh, ch   its count and capacity
 *   h        the hit
 * Outputs:
 *   *hits, *nh and *ch updated.
 * Side effects:
 *   May realloc *hits.
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.
 * Thread safety:
 *   Each thread uses its own array.
 */
static void add_hit(struct hit **hits, size_t *nh, size_t *ch, struct hit h)
{
    if (*nh == *ch) {
        *ch = *ch ? *ch * 2 : 64;
        *hits = realloc(*hits, *ch * sizeof **hits);
        if (!*hits)
            die_oom("the hit list");
    }
    (*hits)[(*nh)++] = h;
}

/*
 * member_off -- offset of member m in a chain of len primes of shape d.
 *
 * Offsets count from the chain's own first prime: INC m(m+1) whatever
 * len, DEC m(2len-1-m), so a DEC chain extended backwards is described by
 * its own head and length.  Used to print whole chains.
 *
 * Inputs:
 *   d        INC or DEC
 *   len      the chain's length in primes
 *   m        the member, 0 <= m < len
 * Outputs:
 *   The offset.
 * Side effects:
 *   None.
 * Failure modes:
 *   None for 0 <= m < len.
 * Thread safety:
 *   Any thread.
 */
static uint64_t member_off(int d, int len, int m)
{
    return d == INC ? (uint64_t)m * (m + 1)
                    : (uint64_t)m * (uint64_t)(2 * len - 1 - m);
}

/*
 * fprint_hit -- print one chain as "LEN: p1 p2 ... [+]".
 *
 * Lines carry a shape tag whenever DEC is searched; INC-only output is
 * unchanged.  The tag is "inc " or "dec " before the length, the length is
 * right-aligned in two columns, and every member follows from h->p; a
 * trailing " +" marks a chain still alive at the extension cap.
 *
 * Inputs:
 *   f        stdout for results, g_log for the --first answer's copy
 *   h        the hit
 * Outputs:
 *   None.
 * Side effects:
 *   Writes one line to f, not flushed.
 * Failure modes:
 *   Write errors are ignored.
 * Thread safety:
 *   Takes no lock: callers hold g_out (flush_hits, print_first_result's
 *   log copy) or run when no worker is left.
 */
static void fprint_hit(FILE *f, const struct hit *h)
{
    char s[40];
    if (g_sh[DEC].on)
        fprintf(f, "%s ", g_sh[h->dir].tag);
    fprintf(f, "%2d: %s", h->len, u128_str(s, h->p));
    for (int m = 1; m < h->len; m++)
        fprintf(f, " %s", u128_str(s, h->p + member_off(h->dir, h->len, m)));
    if (h->plus)
        fputs(" +", f);
    fputc('\n', f);
}

/*
 * print_hit -- fprint_hit to stdout.
 *
 * Inputs:
 *   h        the hit
 * Outputs:
 *   None.
 * Side effects:
 *   One line on stdout.
 * Failure modes:
 *   Write errors are ignored.
 * Thread safety:
 *   As fprint_hit: hold g_out while workers run.
 */
static void print_hit(const struct hit *h)
{
    fprint_hit(stdout, h);
}

/*
 * flush_hits -- sort a segment's hits, then print and count them.
 *
 * Counting mode only (segment_done).  A segment's chains print together,
 * in ascending order, under g_out so lines from different threads never
 * mix; segments print as they finish, not in segment order.  Each hit is
 * counted in hist[dir][len - g_k], every length from g_k + NBUCKET - 1 up
 * in the last bucket.
 *
 * Inputs:
 *   hits     the segment's hits, sorted in place
 *   n        how many; 0 does nothing
 *   hist     the segment's histogram, hist[2][NBUCKET], added to
 * Outputs:
 *   hist.
 * Side effects:
 *   Writes to stdout, unflushed (write_checkpoint flushes it).
 * Failure modes:
 *   Write errors are ignored.
 * Thread safety:
 *   Any worker; takes g_out.
 */
static void flush_hits(struct hit *hits, size_t n, uint64_t (*hist)[NBUCKET])
{
    if (!n)
        return;
    qsort(hits, n, sizeof *hits, hit_cmp);
    pthread_mutex_lock(&g_out);
    for (size_t i = 0; i < n; i++) {
        print_hit(&hits[i]);
        int b = hits[i].len - g_k;
        hist[hits[i].dir][b > NBUCKET - 1 ? NBUCKET - 1 : b]++;
    }
    pthread_mutex_unlock(&g_out);
}

/*
 * seg_complete -- mark segment seg finished and advance the frontier.
 *
 * The segment and its histogram join the pending list.  Then, as long as a
 * pending segment is the frontier, its counts go into the shapes' totals
 * and the frontier moves past it.  So g_frontier is always the number of
 * leading segments finished, and found and hist count exactly those
 * segments, whatever order the segments finish in; that is what a
 * checkpoint records.  The pending list holds the segments that finished
 * while a lower one was still unfinished.
 *
 * Inputs:
 *   seg      the finished segment; each segment must be completed at most
 *            once
 *   hist     its histogram, all zero under --first
 * Outputs:
 *   None.
 * Side effects:
 *   Under g_lock: grows g_pend (doubling, from 32) and updates g_npend,
 *   g_frontier and the shapes' found and hist.
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.  A segment
 *   that is never completed holds the frontier below it, as one cut short
 *   by a stop does on purpose; one completed twice would stay pending
 *   forever.
 * Thread safety:
 *   Any worker; takes g_lock, and g_out inside it only for the
 *   out-of-memory message.
 */
static void seg_complete(uint64_t seg, uint64_t (*hist)[NBUCKET])
{
    pthread_mutex_lock(&g_lock);
    if (g_npend == g_cpend) {
        size_t c = g_cpend ? g_cpend * 2 : 32;
        struct pend *p = realloc(g_pend, c * sizeof *p);
        if (!p)
            die_oom("tracking segments");
        g_pend = p;
        g_cpend = c;
    }
    g_pend[g_npend].seg = seg;
    memcpy(g_pend[g_npend].hist, hist, sizeof g_pend[g_npend].hist);
    g_npend++;

    /*
     * Fold in the pending segment that is the frontier, if any, and look
     * again: each pass removes one entry (the last takes its place).
     */
    for (int moved = 1; moved; ) {
        moved = 0;
        for (size_t i = 0; i < g_npend; i++) {
            if (g_pend[i].seg != g_frontier)
                continue;
            for (int d = 0; d < 2; d++)
                for (int b = 0; b < NBUCKET; b++) {
                    g_sh[d].hist[b] += g_pend[i].hist[d][b];
                    g_sh[d].found += g_pend[i].hist[d][b];
                }
            g_pend[i] = g_pend[--g_npend];
            g_frontier++;
            moved = 1;
            break;
        }
    }
    pthread_mutex_unlock(&g_lock);
}

/*
 * record_candidate -- --first: offer a finished segment's best hit as
 * shape d's candidate.
 *
 * key is the pattern head; segments partition keys, so lower seg wins: the
 * hit replaces the current candidate only if its segment is lower, and
 * best_seg is then published with a release store, so the workers loading
 * it (claim_segments, cpu_segment) stop work above it.  A new candidate is
 * announced on stderr and in the log, with "; finishing earlier segments"
 * while segments below it are unfinished.  segment_done calls this before
 * seg_complete, which write_checkpoint's guarantee depends on.
 *
 * Inputs:
 *   d        INC or DEC
 *   seg      the finished segment
 *   key      its smallest key for this shape
 *   len      that chain's true length (for DEC, with any backward
 *            extension)
 *   plus     1 if that chain reached the extension cap
 * Outputs:
 *   None.
 * Side effects:
 *   Under g_lock: g_sh[d].best_p, best_len, best_plus and best_seg.  Then
 *   a note() on stderr and in the log.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Any worker; takes g_lock, then g_out once g_lock is released.  So two
 *   improvements close together may be announced in either order, though
 *   the recorded candidate is always the lowest.
 */
static void record_candidate(int d, uint64_t seg, u128 key, int len,
                             int plus)
{
    struct shape *S = &g_sh[d];
    uint64_t frontier;
    int better;

    pthread_mutex_lock(&g_lock);
    better = seg < S->best_seg;
    frontier = g_frontier;
    if (better) {
        S->best_p = key;
        S->best_len = len;
        S->best_plus = plus;
        __atomic_store_n(&S->best_seg, seg, __ATOMIC_RELEASE);
    }
    pthread_mutex_unlock(&g_lock);

    if (better)
        note("%s%scandidate: %s (length %d, segment %" PRIu64 ")%s\n",
             g_sh[DEC].on ? S->tag : "", g_sh[DEC].on ? " " : "",
             U128S(key), len, seg,
             seg > frontier ? "; finishing earlier segments" : "");
}

/* ---------- direct scan for the strip below the sieve region ---------- */

/*
 * direct_scan -- search the strip below the sieve region by walking the
 * actual list of primes.
 *
 * Search [lo, hi] for chain heads by brute-force sieve; used for the small
 * region where a chain member could coincide with a sieve prime.  hi stays
 * below g_sieve_lo, which is at most depth + one wheel turn, so this sieve
 * is tiny.  Consecutiveness is exact: we walk the real prime list.  (In a
 * fresh run this build sets g_sieve_lo to depth + 512 whenever there is a
 * strip; see main.)
 *
 * A sieve of Eratosthenes runs to hi + slack, where the slack,
 * 2(L-1)L + (L+EXT_CAP+2)^2 + 4096, exceeds both a DEC pattern's span
 * (L-1)L and the INC walk's (L+EXT_CAP)(L+EXT_CAP+1), so no walk from a
 * head up to hi runs off the list.  For each prime p in [lo, hi], INC
 * follows the consecutive primes while the gaps are 2, 4, 6, ..., up to
 * L + EXT_CAP + 1 primes; DEC checks that the next L-1 gaps are 2(L-1),
 * ..., 4, 2, then walks back while the earlier gaps are 2L, 2(L+1), ...,
 * again up to L + EXT_CAP + 1 primes.  The hits take the same form as the
 * sieve's: the same keys, first primes, lengths and "+" flags.
 *
 * Inputs:
 *   lo, hi   heads to search, 3 <= lo <= hi; segment_strip passes
 *            [g_lo, min(g_hi, g_sieve_lo - 1)]
 *   need     need[d] nonzero for each shape to search
 *   hits, nh, ch  the caller's hit array (see add_hit)
 * Outputs:
 *   Hits appended for every qualifying head in [lo, hi].
 * Side effects:
 *   Allocates and frees about hi + slack bytes of sieve and the list of
 *   primes below that.
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.  The memory grows with hi,
 *   which is small: at most --depth + 511 in a fresh run, about 1.3e8 at
 *   the largest --depth.
 * Thread safety:
 *   Runs for segment 0 only, in whichever thread claims it; touches only
 *   its own memory and the caller's hit array.
 */
static void direct_scan(uint64_t lo, uint64_t hi, const int *need,
                        struct hit **hits, size_t *nh, size_t *ch)
{
    uint64_t slack = 2ULL * (uint64_t)(g_k - 1) * g_k +
                     (uint64_t)(g_k + EXT_CAP + 2) * (g_k + EXT_CAP + 2) + 4096;
    size_t end = (size_t)(hi + slack);
    unsigned char *comp = calloc(end + 1, 1);
    uint64_t *pr = NULL;
    size_t np = 0, cp = 0;
    if (!comp)
        die_oom("the direct scan");
    for (size_t i = 2; i * i <= end; i++)
        if (!comp[i])
            for (size_t j = i * i; j <= end; j += i)
                comp[j] = 1;
    for (size_t i = 2; i <= end; i++) {
        if (comp[i])
            continue;
        if (np == cp) {
            cp = cp ? cp * 2 : 4096;
            pr = realloc(pr, cp * sizeof *pr);
            if (!pr)
                die_oom("the direct scan");
        }
        pr[np++] = i;
    }
    for (size_t i = 0; i < np && pr[i] <= hi; i++) {
        uint64_t p = pr[i];
        if (p < lo)
            continue;
        if (need[INC]) {
            /* the (j-i)-th gap from p must be 2(j-i) */
            int len = 1, plus = 0;
            for (size_t j = i + 1; j < np; j++) {
                if (pr[j] - pr[j - 1] != (uint64_t)(2 * (int)(j - i)))
                    break;
                len++;
                if (len == g_k + EXT_CAP + 1) {
                    plus = 1;
                    break;
                }
            }
            if (len >= g_k)
                add_hit(hits, nh, ch, (struct hit){ p, p, len, plus, INC });
        }
        if (need[DEC]) {
            /* the exact pattern from p, then back while the gaps keep
               growing by two */
            int ok = i + (size_t)g_k - 1 < np;
            for (int j = 1; ok && j < g_k; j++)
                ok = pr[i + j] - pr[i + j - 1] == 2 * (uint64_t)(g_k - j);
            if (ok) {
                size_t h = i;
                int len = g_k;
                while (h > 0 && len < g_k + EXT_CAP + 1 &&
                       pr[h] - pr[h - 1] == 2 * (uint64_t)len) {
                    h--;
                    len++;
                }
                add_hit(hits, nh, ch, (struct hit){ pr[h], p, len,
                        len == g_k + EXT_CAP + 1, DEC });
            }
        }
    }
    free(pr);
    free(comp);
}

/*
 * class_bitmap -- sieve one wheel class of one segment into a bitmap.
 *
 * Build the candidate bitmap of one class of shape d: bit k set iff
 * candidate p = base + s0 + k*W survives the sieve.  bq[i] = base mod g_q[i];
 * psrc/psh are per-thread scratch of g_ngroups entries.
 *
 * Two stages.  The pre-sieve reads every pattern group's pattern from this
 * class's rotation R and ANDs them a word at a time, which sieves every
 * member by every prime up to --presieve.  The strike stage then clears,
 * bit by bit, the candidates whose first J members have a factor between
 * --presieve and --depth (no such primes at the defaults).  Either way a
 * cleared bit is a proof that a member is composite, since every member
 * exceeds every sieve prime (base >= g_sieve_lo > --depth).  Called by
 * cpu_segment for each class.
 *
 * Inputs:
 *   d        the shape, which must be on (its patterns and strike table
 *            exist)
 *   bits     output, KBLOCKS bits (KBLOCKS/64 words)
 *   bq       bq[i] = base mod g_q[i] for every sieve prime, i < g_nq
 *   s0       the offset of the class's first candidate from base,
 *            0 <= s0 < W
 *   psrc     scratch, g_ngroups pattern pointers
 *   psh      scratch, g_ngroups bit shifts
 * Outputs:
 *   bits.
 * Side effects:
 *   Writes bits, psrc and psh; reads the shared tables (g_groups, g_q,
 *   g_qinv, g_crt, g_sh[d].dtab).
 * Failure modes:
 *   None for valid inputs: since R < P, every pattern read stays inside
 *   the P + KBLOCKS + 128 bits presieve_init allocated.
 * Thread safety:
 *   Any worker, with its own bits, psrc and psh; the tables are read-only
 *   after setup.
 */
static void class_bitmap(int d, uint64_t *bits, const uint64_t *bq,
                         uint64_t s0, const uint64_t **psrc, unsigned *psh)
{
    const uint32_t K = KBLOCKS, nq = g_nq;
    const int J = g_J;

        /*
         * Pre-sieve.  Bit k of this class corresponds to pattern bit
         * k + R, where R = CRT of r_q = W^-1 (base+s0) mod q; see
         * presieve_init for the derivation.
         */
        for (uint32_t gi = 0; gi < g_ngroups; gi++) {
            const struct psgroup *G = &g_groups[gi];
            uint64_t R = 0;
            /*
             * t = (base+s0) mod q, so g_qinv[i] * t mod q is r_q.  Each
             * term is below q * P <= 2^16 * 2^24 and a group has only a
             * handful of primes, so the sum cannot overflow before the
             * reduction mod P.
             */
            for (uint32_t i = G->first; i < G->first + G->n; i++) {
                uint32_t q = g_q[i];
                uint64_t t = bq[i] + s0 % q;
                if (t >= q)
                    t -= q;
                R += (uint64_t)g_qinv[i] * t % q * g_crt[i];
            }
            R %= G->P;
            psrc[gi] = G->pat[d] + (R >> 6);
            psh[gi] = (unsigned)(R & 63);
        }
        /*
         * AND every pattern into an 8-word accumulator that stays in
         * registers, so the bitmap is written once rather than
         * read-modified-written once per pattern.
         * (x << 1) << (63 - sh) is x << (64 - sh), and 0 at sh = 0.
         */
        for (uint32_t w = 0; w < K / 64; w += 8) {
            uint64_t acc[8];
            for (int j = 0; j < 8; j++)
                acc[j] = ~0ULL;
            for (uint32_t gi = 0; gi < g_ngroups; gi++) {
                const uint64_t *src = psrc[gi] + w;
                unsigned sh = psh[gi];
                for (int j = 0; j < 8; j++)
                    acc[j] &= (src[j] >> sh) |
                              ((src[j + 1] << 1) << (63 - sh));
            }
            for (int j = 0; j < 8; j++)
                bits[w + j] = acc[j];
        }

        /*
         * Strike stage: the sieve primes above --presieve, against the
         * first J members only.  At k = c0 the candidate p itself is a
         * multiple of q; member oi is one at k = c0 - dtab[oi] mod q, and
         * again every q-th bit after it.
         */
        for (uint32_t i = g_nps; i < nq; i++) {
            uint32_t q = g_q[i];
            uint64_t t = bq[i] + s0 % q;
            if (t >= q)
                t -= q;
            /* k0 for offset 0: qinv * (q - t) mod q */
            uint32_t c0 = (uint32_t)
                (((uint64_t)g_qinv[i] * (t ? q - t : 0)) % q);
            const uint32_t *dt = &g_sh[d].dtab[(size_t)i * J];
            for (int oi = 0; oi < J; oi++) {
                uint32_t k0 = c0 >= dt[oi] ? c0 - dt[oi]
                                           : c0 + q - dt[oi];
                for (uint32_t k = k0; k < K; k += q)
                    bits[k >> 6] &= ~(1ULL << (k & 63));
            }
        }
}

/* ---------- the sieve worker ---------- */

/*
 * claim_segments -- take the next segment, or run of segments, from the
 * shared queue.
 *
 * Claim the next segment and decide which shapes it needs.  --first: a shape
 * only needs the segments below its best candidate.  Within one run, once no
 * shape needs this claim none needs any later one either, since segments go
 * out in ascending order; after a resume that leaves exactly the unfinished
 * segments below the recorded hits.  Returns 0 when there is no more work.
 * The GPU claims up to max consecutive segments at a time (*n of them), which
 * share the first one's need[].
 *
 * The queue is the counter g_next_seg, advanced by one atomic fetch-add, so
 * claiming never blocks.  A claim that no shape needs still uses up its
 * segments, which are never completed; nothing after them is needed
 * either, and the frontier can still reach every candidate's segment,
 * which is all --first needs.  Callers stop claiming at the first 0.
 *
 * Inputs:
 *   seg      out: the first segment claimed
 *   n        out: how many, min(max, g_nseg - *seg)
 *   max      how many are wanted, >= 1: 1 for a CPU worker, a unit for
 *            the GPU
 *   need     out: need[d] = 1 if shape d must search them
 * Outputs:
 *   1 with *seg, *n and need[] set.  0 when a stop was requested (nothing
 *   is claimed), when the claim falls past the last segment, or when no
 *   shape needs it (need[], *seg and *n are still set then).
 * Side effects:
 *   Advances g_next_seg by max, unless stopping.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Called by all workers at once; lock-free (an atomic counter and
 *   acquire loads of best_seg).
 */
static int claim_segments(uint64_t *seg, uint64_t *n, uint64_t max,
                          int need[2])
{
    if (g_stop)
        return 0;
    uint64_t s = __atomic_fetch_add(&g_next_seg, max, __ATOMIC_RELAXED);
    if (s >= g_nseg)
        return 0;
    int any = 0;
    for (int d = 0; d < 2; d++) {
        need[d] = g_sh[d].on &&
                  (!g_first ||
                   s < __atomic_load_n(&g_sh[d].best_seg, __ATOMIC_ACQUIRE));
        any |= need[d];
    }
    *seg = s;
    *n = g_nseg - s < max ? g_nseg - s : max;
    return any;
}

/*
 * claim_segment -- claim_segments for one segment, as the CPU workers
 * claim.
 *
 * Inputs:
 *   seg      out: the segment
 *   need     out: the shapes it needs
 * Outputs:
 *   As claim_segments: 1 with a segment to search, else 0.
 * Side effects:
 *   Advances g_next_seg.
 * Failure modes:
 *   None.
 * Thread safety:
 *   As claim_segments.
 */
static int claim_segment(uint64_t *seg, int need[2])
{
    uint64_t n;
    return claim_segments(seg, &n, 1, need);
}

/*
 * per-thread scratch for searching segments on the CPU (cpu_segment),
 * allocated once per thread by scratch_init.  The GPU feeder keeps one
 * too, for segments the GPU gives up on.
 *   bits   one class's candidate bitmap, KBLOCKS bits
 *   bq     the segment's base mod each sieve prime, g_nq entries
 *   cand   one class's candidates, as offsets from base: up to KBLOCKS
 *   psrc   class_bitmap's pattern pointers, one per group (plus one)
 *   psh    class_bitmap's bit shifts, one per group (plus one)
 */
struct scratch {
    uint64_t *bits, *bq, *cand;
    const uint64_t **psrc;
    unsigned *psh;
};

/*
 * scratch_init -- allocate a thread's scratch.
 *
 * About 1 MB at the defaults, mostly the candidate list; bq grows with the
 * number of sieve primes.  psrc and psh get g_ngroups + 1 entries, which
 * also keeps their size nonzero when there are no pattern groups.
 *
 * Inputs:
 *   x        the scratch to fill
 * Outputs:
 *   0 on success, -1 if any allocation failed.
 * Side effects:
 *   Allocates memory.  After a failure some fields may still hold
 *   allocations, so scratch_free must be called either way.
 * Failure modes:
 *   -1 when out of memory: worker() and the GPU feeders then end the
 *   program through die_oom.
 * Thread safety:
 *   Any thread; g_nq and g_ngroups are fixed after setup.
 */
static int scratch_init(struct scratch *x)
{
    x->bits = malloc(KBLOCKS / 8);
    x->bq = malloc((size_t)g_nq * sizeof *x->bq);
    x->psrc = malloc((g_ngroups + 1) * sizeof *x->psrc);
    x->psh = malloc((g_ngroups + 1) * sizeof *x->psh);
    x->cand = malloc((size_t)KBLOCKS * sizeof *x->cand);
    return x->bits && x->bq && x->psrc && x->psh && x->cand ? 0 : -1;
}

/*
 * scratch_free -- free what scratch_init allocated.
 *
 * Inputs:
 *   x        a scratch passed to scratch_init, successfully or not
 * Outputs:
 *   None.
 * Side effects:
 *   Frees the buffers (the pointers are left dangling).
 * Failure modes:
 *   None.
 * Thread safety:
 *   The owning thread.
 */
static void scratch_free(struct scratch *x)
{
    free(x->bits);
    free(x->bq);
    free(x->psrc);
    free(x->psh);
    free(x->cand);
}

/*
 * segment_strip -- search the direct strip, if s is segment 0.
 *
 * segment 0 owns the direct strip below the sieve region, which is then
 * tiny: g_sieve_lo is depth + 512.  The strip is the heads from g_lo to
 * g_sieve_lo - 1 (or g_hi), and exists only when --start is below
 * g_sieve_lo.  Its hits join segment 0's, so they are printed, counted
 * and ranked under --first with that segment.  Called for every segment by
 * cpu_segment and by the GPU back ends, which search the rest on the GPU.
 *
 * Inputs:
 *   s        the segment
 *   need     the shapes to search
 *   hits, nh, ch  the caller's hit array
 * Outputs:
 *   Hits appended, for segment 0 only.
 * Side effects:
 *   As direct_scan.
 * Failure modes:
 *   As direct_scan.
 * Thread safety:
 *   Any worker.
 */
static void segment_strip(uint64_t s, const int *need, struct hit **hits,
                          size_t *nh, size_t *ch)
{
    if (s == 0 && g_lo < g_sieve_lo) {
        u128 dhi = g_hi < g_sieve_lo - 1 ? g_hi : g_sieve_lo - 1;
        direct_scan((uint64_t)g_lo, (uint64_t)dhi, need, hits, nh, ch);
    }
}

/*
 * cpu_segment -- search one segment on the CPU, collecting its hits.
 *
 * Search segment s on the CPU for the shapes in need[], appending its hits.
 * Only a stop mid-segment leaves it unfinished, and then this returns 0.  A
 * shape dropped because a lower --first hit appeared is cleared from need[]:
 * it no longer needs this segment, so the segment is complete once the
 * shapes that do need it are.
 *
 * Per shape and class: class_bitmap sieves the class, the set bits become
 * candidate offsets (heads past g_hi are dropped), screen_member screens
 * them member by member, and chain_verify_inc or chain_verify_dec proves
 * the survivors.  The segment's keys run from base = g_sieve_lo +
 * s * g_segsize for g_segsize integers; segment 0 also searches the strip
 * below.  g_stop, and under --first the shape's best_seg, are checked
 * before every class, so a stop or a lower hit takes effect within one
 * class.  Called by worker() for each segment it claims, and by the GPU
 * back ends for units the GPU could not finish.
 *
 * Inputs:
 *   x        this thread's scratch, from scratch_init
 *   s        the segment, below g_nseg
 *   need     the shapes to search; may be cleared, as above
 *   hits, nh, ch  the caller's hit array, appended to
 * Outputs:
 *   1 if the segment is complete for the shapes still in need[]; 0 if a
 *   stop cut it short, and its partial hits must then be discarded.
 * Side effects:
 *   Writes x's buffers; appends hits.
 * Failure modes:
 *   Out of memory in add_hit or direct_scan: die_oom.
 * Thread safety:
 *   Any worker, with its own scratch and hit array; reads g_stop and
 *   best_seg without a lock.
 */
static int cpu_segment(struct scratch *x, uint64_t s, int need[2],
                       struct hit **hits, size_t *nh, size_t *ch)
{
    const uint32_t K = KBLOCKS, nq = g_nq;
    const uint64_t W = g_W;
    const int J = g_J;
    uint64_t *bits = x->bits, *bq = x->bq, *cand = x->cand;

    segment_strip(s, need, hits, nh, ch);

    /*
     * Candidates are offsets from base.  A segment whose members all
     * stay below 2^64 is screened in one word, as before; the rest in
     * two.
     *
     * lim is the largest offset whose head is still at most g_hi (only
     * the last segment is cut short; the clamp just makes the cast safe).
     * Every member is below base + g_segsize + (L-1)L, (L-1)L being the
     * largest member offset of either shape, which is what wide tests.
     * base can exceed g_hi only when the whole range lies in the strip
     * (g_nseg is then 1); then only the strip is searched.
     */
    u128 base = g_sieve_lo + (u128)s * g_segsize;
    uint64_t bmodW = mod_small(base, (uint32_t)W);
    u128 room = base <= g_hi ? g_hi - base : 0;
    uint64_t lim = room > UINT64_MAX ? UINT64_MAX : (uint64_t)room;
    int wide = base + g_segsize + (uint64_t)(g_k - 1) * g_k > UINT64_MAX;
    /* base's residues, shared by every class and both shapes */
    if (base <= g_hi)
        for (uint32_t i = 0; i < nq; i++)
            bq[i] = mod_small(base, g_q[i]);

    for (int d = 0; d < 2 && base <= g_hi; d++) {
        const struct shape *S = &g_sh[d];
        if (!need[d])
            continue;
        for (uint32_t j = 0; j < S->A; j++) {
            if (g_stop)
                return 0;
            /* a lower hit for this shape turned up: this segment can't win */
            if (g_first &&
                __atomic_load_n(&S->best_seg, __ATOMIC_ACQUIRE) < s) {
                need[d] = 0;
                break;
            }
            /*
             * candidates p = base + s0 + k*W, k = 0..K-1; s0 = (res[j] -
             * base) mod W is the first one's offset
             */
            uint64_t s0 = S->res[j] >= bmodW
                        ? S->res[j] - bmodW
                        : S->res[j] + W - bmodW;
            class_bitmap(d, bits, bq, s0, x->psrc, x->psh);

            uint32_t nc = 0;
            for (uint32_t w = 0; w < K / 64; w++) {
                uint64_t word = bits[w];
                while (word) {
                    uint32_t k = w * 64 + (uint32_t)__builtin_ctzll(word);
                    word &= word - 1;
                    uint64_t off = s0 + (uint64_t)k * W;
                    if (off <= lim)
                        cand[nc++] = off;
                }
            }
            /*
             * Screen one member at a time across the whole class, four
             * tests (LANES) interleaved.  Members are all rough past the
             * pre-sieve limit, so trial division would be wasted;
             * members not struck beyond it (J..L-1) go first.
             */
            for (int m = J; m < g_k && nc; m++)
                nc = screen_member(cand, nc, base, S->offs[m], wide);
            for (int m = 0; m < J && nc; m++)
                nc = screen_member(cand, nc, base, S->offs[m], wide);
            for (uint32_t ci = 0; ci < nc; ci++) {
                u128 p = base + cand[ci], head = p;
                int plus, len = d == INC
                    ? chain_verify_inc(p, &plus)
                    : chain_verify_dec(p, &head, &plus);
                if (len)
                    add_hit(hits, nh, ch, (struct hit){ head, p, len, plus, d });
            }
        }
    }
    return 1;
}

/*
 * segment_done -- a finished segment: report its hits, or under --first
 * each shape's best candidate, and advance the frontier.
 *
 * Counting mode prints and counts every hit (flush_hits).  Under --first
 * nothing is printed: for each shape that still needed the segment, the
 * hit with the smallest key goes to record_candidate.  It is recorded
 * before seg_complete, so the frontier never passes a segment whose hit is
 * not yet recorded; write_checkpoint relies on that.  Called once per
 * completed segment, by worker() and the GPU back ends.
 *
 * Inputs:
 *   s        the finished segment
 *   need     the shapes that searched it to the end; hits of a shape
 *            dropped mid-segment are ignored
 *   hits     its hits (sorted in place in counting mode)
 *   nh       how many
 * Outputs:
 *   None.
 * Side effects:
 *   stdout in counting mode, else the --first candidates and their notes;
 *   then the frontier and totals (seg_complete).
 * Failure modes:
 *   As seg_complete.
 * Thread safety:
 *   Any worker; takes g_out and g_lock in turn (nested only in
 *   seg_complete's out-of-memory path).
 */
static void segment_done(uint64_t s, const int *need, struct hit *hits,
                         size_t nh)
{
    uint64_t hist[2][NBUCKET] = { { 0 } };
    if (g_first) {
        for (int d = 0; d < 2; d++) {
            const struct hit *best = NULL;
            for (size_t i = 0; need[d] && i < nh; i++)
                if (hits[i].dir == d && (!best || hits[i].key < best->key))
                    best = &hits[i];
            if (best)
                record_candidate(d, s, best->key, best->len, best->plus);
        }
    } else {
        flush_hits(hits, nh, hist);
    }
    seg_complete(s, hist);
}

/*
 * worker -- a CPU worker thread: claim segments one at a time, search them
 * and complete them, until the queue runs dry or a stop is requested.
 *
 * A segment cut short by a stop is not completed, and the next claim then
 * returns 0.  The hit array is reused from segment to segment.
 *
 * Inputs:
 *   arg      unused
 * Outputs:
 *   NULL.
 * Side effects:
 *   Searches and completes segments (output, frontier, --first
 *   candidates); allocates and frees its scratch; decrements g_active on
 *   the way out, which tells monitor() when every worker is done.
 * Failure modes:
 *   If scratch_init fails, or memory runs out later, die_oom ends the
 *   program with a message.
 * Thread safety:
 *   main runs --threads of these at once, beside the GPU feeder under
 *   --gpu; they start with SIGINT and SIGTERM blocked.
 */
static void *worker(void *arg)
{
    (void)arg;
    struct scratch x;
    struct hit *hits = NULL;
    size_t nh, ch = 0;
    uint64_t s;
    int need[2];

    if (scratch_init(&x))
        die_oom("a worker's scratch");
    while (claim_segment(&s, need)) {
        nh = 0;
        if (cpu_segment(&x, s, need, &hits, &nh, &ch))
            segment_done(s, need, hits, nh);
    }
    free(hits);
    scratch_free(&x);
    __atomic_sub_fetch(&g_active, 1, __ATOMIC_RELEASE);
    return NULL;
}

/* ---------- wheel and sieve-prime setup ---------- */

/*
 * wheel_init -- fill in the member offsets, choose the wheel and list each
 * shape's admissible residues.
 *
 * Offsets: INC m(m+1) and DEC m(2L-1-m), for both shapes whether searched
 * or not (INC's size the wheel even when only DEC is searched).
 * J = min(L, 6).  The wheel grows
 * over the primes 2, 3, 5, ..., 19 while its modulus stays at most W_CAP
 * and its class count at most A_CAP; 23 is in the list only to end it, as
 * it would pass W_CAP.  A wheel prime q leaves q - v residues for the
 * head, v being the number of distinct offsets mod q, since p must avoid
 * -o mod q for every offset o.  The result is W = 9699690 = 19# (the
 * primes 2 through 19) for L >= 7, with 12,960 classes from L = 10 up,
 * and W = 510510 = 17# for L <= 6, where 19 would pass A_CAP.  Each
 * searched shape's residues are then found by marking, for every wheel
 * prime q and every offset o, the residues -o mod q as bad in a W-byte
 * table, and keeping the rest.
 *
 * Inputs:
 *   None; g_k and g_sh[d].on must be set.
 * Outputs:
 *   None.
 * Side effects:
 *   Sets both shapes' offs, g_J and g_W, and for each shape that is on,
 *   res (allocated, ascending) and A.  Allocates and frees a W-byte table
 *   (9.7 MB for W = 19#).
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.
 * Thread safety:
 *   Setup only, before any worker starts.
 */
static void wheel_init(void)
{
    for (int m = 0; m < g_k; m++) {
        g_sh[INC].offs[m] = (uint32_t)m * (m + 1);
        g_sh[DEC].offs[m] = (uint32_t)m * (uint32_t)(2 * g_k - 1 - m);
    }
    g_J = g_k < 6 ? g_k : 6;

    /*
     * Sized from INC.  DEC is INC's mirror image, so it has the same class
     * count at every wheel prime and the same wheel suits it; the segment
     * grid is therefore identical in every mode.
     */
    const uint32_t *offs = g_sh[INC].offs;
    static const uint32_t wp[] = { 2, 3, 5, 7, 11, 13, 17, 19, 23 };
    uint64_t W = 1;
    uint64_t A = 1;
    for (size_t i = 0; i < sizeof wp / sizeof *wp; i++) {
        uint32_t q = wp[i];
        char seen[23] = { 0 };
        uint32_t v = 0;
        for (int m = 0; m < g_k; m++) {
            uint32_t r = offs[m] % q;
            if (!seen[r]) {
                seen[r] = 1;
                v++;
            }
        }
        if (v >= q)                   /* pattern inadmissible mod q: cannot */
            v = q - 1;                /* happen for m(m+1), but stay safe   */
        if (W * q > W_CAP || A * (q - v) > A_CAP)
            break;
        W *= q;
        A *= q - v;
    }
    g_W = W;

    unsigned char *bad = malloc(W);
    if (!bad)
        die_oom("the wheel");
    for (int d = 0; d < 2; d++) {
        struct shape *S = &g_sh[d];
        if (!S->on)
            continue;
        memset(bad, 0, W);
        for (size_t i = 0; i < sizeof wp / sizeof *wp && wp[i] <= W; i++) {
            uint32_t q = wp[i];
            if (W % q)
                continue;
            /* a head p = -o mod q makes member p + o a multiple of q */
            for (int m = 0; m < g_k; m++) {
                uint32_t o = S->offs[m] % q;
                for (uint64_t r = (q - o) % q; r < W; r += q)
                    bad[r] = 1;
            }
        }
        uint32_t a = 0;
        for (uint64_t r = 0; r < W; r++)
            a += !bad[r];
        S->A = a;
        S->res = malloc((size_t)(a ? a : 1) * sizeof *S->res);
        if (!S->res)
            die_oom("the wheel");
        a = 0;
        for (uint64_t r = 0; r < W; r++)
            if (!bad[r])
                S->res[a++] = (uint32_t)r;
    }
    free(bad);
}

/*
 * powmod32 -- b^e mod q by square-and-multiply, for q < 2^32.
 *
 * Products of two values below q fit in 64 bits.  Used for inverses mod a
 * prime, by Fermat: in sieve_primes_init and inv_mod.
 *
 * Inputs:
 *   b        the base, any 64-bit value (reduced mod q first)
 *   e        the exponent
 *   q        the modulus, 1 < q < 2^32
 * Outputs:
 *   b^e mod q.
 * Side effects:
 *   None.
 * Failure modes:
 *   q = 0 divides by zero.
 * Thread safety:
 *   Any thread.
 */
static uint32_t powmod32(uint64_t b, uint32_t e, uint32_t q)
{
    uint64_t r = 1;
    b %= q;
    while (e) {
        if (e & 1)
            r = r * b % q;
        b = b * b % q;
        e >>= 1;
    }
    return (uint32_t)r;
}

/*
 * sieve_primes_init -- list the sieve primes and their constants.
 *
 * The sieve primes are the primes up to --depth that do not divide W, that
 * is, the primes above the wheel, ascending.  For each: q; W^-1 mod q, by
 * Fermat since q is prime and coprime to W; and for each searched shape the
 * strike table entries W^-1 * offs[oi] mod q for the first J offsets.  The
 * table is filled for every sieve prime, though only those above
 * --presieve are struck with it.
 *
 * Inputs:
 *   None; runs after wheel_init (g_W, g_J and the offsets) with g_depth set.
 * Outputs:
 *   None.
 * Side effects:
 *   Allocates and fills g_q and g_qinv (g_nq entries) and each searched
 *   shape's dtab (g_nq * J entries); sets g_nq.  Uses a temporary
 *   (depth + 1)-byte sieve.
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.  At the largest --depth, 2^27,
 *   this takes a few hundred MB.
 * Thread safety:
 *   Setup only.
 */
static void sieve_primes_init(void)
{
    uint32_t B = g_depth;
    unsigned char *comp = calloc(B + 1, 1);
    if (!comp)
        die_oom("the sieve primes");
    for (uint32_t i = 2; (uint64_t)i * i <= B; i++)
        if (!comp[i])
            for (uint32_t j = i * i; j <= B; j += i)
                comp[j] = 1;
    uint32_t n = 0;
    for (uint32_t i = 2; i <= B; i++)
        if (!comp[i] && g_W % i)
            n++;
    g_q = malloc((n ? n : 1) * sizeof *g_q);
    g_qinv = malloc((n ? n : 1) * sizeof *g_qinv);
    if (!g_q || !g_qinv)
        die_oom("the sieve primes");
    for (int d = 0; d < 2; d++)
        if (g_sh[d].on && !(g_sh[d].dtab =
                malloc((size_t)(n ? n : 1) * g_J * sizeof *g_sh[d].dtab)))
            die_oom("the sieve primes");
    n = 0;
    for (uint32_t i = 2; i <= B; i++) {
        if (comp[i] || g_W % i == 0)
            continue;
        g_q[n] = i;
        g_qinv[n] = powmod32(g_W % i, i - 2, i);
        for (int d = 0; d < 2; d++)
            for (int oi = 0; g_sh[d].on && oi < g_J; oi++)
                g_sh[d].dtab[(size_t)n * g_J + oi] = (uint32_t)
                    ((uint64_t)g_qinv[n] * (g_sh[d].offs[oi] % i) % i);
        n++;
    }
    g_nq = n;
    free(comp);
}

/*
 * inv_mod -- a^-1 mod a prime q, by Fermat: a^(q-2) mod q.
 *
 * Used for the CRT coefficients in presieve_init.
 *
 * Inputs:
 *   a        any value not divisible by q
 *   q        an odd prime below 2^32
 * Outputs:
 *   The inverse, in [1, q).
 * Side effects:
 *   None.
 * Failure modes:
 *   A multiple of q gives 0; for a composite q the result is in general
 *   not an inverse.
 * Thread safety:
 *   Any thread.
 */
static uint32_t inv_mod(uint64_t a, uint32_t q)
{
    return powmod32(a % q, q - 2, q);
}

/*
 * presieve_init -- build the pre-sieve's pattern groups.
 *
 * Candidate p = base + s0 + k*W has member p+o divisible by q exactly when
 *   k = c0 - d_o (mod q),  c0 = W^-1 * -(base+s0),  d_o = W^-1 * o.
 * Write x = k + r with r = -c0 = W^-1 * (base+s0) mod q: the condition
 * becomes x = -d_o (mod q), which no longer depends on the class.  So one
 * pattern per prime -- bit x clear iff x = -d_o for some offset o -- serves
 * every class, read from position r.  Primes are grouped so one pattern of
 * period P = q1*q2*... covers several at once, read from R = CRT(r_q).
 *
 * The pre-sieve primes are the first g_nps sieve primes, those up to
 * --presieve.  Consecutive primes join a group while its period P stays at
 * most g_pscap (2^24 bits); a prime above the cap would get a group of its
 * own, which cannot happen while --presieve is at most 2^16.  For L >= 7
 * at the default --presieve, 199, that makes 38 primes, 23..199, in 12
 * groups.  g_crt[i] = M * (M^-1 mod q) mod P with M = P/q, so the sum of
 * r_q * g_crt[i] mod P is the R of the formula.  Each searched shape gets
 * a pattern P + KBLOCKS + 128 bits long: a class reads KBLOCKS bits from a
 * start R < P, plus one word beyond for its shifts, and the bits past P
 * repeat the period, since every q of the group divides P.
 *
 * Inputs:
 *   None; runs after sieve_primes_init.
 * Outputs:
 *   None.
 * Side effects:
 *   Sets g_nps and g_ngroups; allocates g_crt, g_groups and each group's
 *   pat[d] for the searched shapes (about 4.4 MB per shape for L >= 7 at
 *   the defaults).
 * Failure modes:
 *   Out of memory: die_oom, which ends the program.
 * Thread safety:
 *   Setup only.
 */
static void presieve_init(void)
{
    uint32_t n = 0;
    while (n < g_nq && g_q[n] <= g_presieve)
        n++;
    g_nps = n;
    g_crt = calloc(n ? n : 1, sizeof *g_crt);
    g_groups = calloc(n ? n : 1, sizeof *g_groups);
    unsigned char *seen = calloc(n ? g_q[n - 1] + 1 : 1, 1);
    if (!g_crt || !g_groups || !seen)
        die_oom("the pre-sieve patterns");

    uint32_t i = 0;
    while (i < n) {
        struct psgroup *G = &g_groups[g_ngroups++];
        uint64_t P = 1;
        G->first = i;
        while (i < n && P * g_q[i] <= g_pscap) {
            P *= g_q[i];
            i++;
        }
        if (i == G->first)           /* a prime above the cap: alone */
            P = g_q[i++];
        G->P = (uint32_t)P;
        G->n = i - G->first;

        for (uint32_t j = G->first; j < i; j++) {
            uint32_t q = g_q[j];
            uint64_t Mq = P / q;
            g_crt[j] = Mq * inv_mod(Mq, q) % P;
        }

        uint64_t nbits = P + KBLOCKS + 128;
        size_t words = (size_t)(nbits + 63) / 64;
        for (int d = 0; d < 2; d++) {
            const struct shape *S = &g_sh[d];
            if (!S->on)
                continue;
            uint64_t *pat = malloc(words * sizeof *pat);
            if (!pat)
                die_oom("the pre-sieve patterns");
            memset(pat, 0xFF, words * sizeof *pat);
            for (uint32_t j = G->first; j < i; j++) {
                uint32_t q = g_q[j];
                /* long chains repeat residues mod q; clear each only once */
                for (int m = 0; m < g_k; m++) {
                    uint32_t r = S->offs[m] % q;
                    if (seen[r])
                        continue;
                    seen[r] = 1;
                    /* dd = d_o; clear x = -d_o (mod q) through the padding */
                    uint32_t dd = (uint32_t)((uint64_t)g_qinv[j] * r % q);
                    for (uint64_t x = (q - dd) % q; x < nbits; x += q)
                        pat[x >> 6] &= ~(1ULL << (x & 63));
                }
                for (int m = 0; m < g_k; m++)
                    seen[S->offs[m] % q] = 0;
            }
            G->pat[d] = pat;
        }
    }
    free(seen);
}

/* ---------- progress / checkpoint / stats (as in gapchain_ps) ---------- */

/*
 * pos_now -- the position the finished prefix has reached, for the status
 * line's "at" field.
 *
 * Inputs:
 *   f        a frontier, 0..g_nseg
 * Outputs:
 *   g_lo before any segment is finished, g_hi once all are, otherwise
 *   the first key of segment f.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Any thread; reads values fixed after setup.
 */
static u128 pos_now(uint64_t f)
{
    if (!f)
        return g_lo;
    /* segments below g_nseg start at or below g_hi */
    if (f >= g_nseg)
        return g_hi;
    return g_sieve_lo + (u128)f * g_segsize;
}

/*
 * format_progress -- compose the status line.
 *
 * The status text, most important field first.  With width > 0, fields that
 * would overflow are dropped whole, never cut, so a narrow terminal cannot
 * show a truncated prime.
 *
 * The fields, two spaces apart: the percentage of segments finished; "eta",
 * the time to finish the range at this run's rate; per searched shape the
 * chain count ("N chains", "N inc chains" with both shapes) or under
 * --first "no hit yet", "candidate P", or "inc: P" and "dec: P" with both
 * shapes; the rate in integers per second; "at", the position reached;
 * "elapsed".  The rate counts only segments finished in this run (since
 * g_base) over the time since g_t0, so after a resume the rate and ETA
 * describe the remaining work, not the whole range.  A field that does not
 * fit is skipped, and a later, shorter one may still be shown.
 *
 * Inputs:
 *   buf, n   output buffer and its size
 *   width    the most characters the terminal can show, or 0 for no limit
 *            (the log's line)
 * Outputs:
 *   buf, NUL-terminated.
 * Side effects:
 *   None.
 * Failure modes:
 *   Text beyond n - 1 characters is cut; the callers' 256 bytes are
 *   ample.
 * Thread safety:
 *   Called by monitor() in the main thread; snapshots the frontier and the
 *   shapes' counts and candidates under g_lock.
 */
static void format_progress(char *buf, size_t n, int width)
{
    uint64_t f, found[2], bseg[2];
    u128 bp[2];
    pthread_mutex_lock(&g_lock);
    f = g_frontier;
    for (int d = 0; d < 2; d++) {
        found[d] = g_sh[d].found;
        bseg[d] = g_sh[d].best_seg;
        bp[d] = g_sh[d].best_p;
    }
    pthread_mutex_unlock(&g_lock);

    double el = now_s() - g_t0;
    double pct = g_nseg ? 100.0 * (double)f / (double)g_nseg : 100.0;
    double rate = el > 0.0 ? (double)(f - g_base) * (double)g_segsize / el
                           : 0.0;
    double eta = rate > 0.0 ? (double)(g_nseg - f) * (double)g_segsize / rate
                            : -1.0;

    char sr[32], se[32], sl[32];
    fmt_rate(sr, sizeof sr, rate);
    fmt_dur(se, sizeof se, eta);
    fmt_dur(sl, sizeof sl, el);

    char fld[7][64];
    int nf = 0, both = g_sh[INC].on && g_sh[DEC].on;
    snprintf(fld[nf++], sizeof fld[0], "%.2f%%", pct);
    snprintf(fld[nf++], sizeof fld[0], "eta %s", se);
    for (int d = 0; d < 2; d++) {
        const char *tag = g_sh[d].tag;
        if (!g_sh[d].on)
            continue;
        if (!g_first)
            snprintf(fld[nf++], sizeof fld[0], "%" PRIu64 "%s%s chains",
                     found[d], both ? " " : "", both ? tag : "");
        else if (both)
            snprintf(fld[nf++], sizeof fld[0], bseg[d] == NO_SEG
                     ? "%s: no hit yet" : "%s: %s", tag, U128S(bp[d]));
        else if (bseg[d] == NO_SEG)
            snprintf(fld[nf++], sizeof fld[0], "no hit yet");
        else
            snprintf(fld[nf++], sizeof fld[0], "candidate %s", U128S(bp[d]));
    }
    snprintf(fld[nf++], sizeof fld[0], "%s", sr);
    snprintf(fld[nf++], sizeof fld[0], "at %.6g", (double)pos_now(f));
    snprintf(fld[nf++], sizeof fld[0], "elapsed %s", sl);

    size_t len = 0;
    buf[0] = '\0';
    for (int i = 0; i < nf && len < n; i++) {
        size_t need = (len ? 2 : 0) + strlen(fld[i]);
        if (width > 0 && len + need > (size_t)width)
            continue;
        len += (size_t)snprintf(buf + len, n - len, "%s%s", len ? "  " : "",
                                fld[i]);
    }
}

/*
 * mode_name -- this run's --gaps value, as the checkpoint's "gaps" line
 * records it.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   "both", "dec" or "inc".
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Any thread; reads values fixed after setup.
 */
static const char *mode_name(void)
{
    return g_sh[INC].on && g_sh[DEC].on ? "both" : g_sh[DEC].on ? "dec" : "inc";
}

/*
 * write_checkpoint -- save the search's state, atomically replacing the
 * checkpoint file.
 *
 * Plain text, one "name value" per line: CKPT_MAGIC; the search (k, lo,
 * hi, first, gaps); the grid (segsize, nseg, sievelo) and this run's
 * depth; "done", the frontier; then for each searched shape, INC's lines
 * as named and DEC's with a "dec" prefix, "found" (chains in the finished
 * prefix), one "len LENGTH COUNT" line per bucket, and under --first,
 * once there is a candidate, "best SEGMENT KEY LENGTH PLUS".
 *
 * The order matters.  The frontier is sampled first, then stdout is
 * flushed (check_stdout), then the file is written to g_cktmp (F.tmp),
 * fsynced and renamed over F.  So every chain the checkpoint counts has
 * already been flushed, and a crash cannot leave a damaged checkpoint
 * behind.  If writing stdout has failed, check_stdout ends the program
 * before the file is touched.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None.
 * Side effects:
 *   Snapshots the shared state under g_lock; flushes stdout under g_out;
 *   creates or replaces g_cktmp and renames it to g_ckfile.
 * Failure modes:
 *   A failure to open, flush, sync, close or rename the checkpoint is
 *   reported through note() (the first error, if several) and the run goes
 *   on; F keeps its previous contents, though a stale F.tmp may be left.
 *   The stream is closed in every case.  A failed write to stdout ends the
 *   program (check_stdout).
 * Thread safety:
 *   Called by monitor() in the main thread while the workers run, and by
 *   main after joining them.  Takes g_lock, then g_out, never both.
 */
static void write_checkpoint(void)
{
    uint64_t frontier;
    struct shape snap[2];

    /*
     * One snapshot for frontier and --first candidate: a segment completes
     * only after its candidate is recorded, so any frontier past a hit is
     * written together with that hit.
     */
    pthread_mutex_lock(&g_lock);
    frontier = g_frontier;
    memcpy(snap, g_sh, sizeof snap);
    pthread_mutex_unlock(&g_lock);

    /* the chains the snapshot counts must have been written: if writing
       them failed, this stops the program before the file is touched */
    check_stdout();

    FILE *f = fopen(g_cktmp, "w");
    if (!f) {
        note("gapsieve: %s: %s\n", g_cktmp, strerror(errno));
        return;
    }
    fprintf(f, "%s\n", CKPT_MAGIC);
    fprintf(f, "k %d\n", g_k);
    fprintf(f, "lo %s\n", U128S(g_lo));
    fprintf(f, "hi %s\n", U128S(g_hi));
    fprintf(f, "segsize %" PRIu64 "\n", g_segsize);
    fprintf(f, "nseg %" PRIu64 "\n", g_nseg);
    fprintf(f, "depth %u\n", g_depth);
    fprintf(f, "sievelo %s\n", U128S(g_sieve_lo));
    fprintf(f, "first %d\n", g_first ? 1 : 0);
    fprintf(f, "gaps %s\n", mode_name());
    fprintf(f, "done %" PRIu64 "\n", frontier);
    /* INC keeps the original line names; DEC's carry a "dec" prefix */
    for (int d = 0; d < 2; d++) {
        const struct shape *S = &snap[d];
        const char *pre = d == DEC ? "dec" : "";
        if (!S->on)
            continue;
        fprintf(f, "%sfound %" PRIu64 "\n", pre, S->found);
        for (int b = 0; b < NBUCKET; b++)
            fprintf(f, "%slen %d %" PRIu64 "\n", pre, g_k + b, S->hist[b]);
        if (S->best_seg != NO_SEG)
            fprintf(f, "%sbest %" PRIu64 " %s %d %d\n", pre, S->best_seg,
                    U128S(S->best_p), S->best_len, S->best_plus);
    }

    /* close the stream even when the flush or the sync failed, and report
       the first error */
    int err = fflush(f) ? errno : 0;
    if (fsync(fileno(f)) && !err)
        err = errno;
    if (fclose(f) && !err)
        err = errno;
    if (err) {
        note("gapsieve: %s: %s\n", g_cktmp, strerror(err));
        return;
    }
    if (rename(g_cktmp, g_ckfile))
        note("gapsieve: %s: %s\n", g_ckfile, strerror(errno));
}

/*
 * read_checkpoint -- --resume: restore what write_checkpoint saved, after
 * checking that it describes this search.
 *
 * Lines are matched by name; unknown lines are ignored, and files from
 * older versions may lack some ("gaps" then means inc, and a missing
 * "sievelo" is derived from "depth").  A "len" line counts only if the "k"
 * line came before it, as it does in every file write_checkpoint writes.
 * The file must have the magic line and a "done" line and parse cleanly;
 * it must match this run's -l, -s, -e (as main lowered it), --first and
 * --gaps, and this build's segment grid.  --depth may differ, as long as
 * it stays below the file's sievelo.
 *
 * Inputs:
 *   None: g_ckfile, the options and the setup's g_segsize.
 * Outputs:
 *   0 when the state was restored; -1 when g_ckfile does not exist, and
 *   main then starts a fresh search, so -r is harmless on a first run.
 * Side effects:
 *   Sets g_sieve_lo and g_nseg (the file's grid), g_frontier and
 *   g_next_seg (to "done"), each shape's found and hist, and each recorded
 *   --first candidate (best_p, best_len, best_plus, best_seg).
 * Failure modes:
 *   exit(1), after a message through note(), when the file cannot be
 *   opened (other than not existing), is not a gapsieve checkpoint,
 *   describes a different search, needs a lower --depth, has another
 *   segment grid (or done > nseg), or has a corrupt "best" line.  Lines
 *   longer than 255 characters would be read in pieces.
 * Thread safety:
 *   Setup only, before any worker starts.
 */
static int read_checkpoint(void)
{
    FILE *f = fopen(g_ckfile, "r");
    if (!f) {
        if (errno == ENOENT)
            return -1;
        note("gapsieve: %s: %s\n", g_ckfile, strerror(errno));
        exit(1);
    }
    char line[256];
    uint64_t segsize = 0, nseg = 0, done = NO_SEG;
    u128 lo = 0, hi = 0, slo = 0;
    uint64_t found[2] = { 0 }, hist[2][NBUCKET] = { { 0 } };
    uint64_t bseg[2] = { NO_SEG, NO_SEG };
    u128 bp[2] = { 0 };
    unsigned depth = 0;
    int k = 0, magic = 0, first = 0, blen[2] = { 0 }, bplus[2] = { 0 };
    int bad = 0;
    char gaps[16] = "inc";               /* files from before "gaps" */

    /*
     * Each sscanf pattern starts with its line's name, so only the
     * matching line passes; "decfound", "declen" and "decbest" fail the
     * INC patterns at their first letters.  done stays NO_SEG if the file
     * has no "done" line.
     */
    while (fgets(line, sizeof line, f)) {
        uint64_t v;
        int len;
        char num[64];                    /* 128-bit fields, parsed below */
        if (!strncmp(line, CKPT_MAGIC, strlen(CKPT_MAGIC)))
            magic = 1;
        else if (sscanf(line, "k %d", &k) == 1)
            ;
        else if (sscanf(line, "lo %63s", num) == 1)
            bad |= parse_num(num, &lo);
        else if (sscanf(line, "hi %63s", num) == 1)
            bad |= parse_num(num, &hi);
        else if (sscanf(line, "segsize %" SCNu64, &segsize) == 1)
            ;
        else if (sscanf(line, "nseg %" SCNu64, &nseg) == 1)
            ;
        else if (sscanf(line, "depth %u", &depth) == 1)
            ;
        else if (sscanf(line, "sievelo %63s", num) == 1)
            bad |= parse_num(num, &slo);
        else if (sscanf(line, "first %d", &first) == 1)
            ;
        else if (sscanf(line, "done %" SCNu64, &done) == 1)
            ;
        else if (sscanf(line, "gaps %15s", gaps) == 1)
            ;
        else if (sscanf(line, "found %" SCNu64, &found[INC]) == 1)
            ;
        else if (sscanf(line, "decfound %" SCNu64, &found[DEC]) == 1)
            ;
        else if (sscanf(line, "best %" SCNu64 " %63s %d %d",
                        &bseg[INC], num, &blen[INC], &bplus[INC]) == 4)
            bad |= parse_num(num, &bp[INC]);
        else if (sscanf(line, "decbest %" SCNu64 " %63s %d %d",
                        &bseg[DEC], num, &blen[DEC], &bplus[DEC]) == 4)
            bad |= parse_num(num, &bp[DEC]);
        else if (sscanf(line, "len %d %" SCNu64, &len, &v) == 2) {
            if (len >= k && len - k < NBUCKET)
                hist[INC][len - k] = v;
        }
        else if (sscanf(line, "declen %d %" SCNu64, &len, &v) == 2) {
            if (len >= k && len - k < NBUCKET)
                hist[DEC][len - k] = v;
        }
    }
    fclose(f);

    if (!magic || done == NO_SEG || bad) {
        note("gapsieve: %s: not a gapsieve checkpoint\n", g_ckfile);
        exit(1);
    }
    /* the same search: -l, -s, -e, --first and --gaps */
    if (k != g_k || lo != g_lo || hi != g_hi ||
        first != (g_first ? 1 : 0) || strcmp(gaps, mode_name())) {
        note("gapsieve: %s describes a different search\n"
                "  checkpoint: -l %d -s %s -e %s --gaps %s%s\n"
                "  requested:  -l %d -s %s -e %s --gaps %s%s\n",
                g_ckfile, k, U128S(lo), U128S(hi), gaps,
                first ? " --first" : "", g_k, U128S(g_lo), U128S(g_hi),
                mode_name(), g_first ? " --first" : "");
        exit(1);
    }
    /*
     * The segment grid starts at sieve_lo, which below the depth depends on
     * the depth the file was written with, so adopt the file's grid (files
     * from before the "sievelo" line derive it from their depth).  Only the
     * depth must stay below it: the sieve is exact only while every member
     * exceeds every sieve prime.
     */
    if (!slo)
        slo = (u128)depth + 512 > lo ? (u128)depth + 512 : lo;
    if (slo <= (u128)g_depth + 256) {
        /* the sieve needs every member above every sieve prime: --depth
           at most slo - 257, and --depth is at least 32 */
        if (slo >= 32 + 257)
            note("gapsieve: %s was cut at %s; resume it with "
                    "--depth %s or less\n", g_ckfile, U128S(slo),
                    U128S(slo - 257));
        else
            note("gapsieve: %s was cut at %s, too low for any --depth "
                    "(it must exceed --depth + 256)\n", g_ckfile, U128S(slo));
        exit(1);
    }
    g_sieve_lo = slo;
    g_nseg = g_hi >= slo ? (uint64_t)((g_hi - slo) / g_segsize) + 1 : 1;
    if (segsize != g_segsize || nseg != g_nseg || done > nseg) {
        note("gapsieve: %s: segment grid mismatch (checkpoint "
                "segsize %" PRIu64 ", this build %" PRIu64 ") -- was it "
                "written by a different gapsieve version?\n",
                g_ckfile, segsize, g_segsize);
        exit(1);
    }
    (void)depth;                     /* a no-op: depth is used above */
    /*
     * --first hits recorded before the stop.  Each hit's segment was fully
     * scanned for its shape, so it stands until one of the unfinished
     * segments below it beats it.
     */
    for (int d = 0; d < 2; d++) {
        struct shape *S = &g_sh[d];
        if (bseg[d] != NO_SEG) {
            if (bseg[d] >= nseg || bp[d] < g_lo || bp[d] > g_hi ||
                blen[d] < g_k) {
                note("gapsieve: %s: corrupt \"%sbest\" line\n", g_ckfile,
                     d == DEC ? "dec" : "");
                exit(1);
            }
            S->best_p = bp[d];
            S->best_len = blen[d];
            S->best_plus = bplus[d];
            __atomic_store_n(&S->best_seg, bseg[d], __ATOMIC_RELEASE);
        }
        S->found = found[d];
        memcpy(S->hist, hist[d], sizeof S->hist);
    }
    g_frontier = g_next_seg = done;
    return 0;
}

/*
 * search_done -- whether the run has finished what it set out to do.
 *
 * Without --first, every segment must be complete.  With it, for each
 * shape searched, every segment below its candidate's (its answer is then
 * settled), or every segment if it has no candidate.  main bases the exit
 * status on it, and print_first_result what it may claim.
 *
 * Inputs:
 *   None; reads g_first, g_frontier, g_nseg and g_sh[d] (on, best_seg).
 * Outputs:
 *   1 if finished, 0 if not.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread, with no worker running.
 */
static int search_done(void)
{
    if (!g_first)
        return g_frontier >= g_nseg;
    for (int d = 0; d < 2; d++) {
        const struct shape *S = &g_sh[d];
        if (S->on && g_frontier < (S->best_seg != NO_SEG ? S->best_seg : g_nseg))
            return 0;
    }
    return 1;
}

/*
 * print_first_result -- the --first summary: each shape's answer, or why
 * there is none yet.
 *
 * Per searched shape.  With no candidate: "no ... in lo..hi" when every
 * segment was searched (a complete search that found nothing, still exit
 * 0), and otherwise "stopped at ... yet", whether a stop or a failure cut
 * the run short.  With one, its chain goes to stdout and the log; it is the
 * answer once the frontier has reached its segment (every segment below
 * is finished and its own was searched to the end), and otherwise "not
 * final yet", with the count of unfinished segments below it.  INC prints
 * the whole chain and says "length >= L"; DEC prints the L-prime pattern,
 * whose head is the A263049 term, and if the pattern ends a longer chain,
 * re-derives that chain's first prime with chain_verify_dec and says so.
 * "resume with" follows when something is still open and there is a
 * checkpoint file.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None.
 * Side effects:
 *   stdout, stderr and the log.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread only, with no worker running (before they start or after
 *   they are joined); reads the shared state without g_lock.
 */
static void print_first_result(void)
{
    uint64_t f = g_frontier;
    double pct = g_nseg ? 100.0 * (double)f / (double)g_nseg : 100.0;
    char el[32];
    int open = 0;
    fmt_dur(el, sizeof el, now_s() - g_t0);

    for (int d = 0; d < 2; d++) {
        const struct shape *S = &g_sh[d];
        char what[64];
        if (!S->on)
            continue;
        if (g_sh[DEC].on)
            snprintf(what, sizeof what, "%s-gap chain (%s)",
                     d == INC ? "increasing" : "decreasing", S->oeis);
        else
            snprintf(what, sizeof what, "chain");
        /* INC counts longer chains; a DEC pattern has exactly L primes */
        const char *atleast = d == INC ? ">= " : "";

        if (S->best_seg == NO_SEG) {
            /* "no chain" only once the whole range has been searched */
            if (f < g_nseg)
                note("\nstopped at %.2f%% of %s..%s with no %s of length "
                     "%s%d yet, %s elapsed\n", pct, U128S(g_lo),
                     U128S(g_hi), what, atleast, g_k, el);
            else
                note("\nno %s of length %s%d in %s..%s, %s elapsed\n", what,
                     atleast, g_k, U128S(g_lo), U128S(g_hi), el);
            open |= f < g_nseg;
            continue;
        }

        /* DEC prints the L-prime pattern itself: its head is the term */
        struct hit h = { S->best_p, S->best_p,
                         d == INC ? S->best_len : g_k,
                         d == INC ? S->best_plus : 0, d };
        print_hit(&h);
        fflush(stdout);
        if (g_log) {
            char ts[32];
            log_time(ts, sizeof ts);
            pthread_mutex_lock(&g_out);
            fprintf(g_log, "%s  ", ts);
            fprint_hit(g_log, &h);
            fflush(g_log);
            pthread_mutex_unlock(&g_out);
        }
        if (f >= S->best_seg) {
            note("\nfirst %s of length %s%d is at %s, after searching %.2f%% "
                 "of the range in %s\n", what, atleast, g_k,
                 U128S(S->best_p), pct, el);
        } else {
            note("\ncandidate %s of length %s%d at %s is not final "
                 "yet: %" PRIu64 " segments below it are unfinished\n",
                 what, atleast, g_k, U128S(S->best_p), S->best_seg - f);
            open = 1;
        }
        if (d == DEC && S->best_len > g_k) {
            u128 head;
            int plus;
            chain_verify_dec(S->best_p, &head, &plus);
            note("(the pattern ends a longer decreasing chain of %d primes "
                 "from %s)\n", S->best_len, U128S(head));
        }
    }
    if (open && g_ckfile)
        note("resume with: -c %s -r\n", g_ckfile);
}

/*
 * print_stats -- the final summary, on stderr and in the log.
 *
 * --first runs get print_first_result.  Otherwise: how much of the range
 * is finished ("completed" or "stopped at", with the segment counts and
 * elapsed time), then per searched shape the chains by length, counting
 * only the finished prefix and listing only non-empty lengths, the last
 * bucket (L+8 and longer) marked "+"; then, if the range is unfinished,
 * how to resume.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None.
 * Side effects:
 *   stderr and the log, through note().
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread, when no worker is running; snapshots the counts under
 *   g_lock.
 */
static void print_stats(void)
{
    uint64_t f;
    struct shape snap[2];

    if (g_first) {
        print_first_result();
        return;
    }
    pthread_mutex_lock(&g_lock);
    f = g_frontier;
    memcpy(snap, g_sh, sizeof snap);
    pthread_mutex_unlock(&g_lock);

    double pct = g_nseg ? 100.0 * (double)f / (double)g_nseg : 100.0;
    char el[32];
    fmt_dur(el, sizeof el, now_s() - g_t0);

    note("\n%s %.2f%% of %s..%s (%" PRIu64 "/%" PRIu64 " segments), "
            "%s elapsed\n", f >= g_nseg ? "completed" : "stopped at", pct,
            U128S(g_lo), U128S(g_hi), f, g_nseg, el);

    for (int d = 0; d < 2; d++) {
        const struct shape *S = &snap[d];
        if (!S->on)
            continue;
        if (g_sh[DEC].on)
            note("%s gaps (%s):\n", d == INC ? "increasing" : "decreasing",
                 S->oeis);
        if (!S->found) {
            note("no chains found\n");
            continue;
        }
        note("chains by length:\n");
        for (int b = 0; b < NBUCKET; b++) {
            if (!S->hist[b])
                continue;
            char tag[16];
            snprintf(tag, sizeof tag, "%d%s", g_k + b,
                     b == NBUCKET - 1 ? "+" : "");
            note("  %6s  %14" PRIu64 "  %6.2f%%\n", tag, S->hist[b],
                    100.0 * (double)S->hist[b] / (double)S->found);
        }
        note("  %6s  %14" PRIu64 "\n", "total", S->found);
    }
    if (f < g_nseg && g_ckfile)
        note("resume with: -c %s -r\n", g_ckfile);
    else if (f < g_nseg)
        note("(no checkpoint file; rerun with -c FILE to make "
                        "interrupted runs resumable)\n");
}

/*
 * on_signal -- the SIGINT and SIGTERM handler.
 *
 * The first signal sets g_stop: the CPU workers stop at their next class
 * or claim, abandoning their segments; the GPU feeder finishes its units
 * in flight; and main writes a final checkpoint (given -c) and the
 * statistics, then exits 130 (or 0 if the search had finished anyway).  A
 * second signal exits 130 at once through
 * _exit, leaving the previous checkpoint as it was.
 *
 * Inputs:
 *   sig      unused
 * Outputs:
 *   None.
 * Side effects:
 *   Sets g_stop, or ends the process.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Async-signal-safe: a sig_atomic_t store, or _exit.  The workers start
 *   with both signals blocked, so it never runs in a worker; normally the
 *   main thread takes it.
 */
static void on_signal(int sig)
{
    (void)sig;
    if (g_stop)
        _exit(130);
    g_stop = 1;
}

/*
 * monitor -- the main thread's loop while the workers run: the status
 * line, the minute lines and the periodic checkpoints.
 *
 * Wakes every 250 ms.  On a terminal (g_progress) it repaints the status
 * line in place, fitted to the terminal's width.  Every 60 s it writes the
 * full status line to the log and, when stderr is not a terminal and
 * --quiet is off, to stderr as a line of its own.  Every --interval
 * seconds, if there is a checkpoint file and the interval is not 0, it
 * writes a checkpoint.  It returns once no worker is left (g_active is 0)
 * or a stop is requested; the pass that sees this still prints first, and
 * checkpoints if one is due.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None.
 * Side effects:
 *   stderr, the log and the checkpoint file.
 * Failure modes:
 *   As write_checkpoint: failures are reported and the loop goes on.
 * Thread safety:
 *   Main thread; formats outside g_out and prints under it.
 */
static void monitor(void)
{
    double last_ck = now_s(), last_log = now_s();
    for (;;) {
        struct timespec ts = { 0, 250000000L };
        nanosleep(&ts, NULL);
        int live = __atomic_load_n(&g_active, __ATOMIC_ACQUIRE);
        double t = now_s();
        int due = t - last_log >= 60.0;
        if (g_progress || due) {
            char line[256], full[256];
            int w = term_width() - 1;
            if (g_progress)
                format_progress(line, sizeof line, w);
            if (due)
                format_progress(full, sizeof full, 0);
            pthread_mutex_lock(&g_out);
            if (g_progress)             /* one screen line, old text blanked */
                fprintf(stderr, "\r%-*.*s", w, w, line);
            else if (due && !g_quiet)
                fprintf(stderr, "%s\n", full);
            fflush(stderr);
            if (due)
                log_locked(full);
            pthread_mutex_unlock(&g_out);
        }
        if (due)
            last_log = t;
        if (g_ckfile && g_ckint && t - last_ck >= (double)g_ckint) {
            write_checkpoint();
            last_ck = t;
        }
        if (!live || g_stop)
            break;
    }
}

/*
 * The GPU search: the Metal one in gapsieve_gpu.m, which includes this
 * file, or the CUDA one in gapsieve_cuda_host.c, which does the same.
 * Each defines GAPSIEVE_GPU before the #include and these three functions
 * after it.  Without GAPSIEVE_GPU, --gpu is refused.
 */
#ifdef GAPSIEVE_GPU
/*
 * gpu_setup -- open the GPU and load the tables onto it.
 *
 * Called once by main, after the tables are built and any checkpoint is
 * read, before the workers start.
 *
 * Inputs:
 *   None: the tables and options in this file's globals.
 * Outputs:
 *   NULL on success, else a message saying why the GPU cannot be used;
 *   main then exits with status 1.  Both back ends refuse a strike stage
 *   (g_nps != g_nq).
 * Side effects:
 *   Defined by the back end: device memory, its tuning variables.
 * Failure modes:
 *   Reported through the message.
 * Thread safety:
 *   Main thread, during setup.
 */
static const char *gpu_setup(void);
/*
 * gpu_name -- the GPU's name, for the header line.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   A string owned by the back end, valid after gpu_setup.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread.
 */
static const char *gpu_name(void);
/*
 * gpu_worker -- the thread that feeds the GPU, started by main as thread 0.
 *
 * Claims units of consecutive segments with claim_segments, has the GPU
 * sieve and screen them, proves the survivors with chain_verify_inc and
 * chain_verify_dec, and completes each segment with segment_strip and
 * segment_done (or cpu_segment, for units the GPU could not finish).  Like
 * worker(), it decrements g_active as it exits.
 *
 * Inputs:
 *   arg      unused
 * Outputs:
 *   NULL.
 * Side effects:
 *   As worker(), plus the GPU work.
 * Failure modes:
 *   Defined by the back end.
 * Thread safety:
 *   Runs beside the CPU workers, with SIGINT and SIGTERM blocked.
 */
static void *gpu_worker(void *arg);
#endif

/*
 * usage -- print the usage text and exit.
 *
 * Never returns, so option cases that call it need no break.  The defaults
 * it shows for --depth and --presieve are the current g_depth and
 * g_presieve, so a -d or -p parsed before the error shows in their place.
 *
 * Inputs:
 *   f        stdout for --help, stderr for a usage error
 *   prog     argv[0]
 *   status   the exit status: 0 for --help, 2 for errors
 * Outputs:
 *   Does not return.
 * Side effects:
 *   Writes to f; exit(status).
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread, while parsing options.
 */
static __attribute__((noreturn)) void usage(FILE *f, const char *prog,
                                            int status)
{
    fprintf(f,
        "usage: %s -l LEN -e END [options]\n"
        "\n"
        "Constellation-sieve search for runs of consecutive primes whose\n"
        "gaps grow by two: 2, 4, 6, ... (OEIS A016045) or, mirrored,\n"
        "..., 6, 4, 2 (A263049).  Same search and options as gapchain_ps,\n"
        "but much faster at large heights.\n"
        "\n"
        "required:\n"
        "  -l, --length N      chain length: least number of primes in a run\n"
        "  -e, --end N         highest prime to consider as a chain head;\n"
        "                      max = as high as the proven primality test\n"
        "                      allows (about 3.3e24)\n"
        "\n"
        "options:\n"
        "  -s, --start N       lowest prime to consider (default 3)\n"
        "  -t, --threads N     worker threads (default: online CPUs)\n"
        "  -g, --gaps WHICH    inc (2, 4, 6, ...; default), dec (..., 6, 4, 2)\n"
        "                      or both; both costs the time of two runs\n"
        "  -f, --first         report only the smallest qualifying chain\n"
        "                      (of each shape), then stop\n"
        "  -c, --checkpoint F  checkpoint to F periodically and on SIGINT\n"
        "  -i, --interval S    checkpoint seconds, 0 = on exit (default 60)\n"
        "  -r, --resume        resume from F (required if F exists)\n"
        "  -d, --depth N       largest sieve prime (default %u)\n"
        "  -p, --presieve N    primes up to N sieved with all L offsets via\n"
        "                      patterns (default %u); -d and -p are tuning\n"
        "                      only -- results are identical at any values\n"
        "      --log FILE      also append every message, timestamped, to\n"
        "                      FILE, with a status line once a minute\n"
        "      --gpu           also search on the GPU (Mac and CUDA builds);\n"
        "                      -t then sets the CPU threads beside it\n"
        "                      (default all but two cores, 0 for the GPU\n"
        "                      alone)\n"
        "  -q, --quiet         suppress progress output\n"
        "  -h, --help          this message\n"
        "\n"
        "N accepts 1e14, 2.5e15, 300T, 1_000_000 or plain digits.\n",
        prog, g_depth, g_presieve);
    exit(status);
}

/*
 * main -- parse the options, build the tables, resume if asked, run the
 * workers and the monitor, then report.
 *
 * In order: the options (status 2 on any error); --start raised to at
 * least 3 and --end lowered so that every number checked stays below
 * PSI13; the thread count; wheel_init, sieve_primes_init, presieve_init;
 * the segment grid; the log; the checkpoint, which may already be
 * complete (its result is then printed again, status 0); the GPU; the
 * header; the signal handlers; the workers, started with SIGINT and
 * SIGTERM blocked; monitor() until they finish or a stop; then the joins,
 * the final checkpoint and the statistics.
 *
 * Inputs:
 *   argc, argv  the command line (see usage)
 * Outputs:
 *   The exit status: 0 when the search finished (search_done; a --first
 *   search that found nothing and an already complete checkpoint
 *   included), even if a signal came after; 1 for a fatal error (an
 *   unusable checkpoint, the GPU, no worker thread, out of memory, a
 *   failed write to stdout) or a search that stopped short with no
 *   signal; 2 for a bad command line (including an existing checkpoint
 *   without --resume, and a log that cannot be opened); 130 when SIGINT
 *   or SIGTERM cut the search short.
 * Side effects:
 *   Everything: chains on stdout; messages and the status line on stderr;
 *   the log; the checkpoint; threads; signal handlers.
 * Failure modes:
 *   As listed under Outputs.  -l, -t and -i must be whole numbers in range
 *   (2..1000, 0..4096 and 0..10^7 seconds), read like --depth.  If some
 *   worker threads cannot be created, the run goes on with those that
 *   were.
 * Thread safety:
 *   The main thread; it starts every other.
 */
int main(int argc, char **argv)
{
    static const struct option longopts[] = {
        { "length",     required_argument, NULL, 'l' },
        { "start",      required_argument, NULL, 's' },
        { "end",        required_argument, NULL, 'e' },
        { "threads",    required_argument, NULL, 't' },
        { "first",      no_argument,       NULL, 'f' },
        { "gaps",       required_argument, NULL, 'g' },
        { "checkpoint", required_argument, NULL, 'c' },
        { "interval",   required_argument, NULL, 'i' },
        { "resume",     no_argument,       NULL, 'r' },
        { "depth",      required_argument, NULL, 'd' },
        { "presieve",   required_argument, NULL, 'p' },
        { "log",        required_argument, NULL, 'L' },   /* long form only */
        { "gpu",        no_argument,       NULL, 'G' },   /* long form only */
        { "quiet",      no_argument,       NULL, 'q' },
        { "help",       no_argument,       NULL, 'h' },
        { NULL,         0,                 NULL,  0  },
    };
    const char *prog = argv[0];
    const char *arg_end = NULL, *logfile = NULL;
    long k = 0, nthreads = -1;          /* -1: not given */
    int resume = 0, opt;

    /* the command line, for the log's "started" line (cut at 1023 bytes) */
    char cmdline[1024];
    size_t cl = 0;
    for (int i = 0; i < argc && cl < sizeof cmdline; i++)
        cl += (size_t)snprintf(cmdline + cl, sizeof cmdline - cl, "%s%s",
                               i ? " " : "", argv[i]);

    g_lo = 3;
    g_sh[INC].on = 1;
    while ((opt = getopt_long(argc, argv, "l:s:e:t:fg:c:i:rd:p:qh",
                              longopts, NULL)) != -1) {
        switch (opt) {
        case 'l': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v < 2 || v > 1000) {
                fprintf(stderr, "gapsieve: --length must be 2..1000\n");
                return 2;
            }
            k = (long)v;
            break;
        }
        case 's':
            if (parse_num(optarg, &g_lo)) {
                fprintf(stderr, "gapsieve: bad --start value '%s'\n", optarg);
                return 2;
            }
            break;
        case 'e':
            arg_end = optarg;
            if (parse_num(optarg, &g_hi)) {
                fprintf(stderr, "gapsieve: bad --end value '%s'\n", optarg);
                return 2;
            }
            break;
        case 't': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v > 4096) {
                fprintf(stderr, "gapsieve: --threads must be 0..4096\n");
                return 2;
            }
            nthreads = (long)v;
            break;
        }
        case 'G': g_gpu = 1; break;
        case 'f': g_first = 1; break;
        case 'g':
            g_sh[INC].on = !strcmp(optarg, "inc") || !strcmp(optarg, "both");
            g_sh[DEC].on = !strcmp(optarg, "dec") || !strcmp(optarg, "both");
            if (!g_sh[INC].on && !g_sh[DEC].on) {
                fprintf(stderr, "gapsieve: --gaps must be inc, dec or both\n");
                return 2;
            }
            break;
        case 'c': g_ckfile = optarg; break;
        case 'i': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v > 10000000) {
                fprintf(stderr, "gapsieve: --interval must be 0..10000000 "
                        "seconds\n");
                return 2;
            }
            g_ckint = (unsigned)v;
            break;
        }
        case 'r': resume = 1; break;
        case 'd': {
            uint64_t d;
            if (parse_u64(optarg, &d) || d < 32 || d > (1u << 27)) {
                fprintf(stderr, "gapsieve: --depth must be 32..%u\n",
                        1u << 27);
                return 2;
            }
            g_depth = (uint32_t)d;
            break;
        }
        case 'p': {
            uint64_t d;
            if (parse_u64(optarg, &d) || d > (1u << 16)) {
                fprintf(stderr, "gapsieve: --presieve must be 0..%u\n",
                        1u << 16);
                return 2;
            }
            g_presieve = (uint32_t)d;
            break;
        }
        case 'L': logfile = optarg; break;
        case 'q': g_quiet = 1; break;
        case 'h': usage(stdout, prog, 0);
        default:  usage(stderr, prog, 2);
        }
    }
    if (optind < argc) {
        fprintf(stderr, "gapsieve: unexpected argument '%s'\n", argv[optind]);
        return 2;
    }
    if (!k || !arg_end) {
        fprintf(stderr, "gapsieve: %s is required\n",
                !k ? "--length" : "--end");
        usage(stderr, prog, 2);
    }
    if (resume && !g_ckfile) {
        fprintf(stderr, "gapsieve: --resume needs --checkpoint FILE\n");
        return 2;
    }
    g_k = (int)k;
    if (g_lo < 3)
        g_lo = 3;
    /*
     * Everything checked for a head p lies below p + reach: members and
     * interlopers reach p + (L-1)L, and the increasing extension walk
     * p + (L+EXT_CAP)(L+EXT_CAP+1).  All of it must stay below PSI13, where
     * the primality test is proven.  (Precisely, the last number checked
     * is p + reach itself, so --end becomes at most PSI13 - 1 - reach; at
     * -l 17 that is PSI13 - 9507, or PSI13 - 273 with --gaps dec alone.
     * The DEC walk backwards only goes lower.  "max" always gets lowered.)
     */
    uint64_t reach = g_sh[INC].on
        ? (uint64_t)(g_k + EXT_CAP) * (uint64_t)(g_k + EXT_CAP + 1)
        : (uint64_t)(g_k - 1) * (uint64_t)g_k;
    int lowered = g_hi > PSI13 - 1 - reach;
    if (lowered)
        g_hi = PSI13 - 1 - reach;
    if (g_hi < g_lo) {
        fprintf(stderr, "gapsieve: --end is below --start\n");
        return 2;
    }
    if (nthreads == 0 && !g_gpu) {
        fprintf(stderr, "gapsieve: --threads 0 needs --gpu\n");
        return 2;
    }
    if (nthreads < 0) {
        nthreads = sysconf(_SC_NPROCESSORS_ONLN);
        if (g_gpu)          /* leave room for the GPU's feeder thread */
            nthreads -= 2;
        if (nthreads < 1)
            nthreads = 1;
    }
#ifndef GAPSIEVE_GPU
    if (g_gpu) {
        fprintf(stderr, "gapsieve: this build has no GPU support; on a Mac, "
                        "build it with make, and with an NVIDIA GPU, with "
                        "make CUDA=1\n");
        return 2;
    }
#endif

    wheel_init();
    sieve_primes_init();
    presieve_init();

    /*
     * The sieve starts above the depth so a member can never coincide with a
     * sieving prime; the strip below is searched exactly by direct_scan.
     */
    u128 D = (u128)g_depth + 512;
    if (g_lo > D)
        D = g_lo;
    g_sieve_lo = D;
    g_segsize = (uint64_t)KBLOCKS * g_W;
    g_nseg = g_hi >= g_sieve_lo
           ? (uint64_t)((g_hi - g_sieve_lo) / g_segsize) + 1 : 1;
    g_progress = isatty(STDERR_FILENO) && !g_quiet;

    /* appended, so a resumed run continues the same log */
    if (logfile) {
        g_log = fopen(logfile, "a");
        if (!g_log) {
            fprintf(stderr, "gapsieve: %s: %s\n", logfile, strerror(errno));
            return 2;
        }
        log_note("started (pid %ld): %s\n", (long)getpid(), cmdline);
    }
    if (lowered)
        note("gapsieve: --end lowered to %s, the last start whose chain can "
             "be checked below 3.317e24, the limit of the proven primality "
             "test\n", U128S(g_hi));

    /*
     * Never overwrite a checkpoint without --resume.  With it, adopt the
     * file's grid and progress; a file that does not exist yet just means
     * a fresh start.
     */
    if (g_ckfile) {
        size_t n = strlen(g_ckfile) + 5;
        g_cktmp = malloc(n);
        if (!g_cktmp)
            die_oom("the checkpoint's name");
        snprintf(g_cktmp, n, "%s.tmp", g_ckfile);
        if (!resume && !access(g_ckfile, F_OK)) {
            note("gapsieve: %s exists; pass --resume to resume "
                 "from it or remove it first\n", g_ckfile);
            return 2;
        }
        if (resume && read_checkpoint() == 0) {
            /* a --first hit with nothing unfinished below it is final */
            int settled = g_first;
            for (int d = 0; d < 2; d++)
                if (g_sh[d].on && g_frontier < g_sh[d].best_seg)
                    settled = 0;
            if (g_frontier >= g_nseg || settled) {
                note("gapsieve: %s is already complete\n", g_ckfile);
                g_t0 = now_s();
                print_stats();
                log_note("exit 0\n");
                return 0;
            }
            /* per shape: chains so far, or the --first candidate's state */
            char more[400] = "";
            size_t ml = 0;
            for (int d = 0; d < 2 && ml < sizeof more; d++) {
                const struct shape *S = &g_sh[d];
                const char *tag = g_sh[DEC].on ? S->tag : "";
                const char *sp = g_sh[DEC].on ? " " : "";
                if (!S->on)
                    continue;
                if (!g_first)
                    ml += (size_t)snprintf(more + ml, sizeof more - ml,
                            ", %" PRIu64 "%s%s chains so far", S->found,
                            sp, tag);
                else if (S->best_seg != NO_SEG && g_frontier < S->best_seg)
                    ml += (size_t)snprintf(more + ml, sizeof more - ml,
                            "; %s%scandidate %s recorded in segment "
                            "%" PRIu64 ", finishing the %" PRIu64 " segments "
                            "below it", tag, sp, U128S(S->best_p),
                            S->best_seg, S->best_seg - g_frontier);
                else if (S->best_seg != NO_SEG)
                    ml += (size_t)snprintf(more + ml, sizeof more - ml,
                            "; %s%sanswer %s already settled", tag,
                            sp, U128S(S->best_p));
            }
            note("resuming from %s at %" PRIu64 "/%" PRIu64 " segments "
                 "(%.2f%%)%s\n", g_ckfile, g_frontier, g_nseg,
                 100.0 * (double)g_frontier / (double)g_nseg, more);
        }
    }

    char who[200];
    snprintf(who, sizeof who, "%ld thread%s", nthreads, nthreads == 1 ? "" : "s");
#ifdef GAPSIEVE_GPU
    if (g_gpu) {
        const char *why = gpu_setup();
        if (why) {
            note("gapsieve: cannot use the GPU: %s\n", why);
            log_note("exit 1\n");
            return 1;
        }
        snprintf(who, sizeof who, "GPU (%s) plus %ld CPU thread%s", gpu_name(),
                 nthreads, nthreads == 1 ? "" : "s");
    }
#endif

    note(
        "consecutive primes%s, chain length >= %d, range %s..%s, %s%s\n"
        "(sieve: wheel %" PRIu64 " with %u classes%s; %u primes pre-sieved in "
        "%u patterns, %d offsets to depth %u; segment %.3g)\n",
        !g_sh[DEC].on ? "" : g_sh[INC].on
            ? ", increasing and decreasing gaps" : ", decreasing gaps",
        g_k, U128S(g_lo), U128S(g_hi), who,
        g_first ? ", first match only" : "",
        g_W, g_sh[g_sh[INC].on ? INC : DEC].A,
        g_sh[INC].on && g_sh[DEC].on ? " per shape" : "",
        g_nps, g_ngroups, g_J, g_depth, (double)g_segsize);

    /* the first signal asks for a clean stop, a second exits at once */
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);

    /*
     * Block both while the workers start, so they inherit the block and
     * the signals come to this thread; the old mask is restored once they
     * have started.
     */
    sigset_t block, prev;
    sigemptyset(&block);
    sigaddset(&block, SIGINT);
    sigaddset(&block, SIGTERM);
    pthread_sigmask(SIG_BLOCK, &block, &prev);

    g_t0 = now_s();
    g_base = g_frontier;

    /*
     * g_active counts every thread before the first starts, so monitor()
     * cannot see 0 too early; threads that fail to start are taken off
     * again.  With --gpu, thread 0 feeds the GPU.
     */
    long nt = nthreads + (g_gpu ? 1 : 0);   /* the GPU is fed by one more */
    pthread_t *t = calloc((size_t)nt, sizeof *t);
    if (!t)
        die_oom("the thread list");
    long started = 0;
    __atomic_store_n(&g_active, (int)nt, __ATOMIC_RELEASE);
    for (long i = 0; i < nt; i++) {
        void *(*fn)(void *) = worker;
#ifdef GAPSIEVE_GPU
        if (g_gpu && i == 0)
            fn = gpu_worker;
#endif
        if (pthread_create(&t[i], NULL, fn, NULL)) {
            __atomic_sub_fetch(&g_active, (int)(nt - i), __ATOMIC_RELEASE);
            break;
        }
        started++;
    }
    if (!started) {
        note("gapsieve: could not start any worker threads\n");
        return 1;
    }
    pthread_sigmask(SIG_SETMASK, &prev, NULL);
    monitor();

    /*
     * After a stop the CPU workers give up their segments at the next
     * class, and the GPU feeder finishes the units it has in flight.
     */
    if (g_stop)
        note("interrupt: finishing segments in flight...\n");
    for (long i = 0; i < started; i++)
        pthread_join(t[i], NULL);
    free(t);

    if (g_ckfile)
        write_checkpoint();
    if (g_progress)
        fprintf(stderr, "\r%*s\r", term_width() - 1, "");
    check_stdout();
    print_stats();
    check_stdout();
    /*
     * 0 when the search finished, even if a signal came after; 130 when a
     * signal cut it short; 1 when it stopped short with no signal, which
     * only a failure explains (the messages above say which).
     */
    int rc = search_done() ? 0 : g_stop ? 130 : 1;
    if (rc == 1)
        note("gapsieve: the search stopped short of its range without being "
             "asked to stop\n");
    log_note("exit %d\n", rc);
    free(g_pend);
    free(g_cktmp);
    free(g_q);
    free(g_qinv);
    for (int d = 0; d < 2; d++) {
        free(g_sh[d].res);
        free(g_sh[d].dtab);
        for (uint32_t i = 0; i < g_ngroups; i++)
            free(g_groups[i].pat[d]);
    }
    free(g_groups);
    free(g_crt);
    return rc;
}
