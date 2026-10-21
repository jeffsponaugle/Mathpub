/*
 * gapchain_ps.c -- same search as gapchain.c, but built on primesieve.
 *
 * What it does
 * ------------
 * gapchain_ps finds runs of consecutive primes whose gaps grow by two: 2, 4,
 * 6, ... (OEIS A016045; --gaps inc, the default) or, mirrored, ..., 6, 4, 2
 * (OEIS A263049; --gaps dec).  --gaps both searches for both shapes in one
 * pass.  A chain of L primes headed by p has its m-th member (m = 0 .. L-1)
 * at p + m(m+1) when the gaps increase and at p + m(2L-1-m) when they
 * decrease.  -l/--length k is a floor on L counted in primes (OEIS counts
 * gaps, so --length k with --first finds the term a(k-1)).  Every chain of
 * at least k primes whose head lies in --start .. --end is printed, and the
 * run ends with a histogram of chain lengths; --first reports only the
 * smallest such chain.
 *
 * This is the exact-enumeration tool of README.md's "Two programs" (under
 * "The technique"): it looks at every prime, which keeps it simple and
 * independent of the sieve, and it is the reference that the far faster
 * pattern sieve, gapsieve.c, was validated against.  (gapchain.c is not in
 * this directory.)
 *
 * The algorithm
 * -------------
 * No bitmap and no candidate rescanning: primesieve hands us the primes in
 * order, and we slide a window of W = k+EXTRA consecutive primes across the
 * stream.  A prime heads a chain iff the gaps forward from it are 2, 4, 6,
 * ...; a prime that sits *inside* a chain fails at the first test (its next
 * gap is 4 or more), so each chain is reported exactly once and no
 * backward context is needed -- which is what makes the segments
 * independent and the whole thing trivially threadable.
 *
 * Decreasing chains are found from the other end.  Their exact k-prime
 * pattern (gaps 2(k-1), ..., 4, 2) can only sit at the tail of a decreasing
 * chain, because the final gap of 2 is the only 2 in it, so each chain is
 * detected once, at its pattern, and is then extended backwards through a
 * ring of the EXTRA primes before the pattern.  That is the one place where
 * backward context is needed; each segment fetches its own (see "Segment
 * boundaries").
 *
 * The window bounds what can be measured: a chain is followed for at most W
 * primes, and one that reaches W is marked "+" because it may be longer
 * (rerun with a larger --length to measure it).  --length hardly affects
 * the speed, since nearly every prime fails the first gap test either way.
 *
 * Data flow and threads
 * ---------------------
 * main() parses the options, picks the segment size, optionally loads a
 * checkpoint, starts the workers (-t, default one per online CPU) and runs
 * monitor() on the main thread, which repaints progress and writes periodic
 * checkpoints while the workers run.  The heads --start .. --end are cut
 * into g_nseg segments of g_segsize integers (the last may be shorter), and
 * each worker() repeatedly:
 *
 *   1. claims the next segment index with an atomic fetch-and-add, so the
 *      segments go out exactly once and in increasing order;
 *   2. points a primesieve iterator at the segment's first integer and
 *      fills the window with the first W primes;
 *   3. tests each prime of the segment as a chain head, prints any chain to
 *      stdout at once (whole lines, under the g_out lock) and counts it in a
 *      per-segment histogram, then slides the window on by one prime;
 *   4. hands the finished segment's histogram to seg_complete().
 *
 * seg_complete() maintains the frontier, the number of leading segments
 * that are all finished, and the histogram of exactly those segments; a
 * segment that finishes early waits in a pending list.  Progress, the final
 * statistics and the checkpoint all describe that prefix.  When the workers
 * have exited, main() joins them, writes a final checkpoint and prints the
 * statistics.  Because threads print as they go, the chain lines of
 * different segments interleave and are not in numeric order.
 *
 * The segment size is a power of two from 2^24 to 2^32 that grows with
 * sqrt(--end), because every segment pays primesieve's O(sqrt(--end))
 * iterator setup; it shrinks again (not below 2^24) to keep at least 4
 * segments per thread.  See main().
 *
 * Segment boundaries
 * ------------------
 * A segment reports exactly the chains whose head lies in it.  Segments
 * overlap in what they read, never in what they report:
 *
 *   - Forward, the iterator runs on past the segment's last head, since the
 *     window always holds the W-1 primes after the head under test, so a
 *     chain that starts near the top is seen whole.  The iterator's stop
 *     hint, the top plus W(W-1), is where the longest measurable increasing
 *     chain from the top would end; primesieve treats it only as a hint.
 *   - Backward (decreasing chains only), a second iterator collects the
 *     EXTRA primes just below the segment to seed the look-back ring, so a
 *     pattern near the bottom can be extended into the previous segment.
 *
 * So no chain is lost or reported twice at a boundary, and the same holds
 * between adjacent --start/--end ranges searched separately.  For a
 * decreasing chain, the "head" that segments, --start and --end refer to is
 * the first prime of its exact k-prime pattern; the printed chain starts at
 * its real first prime, which may lie in the previous segment or even below
 * --start.
 *
 * Checkpoints
 * -----------
 * That same independence is what makes checkpointing cheap.  A checkpoint is
 * the number of *leading* segments that are completely finished plus the
 * chain-length histogram for exactly those segments, so it always describes a
 * consistent prefix of the range.  Segments that finished out of order past
 * the frontier are simply redone on resume; their chains are printed twice,
 * so treat a resumed output file as a multiset if you need exact counts.
 *
 * With -c FILE the checkpoint is written every -i seconds (default 60; 0 =
 * only at exit) and again when the run ends, normally or after a signal: to
 * FILE.tmp, fsynced, then renamed over FILE (write_checkpoint() shows the
 * format).  It records --length, the range, --first, --gaps and the segment
 * size, and --resume refuses a file that describes a different search; the
 * thread count may change between runs.  The program never opens its chain
 * output (stdout is whatever the caller redirected), so append (>>) to it
 * when resuming.
 *
 * --first
 * -------
 * --first wants the *smallest* qualifying prime, which needs more care than
 * "stop on the first hit": threads run out of order, so a hit in segment 7
 * proves nothing while segments 3 and 5 are still being scanned.  Segments are
 * handed out in increasing order, so once any segment b produces a hit, every
 * unclaimed segment is above b and can be skipped, every in-flight segment
 * above b is irrelevant and is abandoned, and every in-flight segment below b
 * must be finished before b's hit can be declared the winner.
 *
 * In the code: a worker scans its segment upwards and stops at its first
 * hit, which is therefore the segment's smallest, and offers it to
 * record_candidate(), which keeps it if its segment is lower than the best
 * so far (position decides; a longer chain does not beat an earlier one).
 * Workers stop claiming segments once a candidate exists, and every 1024
 * primes they check whether a lower segment has one, abandoning their own
 * if so.  The winner is printed once every worker has exited.  Neither an
 * abandoned segment nor the winner's own ever counts as finished, so the
 * frontier stays at or below the winner's segment.  That is why the
 * candidate itself is not saved in the checkpoint: a resumed run rescans
 * its segment and finds it again.  --first supports --gaps inc only;
 * gapsieve --first handles dec and both.
 *
 * Output
 * ------
 * stdout carries only chains, one per line: the length (printf "%2d"), a
 * colon, then the members in increasing order:
 *
 *    9: 113575727 113575729 113575733 113575739 113575747 ...
 *
 * With --gaps dec or both, every line starts with its shape, "inc " or
 * "dec "; inc-only output has no prefix.  A decreasing chain is printed
 * from its first prime, including any primes found by extending it
 * backwards.  A trailing " +" means the chain filled the window.  Under
 * --first, stdout carries exactly one line, the winner, or nothing.
 *
 * stderr carries everything else: the "resuming from" notice, the header
 * line, the progress line (repainted about four times a second when stderr
 * is a terminal, otherwise written once a minute; -q silences both),
 * "candidate:" lines under --first, the interrupt notice, error messages,
 * and the final statistics or the --first verdict.
 *
 * Limits
 * ------
 *   - --length is 2 .. 1000, so W is at most 1008.
 *   - --start and --end accept values up to 1.844e19 (parse_u64()); --start
 *     is raised to 3 if lower, and --end may not be below it.  Both bounds
 *     are inclusive.
 *   - primesieve generates primes up to 2^64 - 1 only; past that, its
 *     iterator prints "cannot generate primes > 2^64" and returns
 *     PRIMESIEVE_ERROR.  The 1.844e19 cap leaves about 6.7e15 between --end
 *     and 2^64, far more than the window ever reads beyond --end, so the
 *     search never gets there, and the uint64_t arithmetic on heads,
 *     segment bounds and chain members cannot overflow.
 *   - Memory: per thread, the W-entry window and one primesieve iterator,
 *     whose table of sieving primes grows with sqrt(--end) (README.md,
 *     "Performance notes", has measured totals).  Decreasing chains also
 *     need a short-lived backward iterator per segment.
 *
 * Errors and exit status
 * ----------------------
 *   0    finished (under --first: found, or no such chain in the range),
 *        even if a signal came after; also -h, and --resume of a
 *        checkpoint that is already complete
 *   1    fatal: out of memory; a primesieve error; a failed write of the
 *        chains to stdout; a checkpoint that cannot be read, is not a
 *        checkpoint, describes a different search or has inconsistent
 *        segment data; no worker thread could be started; or a search
 *        that stopped short without a signal
 *   2    bad command line, including an existing checkpoint without
 *        --resume, --end below --start, and --first with --gaps dec/both
 *   130  SIGINT or SIGTERM before the search finished.  After the first
 *        signal the workers finish their current segments, then the final
 *        checkpoint and statistics are written; a second signal exits at
 *        once, leaving the previous checkpoint.
 *
 * Messages go to stderr.  A failed periodic checkpoint is reported and the
 * run continues.  Running out of memory (a worker's window included) and a
 * primesieve error stop the run through die_now(); a failed write to
 * stdout stops it through check_stdout(), before any checkpoint can count
 * the lost chains.  None of them leaves a segment counted as searched
 * without being searched.
 *
 * Building
 * --------
 * Build (see README.md):
 *   cc -O3 -pthread gapchain_ps.c $(pkg-config --cflags --libs primesieve) \
 *      -o gapchain_ps
 * or, against a static primesieve:
 *   cc -O3 -pthread -I<primesieve>/include gapchain_ps.c \
 *      -L<primesieve> -lprimesieve -lstdc++ -o gapchain_ps
 *
 * On Linux add -lm to either line: glibc keeps sqrtl() in libm.  "make
 * gapchain_ps" does all of this: it adds -Wall -Wextra and -march=native (or
 * -mcpu=native), finds primesieve through pkg-config, then Homebrew's
 * prefix, then the compiler's default paths, and links -lm.  -lstdc++ is
 * needed only with a static primesieve, a C++ library behind a C API.  The
 * code uses primesieve's C iterator API; primesieve_jump_to() appeared in
 * primesieve 11, and README.md reports testing against 12.14.
 */

/*
 * Feature-test macro; it must come before the system headers.  On glibc it
 * makes every POSIX and GNU declaration visible (sigaction, nanosleep,
 * clock_gettime, fsync, getopt_long, ...) whatever -std= is in force.
 * Apple's headers do not consult it.
 */
#define _GNU_SOURCE
#include <ctype.h>
#include <errno.h>
#include <getopt.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <signal.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

/*
 * primesieve's C API.  Only the iterator is used: primesieve_init(),
 * primesieve_jump_to(), primesieve_next_prime(), primesieve_prev_prime()
 * and primesieve_free_iterator().
 */
#include <primesieve.h>

/*
 * SEG_MIN, SEG_MAX  smallest and largest segment size main() picks, in
 *                   integers (candidate heads) per segment: 2^24 =
 *                   16,777,216 and 2^32 = 4,294,967,296.  A resumed run
 *                   uses the size its checkpoint records instead, whatever
 *                   it is.
 * EXTRA             how many primes the window holds beyond --length:
 *                   W = k + EXTRA.  A chain is followed for at most W
 *                   primes, so lengths k .. k+EXTRA are told apart and a
 *                   chain of W primes is flagged "+".  EXTRA is also the
 *                   size of the DEC look-back ring, the most a decreasing
 *                   chain can be extended in front of its k-prime pattern.
 * NBUCKET           histogram buckets per shape: bucket b counts chains of
 *                   length k+b, and the last one (b = EXTRA, length W) is
 *                   the "+" bucket.
 * CKPT_MAGIC        first line of a checkpoint file; read_checkpoint()
 *                   accepts any line that begins with this text.
 * NO_SEG            "no segment" (UINT64_MAX): g_best_seg while there is no
 *                   --first candidate, and read_checkpoint()'s marker for a
 *                   file without a "done" line.
 */
#define SEG_MIN (1ULL << 24)
#define SEG_MAX (1ULL << 32)
#define EXTRA 8
#define NBUCKET (EXTRA + 1)          /* reportable lengths are k .. k+EXTRA */
#define CKPT_MAGIC "gapchain_ps-checkpoint 1"
#define NO_SEG UINT64_MAX

/*
 * Search parameters.  main() sets them before any worker starts (resume may
 * replace g_segsize and g_nseg); after that only g_next_seg changes.
 *
 *   g_lo        lowest chain head searched: --start, raised to at least 3
 *   g_hi        highest chain head searched, inclusive: --end
 *   g_scanoff   W*(W-1), how far past a segment's last head the forward
 *               iterator's stop hint reaches.  A W-prime increasing chain
 *               from p ends at p + W(W-1), the longest the window can
 *               measure.  primesieve keeps going past a hint when asked for
 *               more primes, so this affects only speed, never results.
 *   g_segsize   heads per segment (see SEG_MIN and SEG_MAX)
 *   g_nseg      number of segments, (g_hi - g_lo) / g_segsize + 1; the last
 *               one may be shorter
 *   g_next_seg  next segment index to hand out.  Workers claim segments
 *               with an atomic fetch-and-add, so each index goes out once
 *               and in increasing order; it overshoots g_nseg by at most one
 *               per thread.  A resume starts it at the checkpoint's "done".
 *   g_k         --length: the fewest primes a reported chain has, 2 .. 1000
 *   g_W         window size in primes, g_k + EXTRA
 *   g_progress  repaint a progress line in place: stderr is a terminal and
 *               -q was not given
 *   g_quiet     -q: no progress output at all (neither the repainted line
 *               nor the once-a-minute line); other stderr messages remain
 *   g_first     --first: find only the smallest qualifying chain
 */
static uint64_t g_lo, g_hi, g_scanoff, g_segsize, g_nseg, g_next_seg;
static int g_k, g_W;
static int g_progress, g_quiet, g_first;

/*
 * --gaps: INC is gaps 2, 4, 6, ... (A016045); DEC is the mirror image,
 * ..., 6, 4, 2 (A263049).  A DEC chain is found by its exact L-prime pattern
 * and extended backwards, since the pattern ends every chain it is part of.
 *
 * INC (0) and DEC (1) index g_on[], g_found[], g_hist[] and the per-segment
 * histograms.  g_on[d] is nonzero when shape d is searched: inc alone by
 * default, set by -g/--gaps inc|dec|both, and read-only once workers run.
 * At least one of the two is always on.
 */
enum { INC, DEC };
static int g_on[2] = { 1, 0 };

/*
 * Completion bookkeeping.  g_frontier counts the leading segments that are
 * done; g_hist/g_found cover those segments only.  A segment that finishes
 * early parks its histogram in g_pend until the frontier reaches it.
 *
 *   g_lock        guards everything in this block and the --first candidate
 *                 below.  It is held only briefly and never together with
 *                 g_out, so the two locks cannot deadlock.
 *   g_frontier    segments 0 .. g_frontier-1 are all fully scanned, in this
 *                 run or an earlier one; it never passes a --first segment
 *                 that was cut short.  Only seg_complete() advances it; a
 *                 resume starts it at the checkpoint's "done".
 *   g_found[d]    chains of shape d (INC or DEC) in those segments: the sum
 *                 of g_hist[d][], as long as the checkpoint it may have been
 *                 loaded from was consistent
 *   g_hist[d][b]  chains of shape d and length g_k+b in those segments; the
 *                 last bucket holds the chains that filled the window
 *   struct pend   a segment finished ahead of the frontier: its index (seg)
 *                 and its histogram (hist, laid out like g_hist)
 *   g_pend        unordered array of those parked segments, realloc'd by
 *                 doubling from 32 entries; g_npend entries are in use and
 *                 g_cpend allocated.  Freed at the end of main().
 */
static pthread_mutex_t g_lock = PTHREAD_MUTEX_INITIALIZER;
static uint64_t g_frontier, g_found[2], g_hist[2][NBUCKET];
struct pend { uint64_t seg, hist[2][NBUCKET]; };
static struct pend *g_pend;
static size_t g_npend, g_cpend;

/*
 * --first: best candidate so far.  g_best_seg is read lock-free by workers.
 *
 *   g_best_seg    segment index of the best candidate, NO_SEG until there is
 *                 one.  Only record_candidate() writes it, under g_lock and
 *                 with an atomic release store, and it only ever decreases.
 *                 Workers poll it with acquire loads to learn whether their
 *                 segment can still win.
 *   g_best_chain  the candidate's members, smallest first; g_W entries,
 *                 allocated by main() whether or not --first is given
 *   g_best_len    number of primes in g_best_chain, g_k .. g_W
 *
 * The chain and its length are read only after every worker has been
 * joined.  None of this is saved in the checkpoint (see the file header).
 */
static uint64_t g_best_seg = NO_SEG;
static uint64_t *g_best_chain;
static int g_best_len;

/*
 *   g_out     serializes output: each chain line on stdout, the status
 *             lines on stderr (note(), show_progress()) and the stdout flush
 *             in write_checkpoint(), so lines never mix mid-line
 *   g_stop    set to 1 by the first SIGINT or SIGTERM (on_signal()).
 *             Workers then claim no more segments and monitor() returns.
 *             It is a volatile sig_atomic_t, not a C11 atomic; the workers
 *             read it with plain loads.
 *   g_active  number of workers still running, accessed atomically.  main()
 *             sets it to the thread count before starting them, each worker
 *             decrements it as it exits, and monitor() returns at 0.
 */
static pthread_mutex_t g_out = PTHREAD_MUTEX_INITIALIZER;
/* columns the status line may cover: the longest one printed so far (at
   least 78); note() and main blank this many.  Guarded by g_out */
static int g_proglen = 78;
static volatile sig_atomic_t g_stop;
static int g_active;

/*
 *   g_ckfile  -c/--checkpoint path; NULL when not checkpointing
 *   g_cktmp   g_ckfile with ".tmp" appended (malloc'd by main()); each
 *             checkpoint is written there, fsynced and renamed over g_ckfile
 *   g_ckint   -i/--interval: seconds between checkpoints; 0 = only at exit
 *   g_t0      now_s() when this run's search started; elapsed time, rate
 *             and ETA are measured from it
 *   g_base    see below; with g_t0 it makes the rate cover only the
 *             segments this run completed, not those inherited on resume
 */
static const char *g_ckfile;
static char *g_cktmp;
static unsigned g_ckint = 60;
static double g_t0;
static uint64_t g_base;              /* frontier we started this run from */

/*
 * now_s -- the CLOCK_MONOTONIC time in seconds.
 *
 * Used for elapsed time, rates, the ETA and monitor()'s timers.  The
 * monotonic clock does not jump when the wall clock is set.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   Seconds since an arbitrary fixed point, as a double.
 * Side effects:
 *   None.
 * Failure modes:
 *   clock_gettime()'s result is not checked; if it failed, ts would be
 *   uninitialized and the value garbage.  CLOCK_MONOTONIC is available on
 *   Linux and on macOS 10.12 and later.
 * Thread safety:
 *   Safe from any thread.
 */
static double now_s(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + (double)ts.tv_nsec * 1e-9;
}

/*
 * note -- print a printf-style message on stderr without mangling the
 * progress line.
 *
 * stderr message that does not leave half a progress line behind: when the
 * progress line is being repainted in place (g_progress), the current
 * terminal line is blanked first ("\r", 78 spaces, "\r") so the message
 * starts in column 0, and monitor() repaints the progress line below it on
 * its next tick.  Used for the --first "candidate:" lines, checkpoint I/O
 * errors and the interrupt notice.  -q does not silence it.
 *
 * Inputs:
 *   fmt, ...  printf format and arguments.  The message should end in "\n";
 *             otherwise the next repaint of the progress line overwrites it.
 * Outputs:
 *   None.
 * Side effects:
 *   Writes to stderr and flushes it, holding g_out.
 * Failure modes:
 *   Write errors on stderr are ignored.  It blanks g_proglen columns, the
 *   longest status line so far, so no tail of one stays visible.
 * Thread safety:
 *   Callable from any thread that does not already hold g_out (the mutex is
 *   not recursive).  Not async-signal-safe; never called from on_signal().
 */
static void note(const char *fmt, ...)
{
    va_list ap;

    pthread_mutex_lock(&g_out);
    if (g_progress)
        fprintf(stderr, "\r%*s\r", g_proglen, "");
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fflush(stderr);
    pthread_mutex_unlock(&g_out);
}

/*
 * die_now -- flush the chains printed so far, say why, and end the program.
 *
 * For failures the search cannot go on after: memory running out, or
 * primesieve failing.  No new checkpoint is written, so the last one
 * stands and a resume repeats the work since.
 *
 * Inputs:
 *   why      the reason, for "gapchain_ps: WHY; stopping"
 * Outputs:
 *   None; it does not return.
 * Side effects:
 *   Flushes stdout under g_out; prints the reason on stderr; ends the
 *   process with _exit(1), which stops every other thread where it is.
 * Failure modes:
 *   None of its own: it allocates nothing.
 * Thread safety:
 *   Any thread that does not hold g_out.  seg_complete calls it with
 *   g_lock held; nothing takes g_lock inside g_out, so that is safe.
 */
static __attribute__((noreturn)) void die_now(const char *why)
{
    pthread_mutex_lock(&g_out);
    fflush(stdout);
    pthread_mutex_unlock(&g_out);
    note("gapchain_ps: %s; stopping\n", why);
    _exit(1);
}

/*
 * check_stdout -- flush the chains, and stop the program if writing them
 * has failed.
 *
 * A write error on stdout (a full disk, say) means chain lines may be lost,
 * so the search cannot go on, and no checkpoint may count the segments
 * whose chains were lost.  write_checkpoint() calls this before it writes
 * the file, and main() before and after the summary.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None; it returns only if every write so far succeeded.
 * Side effects:
 *   Flushes stdout under g_out.  On an error: says why on stderr and ends
 *   the process with _exit(1), leaving the last checkpoint as it was.
 * Failure modes:
 *   The reason shown is the flush's own error; an earlier write error
 *   (ferror) is reported without one.  A closed pipe usually ends the
 *   process with SIGPIPE first.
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
        note("gapchain_ps: writing the chains to standard output failed%s%s; "
             "stopping\n", err ? ": " : "", err ? strerror(err) : "");
        _exit(1);
    }
}

/*
 * fmt_dur -- format a duration in seconds as HH:MM:SS, or as DdHH:MM:SS
 * from one day up.
 *
 * Whole seconds; the fraction is truncated.  A day or more gets a day count
 * in front, e.g. "2d03:04:05".  A negative or NaN value (show_progress()
 * passes -1 for "no ETA yet") or one above 3.0e8 s, about 9.5 years, prints
 * as "--:--:--".
 *
 * Inputs:
 *   buf, n  destination buffer and its size (callers pass 32 bytes; the
 *           longest result, "3472d23:59:59", is 13 characters)
 *   s       duration in seconds
 * Outputs:
 *   NUL-terminated text in buf, truncated to fit n.
 * Side effects:
 *   None.
 * Failure modes:
 *   None; out-of-range input prints as "--:--:--".
 * Thread safety:
 *   Reentrant.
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
 * fmt_rate -- format a per-second rate with a K/M/G/T/P suffix.
 *
 * Divides by 1000 until the value is below 1000 or the suffix has reached
 * P, then prints two decimals and "/s": 1.565e10 becomes "15.65G/s".
 * show_progress() uses it for integers scanned per second.
 *
 * Inputs:
 *   buf, n  destination buffer and its size
 *   v       the rate; expected to be >= 0
 * Outputs:
 *   NUL-terminated text in buf, truncated to fit n.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.  From 1e18 up the value keeps the P suffix and grows more digits.
 * Thread safety:
 *   Reentrant (the suffix table is read-only).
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
 * parse_u64 -- parse a --start or --end value.
 *
 * Accepts plain digits, e notation (1e14, 2.5e15), a K/M/B/G/T/P suffix, and
 * ,/_/space as digit separators.  Digit-only strings go through integer
 * arithmetic so nothing is lost above 2^53, where long double is only a
 * double on some platforms.
 *
 * The separators are dropped wherever they occur, not only between digits,
 * so "1,5" is 15.  Every other form goes through strtold(): a decimal
 * number with an optional exponent, then at most one suffix letter in
 * either case (K = 1e3, M = 1e6, B or G = 1e9, T = 1e12, P = 1e15).  The
 * result is rounded to the nearest integer, so these forms are exact only
 * while the value fits the long double mantissa.  Called by main() for -s
 * and -e.
 *
 * Inputs:
 *   arg  the option text, NUL-terminated
 *   out  where to store the value
 * Outputs:
 *   0 with *out set on success; -1 on any error, *out untouched.
 * Side effects:
 *   Sets errno to 0 before strtold(), which may set it again; errno is not
 *   examined afterwards.
 * Failure modes:
 *   Returns -1 for: nothing left after removing separators; more than 127
 *   characters left; a digit string above 18,440,000,000,000,000,000 (one
 *   too big for 64 bits is caught by the overflow check before it can
 *   wrap); a first character other than a digit or '.' (signs,
 *   "inf", "nan"); nothing strtold() can parse; an infinite result; an
 *   unknown suffix or anything after the suffix ("1KB", "1e"); and a value
 *   above 1.844e19.  A value that underflows, such as 1e-5000, comes out as
 *   0.  Hexadecimal is refused: any x in the text ("0x10", "0x1p4") gives
 *   -1, since strtold() would read C99 hex floats.
 * Thread safety:
 *   Reentrant (errno is per thread).
 */
static int parse_u64(const char *arg, uint64_t *out)
{
    char buf[128];
    size_t n = 0;

    /*
     * Copy arg without the separators.  The last byte is kept for the NUL,
     * so a string that does not fit is rejected rather than truncated.
     */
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

    /* digits only: exact integer arithmetic */
    size_t digits = strspn(buf, "0123456789");
    if (digits && !buf[digits]) {
        uint64_t v = 0;
        for (size_t i = 0; i < digits; i++) {
            unsigned d = (unsigned)(buf[i] - '0');
            /* v*10 + d would exceed UINT64_MAX */
            if (v > (UINT64_MAX - d) / 10)
                return -1;
            v = v * 10 + d;
        }
        if (v > 18440000000000000000ULL)    /* same cap as below */
            return -1;
        *out = v;
        return 0;
    }

    /*
     * Only a string that starts with a digit or '.' goes on to strtold().
     * That keeps out inf, nan, signs and leading whitespace other than the
     * dropped spaces.  Hexadecimal ("0x10", "0x1p4") starts with a digit,
     * so an x anywhere is refused too.
     */
    if ((!digits && buf[0] != '.') || strpbrk(buf, "xX"))
        return -1;

    /*
     * errno is cleared but never read: an overflow shows up as an infinite
     * result, and an underflow quietly yields 0.  v < 0 cannot happen after
     * the check above; it is a second guard.
     */
    char *end;
    errno = 0;
    long double v = strtold(buf, &end);
    if (end == buf || !isfinite((double)v) || v < 0.0L)
        return -1;

    /* at most one suffix letter, in either case, and nothing after it */
    long double mul = 1.0L;
    if (*end) {
        switch (toupper((unsigned char)*end)) {
        case 'K': mul = 1e3L;  break;
        case 'M': mul = 1e6L;  break;
        case 'B':
        case 'G': mul = 1e9L;  break;
        case 'T': mul = 1e12L; break;
        case 'P': mul = 1e15L; break;
        default:  return -1;
        }
        if (*++end)
            return -1;
    }
    /*
     * Same cap as the digit path, just under 2^64 (see the file header,
     * "Limits").  Adding 0.5 and truncating rounds to nearest; r is below
     * 2^64 here, so the conversion is defined.
     */
    long double r = v * mul;
    if (r > 1.844e19L)
        return -1;
    *out = (uint64_t)(r + 0.5L);
    return 0;
}

/*
 * seg_complete -- record a fully scanned segment and advance the frontier.
 *
 * A worker calls this after scanning every head of segment seg; an
 * abandoned --first segment never gets here.  The segment's histogram is
 * appended to g_pend.  Then, as long as g_pend holds the segment at the
 * frontier, that entry is folded into g_hist and g_found, removed, and the
 * frontier moves up by one.  Segments that finish out of order thus wait in
 * g_pend, and g_hist/g_found always cover exactly segments 0 ..
 * g_frontier-1, the consistent prefix a checkpoint records.
 *
 * Inputs:
 *   seg   index of the finished segment, at or above g_frontier and below
 *         g_nseg; each index is reported at most once (each is claimed once)
 *   hist  the segment's counts: hist[d][b] chains of shape d (INC or DEC)
 *         and length g_k+b
 * Outputs:
 *   None.
 * Side effects:
 *   Appends to g_pend (may realloc it) and updates g_npend, g_cpend,
 *   g_hist, g_found and g_frontier.
 * Failure modes:
 *   If g_pend cannot grow, die_now() flushes stdout, says "out of memory
 *   tracking segments" and ends the process at once: no checkpoint is
 *   written, so the last one on disk stays valid and a resume redoes that
 *   work.  A
 *   seg below the frontier or reported twice would stay in g_pend forever
 *   and never be counted.
 * Thread safety:
 *   Called by worker threads; holds g_lock for the whole update.
 */
static void seg_complete(uint64_t seg, uint64_t (*hist)[NBUCKET])
{
    pthread_mutex_lock(&g_lock);

    /* grow the pending list, doubling from 32 entries */
    if (g_npend == g_cpend) {
        size_t c = g_cpend ? g_cpend * 2 : 32;
        struct pend *p = realloc(g_pend, c * sizeof *p);
        if (!p)
            die_now("out of memory tracking segments");
        g_pend = p;
        g_cpend = c;
    }
    g_pend[g_npend].seg = seg;
    memcpy(g_pend[g_npend].hist, hist, sizeof g_pend[g_npend].hist);
    g_npend++;

    /*
     * Fold in every parked segment that now extends the prefix.  The list
     * is unordered (removal moves the last entry into the hole), so after
     * each move the search starts over; the cost grows with the number of
     * parked segments, which stays small unless one segment lags far
     * behind the rest.
     */
    for (int moved = 1; moved; ) {
        moved = 0;
        for (size_t i = 0; i < g_npend; i++) {
            if (g_pend[i].seg != g_frontier)
                continue;
            for (int d = 0; d < 2; d++)
                for (int b = 0; b < NBUCKET; b++) {
                    g_hist[d][b] += g_pend[i].hist[d][b];
                    g_found[d] += g_pend[i].hist[d][b];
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
 * record_candidate -- offer a --first hit and keep it if it is the lowest.
 *
 * --first: remember this chain if it beats the current best.  A worker scans
 * its segment in increasing order, so its first hit is that segment's minimum
 * and lower segment index always wins.
 *
 * Comparing segment indices is enough because segments are disjoint and
 * ordered, and each is scanned by one worker that stops at its first hit,
 * so two candidates never come from the same segment.  Length plays no
 * part: a longer chain further up loses to any qualifying chain below it.
 * A kept candidate's members are copied out of the worker's ring buffer,
 * and "candidate: P (length L, segment S)" goes to stderr, followed by
 * "; finishing earlier segments" when some lower segment has not yet been
 * folded into the frontier, i.e. the result may still be beaten.
 *
 * Inputs:
 *   seg   index of the segment the chain was found in
 *   win   the worker's ring buffer of W consecutive primes
 *   head  index in win of the chain's first prime
 *   len   chain length in primes, g_k .. W
 *   W     ring size (g_W)
 * Outputs:
 *   None.
 * Side effects:
 *   May update g_best_chain, g_best_len and g_best_seg; prints the
 *   announcement through note().
 * Failure modes:
 *   None.
 * Thread safety:
 *   Called by worker threads.  Holds g_lock for the comparison and update,
 *   and releases it before note() takes g_out.  Since the announcement is
 *   printed after the lock is dropped, two racing candidates' lines can
 *   appear in the reverse of the order they were recorded in.
 */
static void record_candidate(uint64_t seg, const uint64_t *win, int head,
                             int len, int W)
{
    uint64_t frontier;
    int better;

    pthread_mutex_lock(&g_lock);
    better = seg < g_best_seg;
    frontier = g_frontier;
    if (better) {
        /* copy the chain out of the ring buffer, wrapping at W */
        for (int j = 0, q = head; j < len; j++, q = q + 1 == W ? 0 : q + 1)
            g_best_chain[j] = win[q];
        g_best_len = len;
        /*
         * An atomic store (release) because workers poll g_best_seg without
         * the lock (acquire loads in worker()).
         */
        __atomic_store_n(&g_best_seg, seg, __ATOMIC_RELEASE);
    }
    pthread_mutex_unlock(&g_lock);

    /*
     * The candidate's own segment never completes, so the frontier is at or
     * below seg; strictly below means lower segments are still unsettled.
     */
    if (better)
        note("candidate: %" PRIu64 " (length %d, segment %" PRIu64 ")%s\n",
             win[head], len, seg,
             seg > frontier ? "; finishing earlier segments" : "");
}

/*
 * worker -- search thread: claim segments in order and scan them for chains.
 *
 * Loops until no segment is left, a signal has set g_stop, or (--first) a
 * candidate exists, since every segment still unclaimed lies above it.  For
 * each segment s it:
 *
 *   1. points a primesieve iterator at seg_lo and fills the ring buffer
 *      win[] with the first W primes >= seg_lo;
 *   2. for DEC, seeds the look-back ring back[] with the EXTRA primes below
 *      seg_lo, from a second, backward iterator;
 *   3. for each prime p = win[head] <= seg_hi: counts the gaps 2, 4, 6, ...
 *      forward from p (INC), tests the exact decreasing k-prime pattern from
 *      p and extends it backwards (DEC), prints and counts each chain found,
 *      then replaces p in the window with the next prime and moves head on;
 *   4. hands the segment's histogram to seg_complete(), unless the scan was
 *      abandoned (--first).
 *
 * Under --first nothing is printed or counted here: the first hit in the
 * segment goes to record_candidate() and ends the scan, and every 1024
 * primes the worker checks whether a lower segment already has a candidate,
 * in which case nothing here can win and the segment is abandoned.  Neither
 * kind of cut-short segment is passed to seg_complete(), so the frontier
 * (and with it the checkpoint) stops below it.
 *
 * Inputs:
 *   arg  unused (pthread start-routine signature)
 * Outputs:
 *   Returns NULL.  Results go to stdout, to the totals via seg_complete()
 *   and to the --first candidate via record_candidate().
 * Side effects:
 *   Allocates the W-entry window (freed on exit) and one or two primesieve
 *   iterators per segment (freed after it); advances g_next_seg; prints
 *   chain lines on stdout; decrements g_active as it exits.
 * Failure modes:
 *   - If the window cannot be allocated, die_now() ends the program with
 *     a message.
 *   - On an error, primesieve prints a message and returns PRIMESIEVE_ERROR
 *     (UINT64_MAX), for any error (primesieve.h).  Every prime read is
 *     checked for it, and die_now() ends the program, so a segment is never
 *     completed from a scan that ended early.  Within the accepted range
 *     the 2^64 limit cannot be reached, so only an internal error would.
 *   - Write errors on stdout are found by check_stdout(), which
 *     write_checkpoint() and main() call.
 *   - g_stop is only checked between segments, so after a signal each
 *     worker first finishes the segment it is on.
 * Thread safety:
 *   One instance per thread started by main().  The search parameters are
 *   read without locks (they are set before the threads start); g_next_seg,
 *   g_best_seg and g_active are accessed atomically; chain lines are
 *   printed under g_out; seg_complete() and record_candidate() take g_lock.
 *   SIGINT and SIGTERM are blocked in these threads (see main()), so their
 *   stdio is never interrupted by the handler.
 */
static void *worker(void *arg)
{
    (void)arg;
    const int W = g_W;
    /*
     * win[] is a ring buffer of W consecutive primes in increasing order,
     * starting at win[head], the prime under test, and wrapping at W.
     */
    uint64_t *win = malloc((size_t)W * sizeof *win);
    uint64_t back[EXTRA];            /* DEC: the primes just before the head */
    if (!win)
        die_now("out of memory for a worker's window");

    while (!g_stop) {
        /*
         * Segments are handed out in ascending order, so once a candidate
         * exists every segment we could still claim lies above it.
         */
        if (g_first && __atomic_load_n(&g_best_seg, __ATOMIC_ACQUIRE) != NO_SEG)
            break;

        /*
         * Claim segment s.  The fetch-and-add hands each index out exactly
         * once, in increasing order.  A claim past the last segment ends
         * this thread's loop.
         */
        uint64_t s = __atomic_fetch_add(&g_next_seg, 1, __ATOMIC_RELAXED);
        if (s >= g_nseg)
            break;

        /*
         * The heads this segment owns: [seg_lo, seg_hi], clipped to g_hi in
         * the last segment.  s < g_nseg keeps seg_lo <= g_hi, and g_hi <=
         * 1.844e19 keeps seg_lo + g_segsize from overflowing.
         */
        uint64_t seg_lo = g_lo + s * g_segsize;
        uint64_t seg_hi = seg_lo + g_segsize - 1;
        if (seg_hi > g_hi)
            seg_hi = g_hi;

        /*
         * hist     this segment's chain counts, merged by seg_complete()
         * tick     --first: primes scanned, for the abandon check
         * aborted  --first: the scan was cut short; keep the segment out of
         *          the frontier
         * bpos     DEC: index in back[] of the prime just before the head
         */
        uint64_t hist[2][NBUCKET] = { { 0 } };
        unsigned tick = 0;
        int aborted = 0, bpos = 0;

        /*
         * Forward iterator from the first prime >= seg_lo (jump_to includes
         * its start).  The stop hint covers the longest chain the window can
         * measure from seg_hi; it is only a hint, and the scan reads on past
         * it whenever the W-1 primes after the last head lie beyond it.
         */
        primesieve_iterator it;
        primesieve_init(&it);
        primesieve_jump_to(&it, seg_lo, seg_hi + g_scanoff);

        /* fill the window: win[0] is the first head, so head starts at 0.
           primesieve reports an error (it has printed why) as
           PRIMESIEVE_ERROR, which must never pass for a prime */
        for (int i = 0; i < W; i++)
            if ((win[i] = primesieve_next_prime(&it)) == PRIMESIEVE_ERROR)
                die_now("primesieve failed");

        /*
         * back[(bpos - j) mod EXTRA] is the j-th prime before the head, 0 if
         * there is none; seeded here with the primes below the segment.
         *
         * j counts from 0, the prime immediately before the head.  The
         * backward iterator starts at seg_lo - 1, which leaves out seg_lo
         * itself (it may be the first head); g_lo >= 3 keeps that from
         * underflowing.  primesieve_prev_prime() returns 0 once it runs
         * below 2, which supplies the zeros at the bottom of the range.
         * With bpos = 0 the j-th prime below lands in back[(EXTRA - j) %
         * EXTRA]: back[0], back[EXTRA-1], back[EXTRA-2], ...
         */
        if (g_on[DEC]) {
            primesieve_iterator bi;
            primesieve_init(&bi);
            primesieve_jump_to(&bi, seg_lo - 1, 0);
            for (int j = 0; j < EXTRA; j++)
                if ((back[(EXTRA - j) % EXTRA] = primesieve_prev_prime(&bi)) ==
                        PRIMESIEVE_ERROR)
                    die_now("primesieve failed");
            primesieve_free_iterator(&bi);
        }

        /*
         * Test every prime p in [seg_lo, seg_hi] as a head.  The loop stops
         * at the first prime above seg_hi; that prime and the W-1 after it
         * have been read but are not tested here, since they lie above this
         * segment.
         */
        int head = 0;
        while (win[head] <= seg_hi) {
            uint64_t p = win[head];

            /*
             * someone found a hit below us: nothing here can win any more
             * (checked once every 1024 primes, not on every one)
             */
            if (g_first && !(++tick & 0x3FF) &&
                __atomic_load_n(&g_best_seg, __ATOMIC_ACQUIRE) < s) {
                aborted = 1;
                break;
            }

            /*
             * INC: len = 1 + the number of leading gaps that match 2, 4,
             * 6, ...; gap j, between members j-1 and j (member 0 is p),
             * must be 2j.  The window caps len at W, and len == W means the
             * chain filled the window and may be longer.  A prime inside a
             * chain fails at j = 1, because its next gap is at least 4.  The
             * window is increasing, so the unsigned difference is the gap.
             */
            int len = 1, i = head;
            for (int j = 1; g_on[INC] && j < W; j++) {
                int nx = i + 1 == W ? 0 : i + 1;
                if (win[nx] - win[i] != (uint64_t)(2 * j))
                    break;
                len++;
                i = nx;
            }

            /*
             * A qualifying INC chain.  Under --first, the first hit is the
             * segment's minimum (the scan goes upwards), so offer it and
             * stop.  Otherwise count it and print the line "[inc ]LEN: p
             * ...", with the "inc " prefix only when DEC is searched too and
             * " +" when the chain filled the window.
             */
            if (g_on[INC] && len >= g_k) {
                if (g_first) {
                    record_candidate(s, win, head, len, W);
                    aborted = 1;      /* rest of this segment is above p */
                    break;
                }
                hist[INC][len - g_k]++;
                pthread_mutex_lock(&g_out);
                printf("%s%2d: %" PRIu64, g_on[DEC] ? "inc " : "", len, p);
                int q = head;
                for (int j = 1; j < len; j++) {
                    q = q + 1 == W ? 0 : q + 1;
                    printf(" %" PRIu64, win[q]);
                }
                if (len == W)
                    fputs(" +", stdout);
                putchar('\n');
                pthread_mutex_unlock(&g_out);
            }

            if (g_on[DEC]) {
                /*
                 * the exact pattern from p: gaps 2(L-1), ..., 4, 2
                 *
                 * L is g_k here: gap j (j = 1 .. L-1) must be 2(L-j).  The
                 * pattern ends every decreasing chain that contains it, so
                 * each chain is found exactly once, from its tail, and p,
                 * not the chain's first prime, is what decides which
                 * segment (and which --start .. --end range) reports it.
                 */
                int ok = 1;
                i = head;
                for (int j = 1; ok && j < g_k; j++) {
                    int nx = i + 1 == W ? 0 : i + 1;
                    ok = win[nx] - win[i] == 2 * (uint64_t)(g_k - j);
                    i = nx;
                }
                if (ok) {
                    /*
                     * Extend backwards.  The chain of dl primes from h
                     * starts with a gap of 2(dl-1); it grows by one when
                     * the prime before h is exactly 2*dl below it.  At most
                     * EXTRA steps, so dl <= W; a 0 in back[] (nothing below
                     * 2) also stops it.  h may end up in the previous
                     * segment or below --start.
                     */
                    uint64_t h = p;
                    int dl = g_k;
                    for (int j = 0; j < EXTRA; j++) {
                        uint64_t pb = back[(bpos - j + EXTRA) % EXTRA];
                        if (!pb || h - pb != 2 * (uint64_t)dl)
                            break;
                        h = pb;
                        dl++;
                    }
                    /*
                     * Print the whole chain from h; member m is
                     * h + m(2*dl-1-m), computed rather than read back from
                     * back[] and win[].  " +" when the extension used up
                     * all EXTRA steps: there may be more primes in front.
                     */
                    hist[DEC][dl - g_k]++;
                    pthread_mutex_lock(&g_out);
                    printf("dec %2d: %" PRIu64, dl, h);
                    for (int m = 1; m < dl; m++)
                        printf(" %" PRIu64,
                               h + (uint64_t)m * (uint64_t)(2 * dl - 1 - m));
                    if (dl == W)
                        fputs(" +", stdout);
                    putchar('\n');
                    pthread_mutex_unlock(&g_out);
                }
                /* p is the prime just before the next head */
                bpos = (bpos + 1) % EXTRA;
                back[bpos] = p;
            }

            /*
             * Slide the window: p's slot (the oldest) takes the next prime
             * from the iterator, and head moves on to p's successor.
             */
            if ((win[head] = primesieve_next_prime(&it)) == PRIMESIEVE_ERROR)
                die_now("primesieve failed");
            head = head + 1 == W ? 0 : head + 1;
        }
        primesieve_free_iterator(&it);

        /* only a fully scanned segment may advance the checkpoint frontier */
        if (!aborted)
            seg_complete(s, hist);
    }

    /* tell monitor() this thread is done */
    free(win);
    __atomic_sub_fetch(&g_active, 1, __ATOMIC_RELEASE);
    return NULL;
}

/*
 * show_progress -- write the progress line on stderr.
 *
 * Fields: percent of segments in the completed prefix (the frontier), the
 * position that prefix has reached (g_lo + frontier * segsize, or g_hi
 * once complete), integers per second over this run, the ETA, the elapsed
 * time, and the chains counted in the prefix, both shapes together.  All
 * of it comes from the frontier, so chains already printed from segments
 * beyond it are not counted yet; the rate is 0 and the ETA "--:--:--"
 * until this run completes its first leading segment; and after a resume
 * the rate and ETA cover only this run's work (g_base, g_t0).
 *
 * Inputs:
 *   newline  0: repaint in place (leading "\r", and trailing spaces to
 *            cover a longer previous line); 1: write a whole line ending in
 *            "\n", the once-a-minute form used when stderr is not a terminal
 * Outputs:
 *   None.
 * Side effects:
 *   Reads g_frontier and g_found under g_lock; writes and flushes stderr
 *   under g_out.
 * Failure modes:
 *   None; stderr write errors are ignored.
 * Thread safety:
 *   Called from monitor() on the main thread.  Takes g_lock and then g_out,
 *   one after the other, never both at once.
 */
static void show_progress(int newline)
{
    uint64_t f, found;
    pthread_mutex_lock(&g_lock);
    f = g_frontier;
    found = g_found[INC] + g_found[DEC];
    pthread_mutex_unlock(&g_lock);

    /* rate: integers in the segments this run completed, per second */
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

    pthread_mutex_lock(&g_out);
    int len = fprintf(stderr,
            "%s%6.2f%%  at %.6g  %s  eta %s  elapsed %s  %" PRIu64 " chains%s",
            newline ? "" : "\r", pct,
            (double)(g_lo + (f < g_nseg ? f * g_segsize : g_hi - g_lo)),
            sr, se, sl, found, newline ? "\n" : "        ");
    if (!newline && len > g_proglen)
        g_proglen = len;
    fflush(stderr);
    pthread_mutex_unlock(&g_out);
}

/*
 * mode_name -- the --gaps setting as text: "inc", "dec" or "both".
 *
 * write_checkpoint() stores it as the "gaps" line; read_checkpoint()
 * compares that line with it and shows both in its mismatch message.
 *
 * Inputs:
 *   None (reads g_on).
 * Outputs:
 *   A string literal.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.  With neither shape on it would say "inc"; main() never allows
 *   that.
 * Thread safety:
 *   Safe from any thread once option parsing is over.
 */
static const char *mode_name(void)
{
    return g_on[INC] && g_on[DEC] ? "both" : g_on[DEC] ? "dec" : "inc";
}

/*
 * write_checkpoint -- save the finished prefix of the search to g_ckfile.
 *
 * Takes a snapshot of the frontier and the totals under g_lock, flushes
 * stdout, then writes the file to g_cktmp, flushes and fsyncs it, and
 * renames it over g_ckfile.  rename() replaces the old checkpoint in one
 * step, so a crash mid-write leaves the previous one intact.  The file is
 * plain text, one "key value" per line:
 *
 *   gapchain_ps-checkpoint 1   CKPT_MAGIC
 *   k K                        --length
 *   lo LO                      --start, after raising it to 3
 *   hi HI                      --end
 *   segsize N                  heads per segment
 *   nseg N                     number of segments
 *   first 0|1                  --first
 *   gaps inc|dec|both          --gaps
 *   done F                     the frontier: segments 0 .. F-1 are finished
 *   found N                    INC chains in those segments, and then
 *   len L N                    how many of them have length L, one line for
 *                              each L = k .. k+EXTRA; both only when INC is
 *                              searched
 *   decfound N, declen L N     the same for DEC, only when DEC is searched
 *
 * Under --first the counts are all zero, since --first counts nothing.
 * monitor() calls this every g_ckint seconds, and main() once more after
 * the workers have exited.
 *
 * Inputs:
 *   None (reads the globals).
 * Outputs:
 *   None.
 * Side effects:
 *   Flushes stdout; creates or truncates g_cktmp, then renames it to
 *   g_ckfile.
 * Failure modes:
 *   A failure to open, flush, fsync, close or rename is reported on stderr
 *   through note(), with the first error's strerror(); the run continues
 *   and the previous checkpoint, if any, stays in place.  The stream is
 *   closed in every case.  If writing stdout has failed, check_stdout()
 *   ends the program before the file is touched.  Only the checkpoint file
 *   is fsynced, not stdout and not the directory; see the comment on the
 *   flush below.
 * Thread safety:
 *   Main thread only (monitor() and the end of main()).  Takes g_lock and
 *   then g_out, one after the other.
 */
static void write_checkpoint(void)
{
    uint64_t frontier, found[2], hist[2][NBUCKET];

    pthread_mutex_lock(&g_lock);
    frontier = g_frontier;
    memcpy(found, g_found, sizeof found);
    memcpy(hist, g_hist, sizeof hist);
    pthread_mutex_unlock(&g_lock);

    /*
     * Sample the frontier first, then flush: everything the checkpoint claims
     * is finished is guaranteed on disk, and the flush can only carry extra
     * output past the frontier, which resume merely repeats.
     *
     * This works because a worker prints a segment's chains before it calls
     * seg_complete(), so every chain of the segments below the sampled
     * frontier is already in stdout's buffer or written out.  "On disk"
     * means handed to the operating system: fflush() does not fsync stdout,
     * so the guarantee covers a crash or kill of this process but not
     * necessarily a power failure or an OS crash.
     */
    check_stdout();             /* stops the program if writing failed */

    FILE *f = fopen(g_cktmp, "w");
    if (!f) {
        note("gapchain_ps: %s: %s\n", g_cktmp, strerror(errno));
        return;
    }
    fprintf(f, "%s\n", CKPT_MAGIC);
    fprintf(f, "k %d\n", g_k);
    fprintf(f, "lo %" PRIu64 "\n", g_lo);
    fprintf(f, "hi %" PRIu64 "\n", g_hi);
    fprintf(f, "segsize %" PRIu64 "\n", g_segsize);
    fprintf(f, "nseg %" PRIu64 "\n", g_nseg);
    fprintf(f, "first %d\n", g_first ? 1 : 0);
    fprintf(f, "gaps %s\n", mode_name());
    fprintf(f, "done %" PRIu64 "\n", frontier);
    /* INC keeps the original line names; DEC's carry a "dec" prefix */
    for (int d = 0; d < 2; d++) {
        const char *pre = d == DEC ? "dec" : "";
        if (!g_on[d])
            continue;
        fprintf(f, "%sfound %" PRIu64 "\n", pre, found[d]);
        for (int b = 0; b < NBUCKET; b++)
            fprintf(f, "%slen %d %" PRIu64 "\n", pre, g_k + b, hist[d][b]);
    }

    /*
     * Make the data durable before the rename publishes it.  The stream
     * is closed even when the flush or the sync failed, and the first
     * error is the one reported.
     */
    int err = fflush(f) ? errno : 0;
    if (fsync(fileno(f)) && !err)
        err = errno;
    if (fclose(f) && !err)
        err = errno;
    if (err) {
        note("gapchain_ps: %s: %s\n", g_cktmp, strerror(err));
        return;
    }
    if (rename(g_cktmp, g_ckfile))
        note("gapchain_ps: %s: %s\n", g_ckfile, strerror(errno));
}

/*
 * read_checkpoint -- load g_ckfile and restore the search state from it.
 *
 * 0 = state loaded, -1 = no such file.  A mismatched checkpoint is fatal.
 *
 * Parses the "key value" lines that write_checkpoint() produces.  Lines it
 * does not recognize are ignored, and for a repeated key the last line
 * wins.  The file needs the magic line and a "done" line, and it must
 * describe the same search as the command line: --length, the range,
 * --first and --gaps must all match.  A file without a "first" or "gaps"
 * line, from an older version, counts as first 0 and gaps inc.  The thread
 * count is not recorded and may differ.  The segment size is taken from the
 * file.  Called by main() for --resume, before any worker starts.
 *
 * Inputs:
 *   None (reads g_ckfile, and g_k, g_lo, g_hi, g_first and g_on to compare).
 * Outputs:
 *   0 when the state was loaded; -1 when g_ckfile does not exist (ENOENT),
 *   in which case --resume starts a fresh run.  On success g_segsize,
 *   g_nseg, g_frontier, g_next_seg (both set to the file's "done"), g_found
 *   and g_hist are set.
 * Side effects:
 *   Opens, reads and closes g_ckfile; may print to stderr and exit.
 * Failure modes:
 *   Prints a message on stderr and exits with status 1 when the file
 *   cannot be opened for any reason but ENOENT; when it has no magic line
 *   or no "done" line ("not a checkpoint file"); when it describes a
 *   different search (both settings are printed); or when its segment data
 *   is inconsistent (segsize 0, nseg not matching the range and segsize, or
 *   done above nseg).  Histogram lines for lengths outside k .. k+EXTRA are
 *   ignored.  The counts are not otherwise checked: "found" is not compared
 *   with the sum of the "len" lines.
 * Thread safety:
 *   Main thread, before any worker starts.
 */
static int read_checkpoint(void)
{
    FILE *f = fopen(g_ckfile, "r");
    if (!f) {
        if (errno == ENOENT)
            return -1;
        fprintf(stderr, "gapchain_ps: %s: %s\n", g_ckfile, strerror(errno));
        exit(1);
    }

    char line[256];
    uint64_t lo = 0, hi = 0, segsize = 0, nseg = 0, done = NO_SEG;
    uint64_t found[2] = { 0 }, hist[2][NBUCKET] = { { 0 } };
    int k = 0, magic = 0, first = 0;   /* pre-0.2 files have no "first" line */
    char gaps[16] = "inc";             /* ... nor "gaps" */

    /*
     * Try each key in turn; the first format that matches takes the line.
     * The keys differ early enough that a line never matches another key's
     * format (e.g. "len" fails "lo %" at its second letter).  The "len" and
     * "declen" lines use k, so they rely on the "k" line coming first, as
     * write_checkpoint() writes it.
     */
    while (fgets(line, sizeof line, f)) {
        uint64_t v;
        int len;
        if (!strncmp(line, CKPT_MAGIC, strlen(CKPT_MAGIC)))
            magic = 1;
        else if (sscanf(line, "k %d", &k) == 1)
            ;
        else if (sscanf(line, "lo %" SCNu64, &lo) == 1)
            ;
        else if (sscanf(line, "hi %" SCNu64, &hi) == 1)
            ;
        else if (sscanf(line, "segsize %" SCNu64, &segsize) == 1)
            ;
        else if (sscanf(line, "nseg %" SCNu64, &nseg) == 1)
            ;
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

    /* a checkpoint at all, and of the same search? */
    if (!magic || done == NO_SEG) {
        fprintf(stderr, "gapchain_ps: %s: not a checkpoint file\n", g_ckfile);
        exit(1);
    }
    if (k != g_k || lo != g_lo || hi != g_hi ||
        first != (g_first ? 1 : 0) || strcmp(gaps, mode_name())) {
        fprintf(stderr,
                "gapchain_ps: %s describes a different search\n"
                "  checkpoint: -l %d -s %" PRIu64 " -e %" PRIu64 " --gaps %s%s\n"
                "  requested:  -l %d -s %" PRIu64 " -e %" PRIu64 " --gaps %s%s\n",
                g_ckfile, k, lo, hi, gaps, first ? " --first" : "",
                g_k, g_lo, g_hi, mode_name(), g_first ? " --first" : "");
        exit(1);
    }

    /*
     * The file's segment size defines what "done" counts, so adopt it even if
     * this binary would pick a different one for a fresh run.
     */
    if (!segsize || nseg != (g_hi - g_lo) / segsize + 1 || done > nseg) {
        fprintf(stderr, "gapchain_ps: %s: inconsistent segment data\n",
                g_ckfile);
        exit(1);
    }
    g_segsize = segsize;
    g_nseg = nseg;

    /* resume: the first segment to hand out is the first unfinished one */
    g_frontier = g_next_seg = done;
    memcpy(g_found, found, sizeof g_found);
    memcpy(g_hist, hist, sizeof g_hist);
    return 0;
}

/*
 * search_done -- whether the run has finished what it set out to do.
 *
 * Without --first, every segment must be complete.  With it, every segment
 * below the candidate's (the answer is then settled), or every segment if
 * there is no candidate.  main() bases the exit status on it.
 *
 * Inputs:
 *   None (reads g_first, g_frontier, g_nseg and g_best_seg).
 * Outputs:
 *   1 if finished, 0 if not.
 * Side effects:
 *   None.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread, after every worker has been joined.
 */
static int search_done(void)
{
    if (!g_first)
        return g_frontier >= g_nseg;
    return g_frontier >= (g_best_seg != NO_SEG ? g_best_seg : g_nseg);
}

/*
 * print_first_result -- final report of a --first run.
 *
 * With a candidate: the winning chain goes to stdout in the usual format
 * ("LEN: p ...", plus " +" if it filled the window), and stderr gets
 * "first chain of length >= K is at P, after searching X% of the range in
 * T".  Without one: "no chain of length >= K in LO..HI" for a run that
 * reached the end, or "stopped at X% of LO..HI with no chain of length >=
 * K yet" for one that did not (a signal, or a failure), plus the resume
 * command when checkpointing.  X%
 * is the share of segments in the finished prefix, which stops below the
 * winner's segment because that one was cut short.
 *
 * A winner is final even when a signal stopped the run.  Every segment
 * below it was claimed before it, and the worker that claims a segment
 * scans it to its first hit or to its end (a signal does not interrupt a
 * segment), abandoning it only for a lower candidate.  A segment below the
 * winner can have neither, so by the time all workers have exited, each
 * one has been scanned in full.  Should the frontier still be below the
 * winner's segment all the same, the winner is reported as "not final
 * yet", with the count of unfinished segments, rather than as the answer.
 *
 * Inputs:
 *   None (reads g_best_seg, g_best_chain, g_best_len, g_frontier, g_nseg,
 *   g_stop, g_t0 and the range).
 * Outputs:
 *   None.
 * Side effects:
 *   Writes to stdout (then flushes it) and to stderr.
 * Failure modes:
 *   Write errors are caught afterwards by main()'s check_stdout().  It
 *   claims "no chain" or "first chain" only for a range searched far
 *   enough (see above).
 * Thread safety:
 *   Main thread, after every worker has been joined, which is why the
 *   shared state is read without locks.
 */
static void print_first_result(void)
{
    uint64_t f = g_frontier;
    double pct = g_nseg ? 100.0 * (double)f / (double)g_nseg : 100.0;
    char el[32];
    fmt_dur(el, sizeof el, now_s() - g_t0);

    if (g_best_seg != NO_SEG) {
        printf("%2d: %" PRIu64, g_best_len, g_best_chain[0]);
        for (int j = 1; j < g_best_len; j++)
            printf(" %" PRIu64, g_best_chain[j]);
        if (g_best_len == g_W)
            fputs(" +", stdout);
        putchar('\n');
        fflush(stdout);

        if (f >= g_best_seg)
            fprintf(stderr, "\nfirst chain of length >= %d is at %" PRIu64
                    ", after searching %.2f%% of the range in %s\n",
                    g_k, g_best_chain[0], pct, el);
        else
            fprintf(stderr, "\ncandidate chain of length >= %d at %" PRIu64
                    " is not final yet: %" PRIu64 " segments below it are "
                    "unfinished\n", g_k, g_best_chain[0], g_best_seg - f);
        if (f < g_best_seg && g_ckfile)
            fprintf(stderr, "resume with: -c %s -r\n", g_ckfile);
        return;
    }

    /* "no chain" only once the whole range has been searched */
    if (f < g_nseg)
        fprintf(stderr, "\nstopped at %.2f%% of %" PRIu64 "..%" PRIu64
                " with no chain of length >= %d yet, %s elapsed\n",
                pct, g_lo, g_hi, g_k, el);
    else
        fprintf(stderr, "\nno chain of length >= %d in %" PRIu64 "..%" PRIu64
                ", %s elapsed\n", g_k, g_lo, g_hi, el);

    if (f < g_nseg && g_ckfile)
        fprintf(stderr, "resume with: -c %s -r\n", g_ckfile);
}

/*
 * print_stats -- final summary on stderr; under --first, the --first
 * verdict instead.
 *
 * Prints "completed" or "stopped at", the percentage and number of segments
 * in the finished prefix, and the elapsed time.  Then, for each searched
 * shape, headed "increasing gaps (A016045):" or "decreasing gaps
 * (A263049):" when DEC is searched, either "no chains found" or the
 * non-empty length buckets with counts and percentages, then the total.
 * The last bucket, length k+EXTRA, is labelled with a "+" and "(filled the
 * window)", since those chains may be longer.  An unfinished run ends with
 * the resume command, or with a hint to use -c.  The counts cover only the
 * finished prefix, and after a resume they include what earlier runs found.
 *
 * Inputs:
 *   None (reads the globals).
 * Outputs:
 *   None.
 * Side effects:
 *   Writes to stderr; under --first, also to stdout (print_first_result()).
 * Failure modes:
 *   None; write errors are ignored.
 * Thread safety:
 *   Main thread, after the workers have been joined or before any started
 *   (main()'s "already complete" path).  Takes g_lock for the snapshot.
 */
static void print_stats(void)
{
    uint64_t f, found[2], hist[2][NBUCKET];

    if (g_first) {
        print_first_result();
        return;
    }

    pthread_mutex_lock(&g_lock);
    f = g_frontier;
    memcpy(found, g_found, sizeof found);
    memcpy(hist, g_hist, sizeof hist);
    pthread_mutex_unlock(&g_lock);

    double pct = g_nseg ? 100.0 * (double)f / (double)g_nseg : 100.0;
    char el[32];
    fmt_dur(el, sizeof el, now_s() - g_t0);

    fprintf(stderr, "\n%s %.2f%% of %" PRIu64 "..%" PRIu64
            " (%" PRIu64 "/%" PRIu64 " segments), %s elapsed\n",
            f >= g_nseg ? "completed" : "stopped at", pct, g_lo, g_hi,
            f, g_nseg, el);

    for (int d = 0; d < 2; d++) {
        if (!g_on[d])
            continue;
        /* headings only when DEC is searched; inc-only output has none */
        if (g_on[DEC])
            fprintf(stderr, "%s gaps (%s):\n",
                    d == INC ? "increasing" : "decreasing",
                    d == INC ? "A016045" : "A263049");
        if (!found[d]) {
            fprintf(stderr, "no chains found\n");
            continue;
        }
        fprintf(stderr, "chains by length:\n");
        for (int b = 0; b < NBUCKET; b++) {
            if (!hist[d][b])
                continue;
            char tag[16];
            snprintf(tag, sizeof tag, "%d%s", g_k + b,
                     b == NBUCKET - 1 ? "+" : "");
            fprintf(stderr, "  %6s  %14" PRIu64 "  %6.2f%%%s\n", tag,
                    hist[d][b], 100.0 * (double)hist[d][b] / (double)found[d],
                    b == NBUCKET - 1 ? "   (filled the window)" : "");
        }
        fprintf(stderr, "  %6s  %14" PRIu64 "\n", "total", found[d]);
    }

    if (f < g_nseg && g_ckfile)
        fprintf(stderr, "resume with: -c %s -r\n", g_ckfile);
    else if (f < g_nseg)
        fprintf(stderr, "(no checkpoint file; rerun with -c FILE to make "
                        "interrupted runs resumable)\n");
}

/*
 * on_signal -- SIGINT/SIGTERM handler: ask for a clean stop; a second
 * signal exits at once.
 *
 * The first signal sets g_stop.  The workers finish the segments they are
 * on and claim no more, monitor() returns, and main() writes the final
 * checkpoint and statistics and exits with 130.  A second signal calls
 * _exit(130) immediately: no checkpoint is written, so the previous one
 * stays, and stdio buffers are not flushed.
 *
 * Inputs:
 *   sig  the signal number (unused)
 * Outputs:
 *   None.
 * Side effects:
 *   Sets g_stop; on the second signal, ends the process.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Runs on the main thread, the only thread with SIGINT and SIGTERM
 *   unblocked (see main()).  Does only async-signal-safe things: a store
 *   to a volatile sig_atomic_t, and _exit().
 */
static void on_signal(int sig)
{
    (void)sig;
    if (g_stop)                       /* second one: give up immediately */
        _exit(130);
    g_stop = 1;
}

/*
 * monitor -- main-thread loop: show progress and write periodic checkpoints
 * while the workers run.
 *
 * Wakes every 250 ms.  When stderr is a terminal (g_progress) it repaints
 * the progress line on every tick; otherwise, unless -q, it writes one
 * progress line a minute.  With -c and a nonzero interval it writes a
 * checkpoint every g_ckint seconds.  It returns once no worker is running
 * or a signal has set g_stop; in the latter case the workers are usually
 * still finishing their segments, and main() waits for them.
 *
 * Inputs:
 *   None.
 * Outputs:
 *   None.
 * Side effects:
 *   Progress output on stderr (show_progress()); checkpoint files
 *   (write_checkpoint()).
 * Failure modes:
 *   None of its own; write_checkpoint() reports its errors.
 * Thread safety:
 *   Main thread only, while the workers run.
 */
static void monitor(void)
{
    double last_ck = now_s(), last_log = now_s();

    for (;;) {
        struct timespec ts = { 0, 250000000L };
        nanosleep(&ts, NULL);         /* a signal cuts this short */

        /*
         * live is sampled before this tick's work, so after the last
         * worker exits, one more tick still repaints (and may checkpoint)
         * before the loop ends.
         */
        int live = __atomic_load_n(&g_active, __ATOMIC_ACQUIRE);
        double t = now_s();

        if (g_progress)
            show_progress(0);
        else if (!g_quiet && t - last_log >= 60.0) {
            show_progress(1);
            last_log = t;
        }
        if (g_ckfile && g_ckint && t - last_ck >= (double)g_ckint) {
            write_checkpoint();
            last_ck = t;
        }
        if (!live || g_stop)
            break;
    }
}

/*
 * usage -- print the usage text and exit.
 *
 * never returns, so option cases that call it need no break
 *
 * Inputs:
 *   f       stream to print to: stdout for -h, stderr for usage errors
 *   prog    program name for the first line (argv[0])
 *   status  exit status: 0 for -h, 2 for a usage error
 * Outputs:
 *   None; does not return.
 * Side effects:
 *   Writes to f, then calls exit(status), which flushes stdio.
 * Failure modes:
 *   None.
 * Thread safety:
 *   Main thread, before any worker exists.
 */
static __attribute__((noreturn)) void usage(FILE *f, const char *prog,
                                            int status)
{
    fprintf(f,
        "usage: %s -l LEN -e END [options]\n"
        "\n"
        "Finds runs of consecutive primes whose gaps grow by two:\n"
        "2, 4, 6, ... (OEIS A016045) or, mirrored, ..., 6, 4, 2 (A263049).\n"
        "See README.md.\n"
        "\n"
        "required:\n"
        "  -l, --length N      chain length: least number of primes in a run\n"
        "  -e, --end N         highest prime to consider as a chain head\n"
        "\n"
        "options:\n"
        "  -s, --start N       lowest prime to consider (default 3)\n"
        "  -t, --threads N     worker threads (default: online CPUs)\n"
        "  -g, --gaps WHICH    inc (2, 4, 6, ...; default), dec (..., 6, 4, 2)\n"
        "                      or both\n"
        "  -f, --first         report only the smallest qualifying chain,\n"
        "                      then stop (inc only; gapsieve does all three)\n"
        "  -c, --checkpoint F  checkpoint to F periodically and on SIGINT\n"
        "  -i, --interval S    checkpoint seconds, 0 = on exit (default 60)\n"
        "  -r, --resume        resume from F (required if F exists)\n"
        "  -q, --quiet         suppress progress output\n"
        "  -h, --help          this message\n"
        "\n"
        "N accepts 1e14, 2.5e15, 300T, 1_000_000 or plain digits.\n",
        prog);
    exit(status);
}

/*
 * main -- parse the options, set up the search, run it and report.
 *
 * Steps:
 *   1. Parse the command line with getopt_long() (see usage()) and check
 *      it: -l and -e are required, no positional arguments, --resume needs
 *      -c, and --first works with --gaps inc only.
 *   2. Derive k, W and the scan offset, raise --start to 3, default the
 *      thread count, and choose the segment size and count.
 *   3. Allocate the --first chain buffer.  With -c: build the temp-file
 *      name, refuse to overwrite an existing checkpoint without --resume,
 *      and with --resume load it (one that is already complete just has
 *      its statistics reprinted).
 *   4. Print the header line on stderr, install the SIGINT/SIGTERM handler
 *      and start the workers with those signals blocked, so that only the
 *      main thread ever handles them.
 *   5. Run monitor() until the workers are done or a signal arrives, join
 *      the workers, write the final checkpoint and print the statistics.
 *
 * Inputs:
 *   argc, argv  the command line; every parameter is a flag (see usage())
 * Outputs:
 *   Exit status: 0 when the search finished (including --first finding
 *   nothing), for -h, and for an already complete checkpoint; 1 on a fatal
 *   error
 *   (out of memory, a checkpoint problem in read_checkpoint(), or no
 *   thread could be started); 2 for a bad command line (including an
 *   existing checkpoint without --resume, --end below --start, and --first
 *   with dec or both); 130 when a signal cut the search short (0 if it had
 *   finished anyway); 1 also when the search stopped short without a
 *   signal, which only a failure explains.  A second signal ends the
 *   process with 130 from on_signal(); die_now() and check_stdout() end it
 *   with 1.
 * Side effects:
 *   Sets the search globals; installs the signal handlers and changes the
 *   main thread's signal mask; starts and joins the workers; reads and
 *   writes checkpoint files; writes stdout and stderr; frees the global
 *   allocations before returning.
 * Failure modes:
 *   Each error above prints a message on stderr first.  -l, -t and -i must
 *   be whole numbers in range (2..1000, 1..4096 and 0..10^7 seconds), read
 *   like --start.  If only some of the threads can be started, the run
 *   goes on with those without a message, and the header still shows the
 *   requested count.
 * Thread safety:
 *   Runs on the main thread.  Every global the workers read is set before
 *   the first pthread_create().
 */
int main(int argc, char **argv)
{
    /* each long option maps to the short letter the switch below handles */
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
        { "quiet",      no_argument,       NULL, 'q' },
        { "help",       no_argument,       NULL, 'h' },
        { NULL,         0,                 NULL,  0  },
    };
    /*
     * arg_end records that -e was given (any value, 0 included, is a valid
     * parse result, so g_hi alone cannot tell).  k == 0 and nthreads == 0
     * mean "not given".
     */
    const char *prog = argv[0];
    const char *arg_end = NULL;
    long k = 0, nthreads = 0;
    int resume = 0, opt;

    /* default --start */
    g_lo = 3;
    while ((opt = getopt_long(argc, argv, "l:s:e:t:fg:c:i:rqh",
                              longopts, NULL)) != -1) {
        switch (opt) {
        case 'l': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v < 2 || v > 1000) {
                fprintf(stderr, "gapchain_ps: --length must be 2..1000\n");
                return 2;
            }
            k = (long)v;
            break;
        }
        case 's':
            if (parse_u64(optarg, &g_lo)) {
                fprintf(stderr, "gapchain_ps: bad --start value '%s'\n", optarg);
                return 2;
            }
            break;
        case 'e':
            arg_end = optarg;
            if (parse_u64(optarg, &g_hi)) {
                fprintf(stderr, "gapchain_ps: bad --end value '%s'\n", optarg);
                return 2;
            }
            break;
        case 't': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v < 1 || v > 4096) {
                fprintf(stderr, "gapchain_ps: --threads must be 1..4096\n");
                return 2;
            }
            nthreads = (long)v;
            break;
        }
        case 'f': g_first = 1; break;
        case 'g':
            /* the last --gaps wins; both flags are set afresh each time */
            g_on[INC] = !strcmp(optarg, "inc") || !strcmp(optarg, "both");
            g_on[DEC] = !strcmp(optarg, "dec") || !strcmp(optarg, "both");
            if (!g_on[INC] && !g_on[DEC]) {
                fprintf(stderr, "gapchain_ps: --gaps must be inc, dec or both\n");
                return 2;
            }
            break;
        /*
         * -i must be a whole number of seconds, 0 (checkpoint only at exit)
         * up to 10^7.  For -h and for an unknown option or a missing
         * argument (getopt_long has already said which), usage() exits.
         */
        case 'c': g_ckfile = optarg; break;
        case 'i': {
            uint64_t v;
            if (parse_u64(optarg, &v) || v > 10000000) {
                fprintf(stderr, "gapchain_ps: --interval must be 0..10000000 "
                        "seconds\n");
                return 2;
            }
            g_ckint = (unsigned)v;
            break;
        }
        case 'r': resume = 1; break;
        case 'q': g_quiet = 1; break;
        case 'h': usage(stdout, prog, 0);
        default:  usage(stderr, prog, 2);
        }
    }

    /* the old positional form is refused with a hint, not ignored */
    if (optind < argc) {
        fprintf(stderr,
                "gapchain_ps: unexpected argument '%s'\n"
                "  arguments are no longer positional; use -l LEN -s START "
                "-e END\n", argv[optind]);
        return 2;
    }
    if (!k || !arg_end) {
        fprintf(stderr, "gapchain_ps: %s is required\n",
                !k ? "--length" : "--end");
        usage(stderr, prog, 2);
    }
    if (resume && !g_ckfile) {
        fprintf(stderr, "gapchain_ps: --resume needs --checkpoint FILE\n");
        return 2;
    }
    if (g_first && g_on[DEC]) {
        fprintf(stderr, "gapchain_ps: --first supports --gaps inc only; "
                        "gapsieve --first handles dec and both\n");
        return 2;
    }

    /* g_scanoff: a W-prime increasing chain from p ends at p + (W-1)W */
    g_k = (int)k;
    g_W = g_k + EXTRA;
    g_scanoff = (uint64_t)g_W * (uint64_t)(g_W - 1);

    /*
     * Heads start at 3 at the lowest, which also keeps seg_lo - 1 >= 2 for
     * the DEC look-back iterator in worker().  The order check comes after
     * the clamp, so "-e 2" is rejected here too.
     */
    if (g_lo < 3)
        g_lo = 3;
    if (g_hi < g_lo) {
        fprintf(stderr, "gapchain_ps: --end is below --start\n");
        return 2;
    }
    /* default: one thread per online CPU; sysconf() returns -1 if unknown */
    if (!nthreads)
        nthreads = sysconf(_SC_NPROCESSORS_ONLN);
    if (nthreads < 1)
        nthreads = 1;

    /*
     * Each primesieve_jump_to costs O(sqrt(hi)) to rebuild sieving primes, so
     * high searches need segments large enough to amortize it: at 2.2e17,
     * 2^24 segments spend 80% of their time initializing.  Scale the segment
     * with sqrt(hi), but keep at least ~4 segments per thread for load
     * balance and checkpoint granularity.
     *
     * Concretely: the first loop finds the smallest power of two that is
     * at least 8*sqrt(--end), clamped to 2^24 .. 2^32.  That leaves 2^24
     * for --end up to 2^42 (about 4.4e12) and gives 2^32 above 2^56 (about
     * 7.2e16).  The second halves it, never below 2^24, while there are
     * fewer than 4 segments per thread.  A --resume replaces both g_segsize
     * and g_nseg with the checkpoint's values (read_checkpoint()).
     */
    g_segsize = SEG_MIN;
    while (g_segsize < SEG_MAX &&
           (long double)g_segsize < 8.0L * sqrtl((long double)g_hi))
        g_segsize <<= 1;
    while (g_segsize > SEG_MIN &&
           (g_hi - g_lo) / g_segsize + 1 < (uint64_t)(4 * nthreads))
        g_segsize >>= 1;

    /*
     * The number of segments needed to cover the g_hi - g_lo + 1 heads,
     * rounded up; the last segment may be short.
     */
    g_nseg = (g_hi - g_lo) / g_segsize + 1;
    /* repaint in place only on a terminal; else log a line a minute */
    g_progress = isatty(STDERR_FILENO) && !g_quiet;

    /* allocated even without --first; record_candidate() fills it */
    g_best_chain = malloc((size_t)g_W * sizeof *g_best_chain);
    if (!g_best_chain) {
        fprintf(stderr, "gapchain_ps: out of memory\n");
        return 1;
    }

    if (g_ckfile) {
        /* g_cktmp = g_ckfile + ".tmp": 4 more characters and the NUL */
        size_t n = strlen(g_ckfile) + 5;
        g_cktmp = malloc(n);
        if (!g_cktmp) {
            fprintf(stderr, "gapchain_ps: out of memory\n");
            return 1;
        }
        snprintf(g_cktmp, n, "%s.tmp", g_ckfile);

        /*
         * Never overwrite a checkpoint unless resuming from it.  --resume
         * with no file yet (read_checkpoint() returns -1) quietly starts a
         * fresh run, so --resume may be given on the first run too.  A
         * checkpoint that is already complete just has its statistics
         * reprinted.
         */
        if (!resume && !access(g_ckfile, F_OK)) {
            fprintf(stderr, "gapchain_ps: %s exists; pass --resume to resume "
                            "from it or remove it first\n", g_ckfile);
            return 2;
        }
        if (resume && read_checkpoint() == 0) {
            if (g_frontier >= g_nseg) {
                fprintf(stderr, "gapchain_ps: %s is already complete\n",
                        g_ckfile);
                g_t0 = now_s();
                print_stats();
                return 0;
            }
            fprintf(stderr, "resuming from %s at %" PRIu64 "/%" PRIu64
                    " segments (%.2f%%)", g_ckfile, g_frontier, g_nseg,
                    100.0 * (double)g_frontier / (double)g_nseg);
            /* --first counts nothing, so there is no chain count to show */
            if (g_first)
                fputc('\n', stderr);
            else
                fprintf(stderr, ", %" PRIu64 " chains so far\n",
                        g_found[INC] + g_found[DEC]);
        }
    }

    /* the header line; it shows the requested thread count */
    fprintf(stderr,
        "consecutive primes%s, chain length >= %d, range %" PRIu64 "..%" PRIu64
        ", %ld thread%s%s (primesieve)\n",
        !g_on[DEC] ? "" : g_on[INC] ? ", increasing and decreasing gaps"
                                    : ", decreasing gaps",
        g_k, g_lo, g_hi, nthreads, nthreads == 1 ? "" : "s",
        g_first ? ", first match only" : "");

    /*
     * sa_flags is 0 (no SA_RESTART).  The signal lands on the main thread,
     * usually inside monitor()'s nanosleep, which then returns early, so
     * the stop is acted on without waiting out the tick.  sigaction()'s
     * results are not checked.
     */
    struct sigaction sa;
    memset(&sa, 0, sizeof sa);
    sa.sa_handler = on_signal;
    sigaction(SIGINT, &sa, NULL);
    sigaction(SIGTERM, &sa, NULL);

    /*
     * Keep the handler off the workers so their stdio is never interrupted.
     *
     * New threads inherit their creator's signal mask, so block the two
     * signals, create the workers, then restore the main thread's mask:
     * from then on only the main thread can take them.  A signal that
     * arrives meanwhile stays pending until the restore.
     */
    sigset_t block, prev;
    sigemptyset(&block);
    sigaddset(&block, SIGINT);
    sigaddset(&block, SIGTERM);
    pthread_sigmask(SIG_BLOCK, &block, &prev);

    /* the rate and ETA count only what this run adds from here */
    g_t0 = now_s();
    g_base = g_frontier;

    pthread_t *t = calloc((size_t)nthreads, sizeof *t);
    if (!t) {
        fprintf(stderr, "gapchain_ps: out of memory\n");
        return 1;
    }
    /*
     * g_active is set before any thread starts, so it cannot reach 0 while
     * a worker is still due to run.  If pthread_create() fails, take the
     * threads that will never run off the count and go on with the ones
     * already started.
     */
    long started = 0;
    __atomic_store_n(&g_active, (int)nthreads, __ATOMIC_RELEASE);
    for (long i = 0; i < nthreads; i++) {
        if (pthread_create(&t[i], NULL, worker, NULL)) {
            __atomic_sub_fetch(&g_active, (int)(nthreads - i), __ATOMIC_RELEASE);
            break;
        }
        started++;
    }
    if (!started) {
        fprintf(stderr, "gapchain_ps: could not start any worker threads\n");
        return 1;
    }

    /* unblock the signals for the main thread only, then supervise */
    pthread_sigmask(SIG_SETMASK, &prev, NULL);
    monitor();

    /*
     * After a signal monitor() returns at once, but the workers still finish
     * the segments they are on; say so on a terminal, then wait for them.
     */
    if (g_stop && g_progress)
        note("interrupt: finishing segments in flight...\n");
    for (long i = 0; i < started; i++)
        pthread_join(t[i], NULL);
    free(t);

    /*
     * The final checkpoint comes after the joins, so it includes every
     * segment that finished, whether the run completed or was interrupted.
     */
    if (g_ckfile)
        write_checkpoint();

    /* erase the progress line; flush the chains before the statistics */
    if (g_progress)
        fprintf(stderr, "\r%*s\r", g_proglen, "");
    check_stdout();
    print_stats();
    check_stdout();
    free(g_pend);
    free(g_cktmp);
    free(g_best_chain);
    /*
     * 0 when the search finished, even if a signal came after; 130 (128 +
     * SIGINT's number) when a signal cut it short; 1 when it stopped short
     * with no signal, which only a failure explains.
     */
    int rc = search_done() ? 0 : g_stop ? 130 : 1;
    if (rc == 1)
        note("gapchain_ps: the search stopped short of its range without "
             "being asked to stop\n");
    return rc;
}
