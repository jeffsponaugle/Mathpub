/*
 * ===========================================================================
 * pipal.c — search the decimal expansion of Pi for the terms of OEIS A279885
 *           "First n-digit palindrome in the decimal expansion of Pi."
 * ===========================================================================
 *
 * PROBLEM
 * -------
 * For each length n = 1, 2, 3, ..., find the first (leftmost) window of n
 * consecutive digits of Pi that reads the same forwards and backwards.
 * Digits are indexed with the leading '3' as digit 0, matching the OEIS
 * convention (a(1) = 3 at index 0).  Palindromes may begin with '0'
 * (e.g. a(10) = 0136776310), so terms are reported as digit strings.
 *
 * DESIGN CONSTRAINTS
 * ------------------
 *   - Single-threaded.
 *   - Input files may be enormous (10+ trillion digits, i.e. 10+ TB), so
 *     the file is streamed exactly once with constant memory (~12 MB).
 *   - Non-digit bytes (the "3." decimal point, newlines, spaces) are
 *     ignored, so plain "3.14159..." text, wrapped-line files, and raw
 *     y-cruncher digit output all work unmodified.
 *
 * ALGORITHM
 * ---------
 * The naive approach — test every window of every still-missing length —
 * costs O(pending_lengths) comparisons per digit, far too slow at 10^13
 * digits.  Instead, this program enumerates palindrome CENTERS:
 *
 *   - An odd-length palindrome has a center digit c; it has radius r if
 *     digit[c-k] == digit[c+k] for all k = 1..r (length 2r+1).
 *   - An even-length palindrome is centered between digits c and c+1; it
 *     has radius r if digit[c-k+1] == digit[c+k] for all k = 1..r
 *     (length 2r).
 *
 * For each position we expand both centers outward while digits match,
 * capped at maxn/2.  On effectively random digits a comparison fails with
 * probability 0.9, so the expected cost is ~2 * (1/0.9) ≈ 2.2 compares per
 * digit, INDEPENDENT of how many lengths are still missing and of file
 * size.  Every palindrome of length m centered at c contains palindromes
 * of lengths m-2, m-4, ... at the same center, so one maximal expansion
 * reports all pending lengths it covers at once.
 *
 * CORRECTNESS OF "FIRST": for a fixed length n, a window starting at s has
 * its center at s + (n-1)/2 (odd n) or s + n/2 - 1 (even n) — a constant
 * offset from s.  Enumerating centers in increasing position therefore
 * enumerates the length-n windows in increasing start position, so the
 * first center whose maximal palindrome covers a missing n yields the
 * leftmost n-digit palindrome in the expansion.
 *
 * STREAMING
 * ---------
 * Digits are filtered into a sliding window buffer (dbuf).  A center at
 * absolute index c can be fully evaluated once maxr = maxn/2 digits of
 * right context are buffered (even centers also read one digit past the
 * center, hence the maxr+1 margin); at EOF the expansion is clamped to the
 * digits that exist.  Processed digits are discarded by sliding the
 * window, keeping maxr digits of left context for the next center.
 *
 * USAGE
 * -----
 *   pipal [-o outfile] [-n maxlen] pifile
 *
 * Output is TSV, one line per term as it is found (flushed immediately):
 *   n <TAB> start_index <TAB> palindrome
 *
 * BUILD
 * -----
 *   make        (or: cc -O2 -o pipal pipal.c)
 *
 * EXIT STATUS
 * -----------
 *   0  scan completed (regardless of how many lengths were found)
 *   1  I/O or memory failure (message on stderr)
 *   2  bad command line (usage on stderr)
 */

#define _FILE_OFFSET_BITS 64    /* 64-bit file offsets on 32-bit systems */

#include <errno.h>
#include <fcntl.h>
#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

/* ---------------------------------------------------------------------------
 * Compile-time sizing.
 *
 * DBUF_CAP / RAW_CAP are overridable with -D for testing: building with a
 * tiny DBUF_CAP (e.g. 200) forces thousands of window slides and verifies
 * that results are independent of buffer boundaries.  DBUF_CAP must exceed
 * 2*maxr + 2 so at least one center is processable per refill.
 * ------------------------------------------------------------------------- */
#define MAXN_CAP 128            /* hard cap on -n (longest tracked length) */
#ifndef DBUF_CAP
#define DBUF_CAP (4u << 20)     /* digit window: 4 MiB of filtered digits */
#endif
#ifndef RAW_CAP
#define RAW_CAP  (8u << 20)     /* raw read() buffer: 8 MiB of file bytes */
#endif
#define REPORT_EVERY 1000000000ull  /* progress interval, in digits */

/* ---------------------------------------------------------------------------
 * Global search state.
 *
 * Globals are deliberate: the hot path (center_odd/center_even, called
 * twice per digit) stays free of parameter plumbing, and the program is a
 * single-purpose, single-threaded filter.
 * ------------------------------------------------------------------------- */
static int      maxn = 64;      /* longest palindrome length tracked (-n) */
static long     maxr;           /* maxn / 2: max expansion radius */
static FILE    *out;            /* results stream: stdout or the -o file */
static int      stderr_tty;     /* stderr is a terminal: show progress */

static char     found[MAXN_CAP + 1];  /* found[n] != 0 once a(n) is known */
static int      remaining;      /* count of lengths 1..maxn still missing */
static int      min_odd;        /* smallest missing odd length; 0 = none */
static int      min_even;       /* smallest missing even length; 0 = none */

/*
 * update_mins — recompute the per-parity "smallest missing length" caches.
 *
 * Function:  scans found[] and sets min_odd / min_even to the smallest
 *            still-missing length of each parity, or 0 when every length
 *            of that parity <= maxn has been found.
 *
 * Inputs:    globals found[], maxn.
 * Outputs:   globals min_odd, min_even.
 * Returns:   nothing.
 *
 * Why it exists: the hot path compares each center's maximal palindrome
 * length against min_odd/min_even and bails out in one branch in the
 * overwhelmingly common case (palindrome too short to matter).  A zero
 * value additionally lets the caller skip that parity's expansion
 * entirely.  Called only when a term is recorded (a few dozen times per
 * run), so the O(maxn) rescan is irrelevant to performance.
 *
 * Failure modes: none.
 */
static void update_mins(void)
{
    min_odd = min_even = 0;
    for (int n = 1; n <= maxn; n += 2)
        if (!found[n]) { min_odd = n; break; }
    for (int n = 2; n <= maxn; n += 2)
        if (!found[n]) { min_even = n; break; }
}

/*
 * report — record and emit a newly found term a(n).
 *
 * Function:  marks length n found, writes one TSV result line
 *            "n <TAB> start <TAB> digits" to the output stream, and
 *            mirrors a human-readable line to stderr.
 *
 * Inputs:    n      — palindrome length (1..maxn); found[n] must be 0.
 *            start  — absolute 0-based index of the palindrome's first
 *                     digit (digit 0 is Pi's leading '3').
 *            digits — pointer to the palindrome's first digit inside the
 *                     window buffer; exactly n ASCII digits are read.
 *                     Printed with "%.*s", so no NUL terminator is needed.
 * Outputs:   globals found[], remaining; one line on `out` (flushed, so an
 *            interrupted multi-hour run keeps all terms found so far);
 *            a progress line on stderr unless that would duplicate stdout.
 * Returns:   nothing.
 *
 * Note: callers must call update_mins() after their report() calls; report
 * itself does not refresh the min_odd/min_even caches.
 *
 * Failure modes: write errors on `out` are not fatal here (not checked per
 * line); a full disk surfaces as missing lines and is caught by the user
 * via the stderr mirror.  stderr writes are best-effort.
 */
static void report(int n, uint64_t start, const uint8_t *digits)
{
    found[n] = 1;
    remaining--;
    fprintf(out, "%d\t%" PRIu64 "\t%.*s\n", n, start, n, digits);
    fflush(out);
    if (out != stdout || !isatty(STDOUT_FILENO))
        fprintf(stderr, "%sa(%d) = %.*s  (digit index %" PRIu64 ")\n",
                stderr_tty ? "\r\033[K" : "", n, n, digits, start);
}

/*
 * center_odd — evaluate the odd-length palindrome centered on one digit.
 *
 * Function:  expands symmetrically around the digit at buffer index i,
 *            computing the maximal odd palindrome length L = 2r+1 centered
 *            there, and reports every still-missing odd length <= L.
 *
 * Inputs:    d    — window buffer of ASCII digits.
 *            i    — buffer index of the center digit; i == c - base.
 *            dlen — number of valid digits in d (used to clamp expansion
 *                   at end of file; mid-stream the caller guarantees maxr
 *                   digits of context on both sides, see main()).
 *            c    — absolute digit index of the center, for reporting.
 *            Also reads globals maxr, min_odd, found[].
 * Outputs:   via report(): result lines and found-state updates; refreshes
 *            min_odd/min_even through update_mins() when anything matched.
 * Returns:   nothing.
 *
 * Bounds: the expansion loop tests d[i-r-1] / d[i+r+1] only while r < rmax
 * where rmax = min(maxr, i, dlen-1-i), so all accesses stay inside d.
 * i >= maxr holds mid-stream by the window-slide invariant; i < maxr only
 * near the very start of Pi, where the true left boundary and the buffer
 * boundary coincide, so clamping by i is exact, not approximate.
 *
 * Failure modes: none beyond report()'s.  Called ~once per digit of Pi:
 * this and center_even are the entire hot path.
 */
static void center_odd(const uint8_t *d, size_t i, size_t dlen, uint64_t c)
{
    long rmax = maxr;
    if ((long)i < rmax)              rmax = (long)i;
    if ((long)(dlen - 1 - i) < rmax) rmax = (long)(dlen - 1 - i);
    long r = 0;
    while (r < rmax && d[i - r - 1] == d[i + r + 1])
        r++;
    long len = 2 * r + 1;
    if (min_odd == 0 || len < min_odd)
        return;
    for (int n = min_odd; n <= len; n += 2)
        if (!found[n])
            report(n, c - (uint64_t)(n - 1) / 2, d + i - (n - 1) / 2);
    update_mins();
}

/*
 * center_even — evaluate the even-length palindrome centered between two
 *               digits.
 *
 * Function:  expands symmetrically around the gap between buffer indices
 *            i and i+1, computing the maximal even palindrome length
 *            L = 2r centered there (r = 0 means d[i] != d[i+1], no
 *            palindrome), and reports every still-missing even length
 *            <= L.
 *
 * Inputs:    d    — window buffer of ASCII digits.
 *            i    — buffer index of the digit left of the gap; the caller
 *                   must guarantee i + 1 < dlen.
 *            dlen — number of valid digits in d (clamps expansion at EOF).
 *            c    — absolute digit index corresponding to i.
 *            Also reads globals maxr, min_even, found[].
 * Outputs:   via report(), as in center_odd; refreshes the min caches.
 * Returns:   nothing.
 *
 * Bounds: the loop tests d[i-r] / d[i+1+r] only while r < rmax where
 * rmax = min(maxr, i+1, dlen-1-i), keeping all accesses inside d.  A
 * length-n hit starts at absolute index c - n/2 + 1 (buffer index
 * i - n/2 + 1).
 *
 * Failure modes: none beyond report()'s.
 */
static void center_even(const uint8_t *d, size_t i, size_t dlen, uint64_t c)
{
    long rmax = maxr;
    if ((long)i + 1 < rmax)          rmax = (long)i + 1;
    if ((long)(dlen - 1 - i) < rmax) rmax = (long)(dlen - 1 - i);
    long r = 0;
    while (r < rmax && d[i - r] == d[i + 1 + r])
        r++;
    long len = 2 * r;
    if (min_even == 0 || len < min_even)
        return;
    for (int n = min_even; n <= len; n += 2)
        if (!found[n])
            report(n, c - (uint64_t)n / 2 + 1, d + i - n / 2 + 1);
    update_mins();
}

/*
 * usage — print the command-line synopsis and exit.
 *
 * Inputs:    prog — argv[0], for the message.
 * Outputs:   usage text on stderr.
 * Returns:   never; exits with status 2 (bad command line).
 */
static void usage(const char *prog)
{
    fprintf(stderr,
        "usage: %s [-o outfile] [-n maxlen] pifile\n"
        "  pifile      file of decimal digits of Pi (non-digit bytes ignored)\n"
        "  -o outfile  write results there instead of stdout\n"
        "  -n maxlen   longest palindrome length to track (default %d, max %d)\n",
        prog, maxn, MAXN_CAP);
    exit(2);
}

/*
 * main — parse arguments, stream the digit file, drive the center scan.
 *
 * Function:  opens the input and output, then loops:
 *              1. REFILL  — read() raw file bytes and append only ASCII
 *                 digits to the window buffer dbuf.
 *              2. PROGRESS — on a tty, report digits/sec every 10^9 digits.
 *              3. PROCESS — evaluate both palindrome centers at every
 *                 absolute position that now has full right context
 *                 (maxr+1 digits mid-stream; everything at EOF).
 *              4. SLIDE   — discard digits no longer needed, keeping maxr
 *                 digits of left context for the next unprocessed center.
 *            Stops at EOF, or early once all lengths <= maxn are found.
 *            Finally writes a scan summary (total digits, missing lengths)
 *            as '#' comment lines to the output.
 *
 * Inputs:    argv: [-o outfile] [-n maxlen] pifile  (see usage()).
 * Outputs:   TSV results plus '#' summary comments on stdout or outfile;
 *            progress and found-term notices on stderr.
 * Returns:   0 on a completed scan; 1 on I/O or memory failure; 2 via
 *            usage() on bad arguments.
 *
 * Key invariants maintained by the loop:
 *   - base      = absolute digit index of dbuf[0]; base + dlen = total
 *                 digits consumed from the file so far.
 *   - next_c    = absolute index of the first unprocessed center; every
 *                 center < next_c has been fully evaluated.
 *   - next_c - base >= min(maxr, next_c) after every slide, so centers
 *                 always have their full left context in the buffer.
 *   - Mid-stream, centers are only processed while
 *                 c + maxr + 1 <= base + dlen - 1 + 1, i.e. both parities
 *                 have full right context; at EOF the center_* functions
 *                 clamp against dlen instead.
 *
 * Failure modes:
 *   - unreadable input / uncreatable output: message on stderr, exit 1.
 *   - malloc failure (only at startup, ~12 MB): message, exit 1.
 *   - read() error mid-scan: message, exit 1 (results already printed
 *     remain valid for the prefix scanned).  EINTR is retried.
 *   - A file with fewer digits than requested lengths simply yields
 *     "no n-digit palindrome found" summary lines, not an error.
 */
int main(int argc, char **argv)
{
    const char *outpath = NULL;
    int opt;

    while ((opt = getopt(argc, argv, "o:n:h")) != -1) {
        switch (opt) {
        case 'o': outpath = optarg; break;
        case 'n':
            maxn = atoi(optarg);
            if (maxn < 1 || maxn > MAXN_CAP) {
                fprintf(stderr, "pipal: -n must be 1..%d\n", MAXN_CAP);
                return 2;
            }
            break;
        default: usage(argv[0]);
        }
    }
    if (optind != argc - 1)
        usage(argv[0]);
    const char *pipath = argv[optind];

    maxr = maxn / 2;
    remaining = maxn;
    update_mins();
    stderr_tty = isatty(STDERR_FILENO);

    int fd = open(pipath, O_RDONLY);
    if (fd < 0) {
        fprintf(stderr, "pipal: cannot open %s: %s\n", pipath, strerror(errno));
        return 1;
    }
    /* Hint the OS that this is one giant sequential read so it can
     * read-ahead aggressively and drop pages behind us. */
#ifdef POSIX_FADV_SEQUENTIAL
    posix_fadvise(fd, 0, 0, POSIX_FADV_SEQUENTIAL);
#endif
#ifdef F_RDAHEAD
    fcntl(fd, F_RDAHEAD, 1);        /* macOS equivalent */
#endif

    out = stdout;
    if (outpath) {
        out = fopen(outpath, "w");
        if (!out) {
            fprintf(stderr, "pipal: cannot open %s: %s\n", outpath, strerror(errno));
            return 1;
        }
    }
    fprintf(out, "# A279885: first n-digit palindrome in the decimal expansion of Pi\n");
    fprintf(out, "# start_index is 0-based; digit 0 is the leading 3\n");
    fprintf(out, "# n\tstart_index\tpalindrome\n");
    fflush(out);

    uint8_t *dbuf = malloc(DBUF_CAP);   /* filtered-digit sliding window */
    uint8_t *raw  = malloc(RAW_CAP);    /* raw file bytes before filtering */
    if (!dbuf || !raw) {
        fprintf(stderr, "pipal: out of memory\n");
        return 1;
    }

    uint64_t base = 0;          /* absolute digit index of dbuf[0] */
    size_t   dlen = 0;          /* digits currently buffered in dbuf */
    uint64_t next_c = 0;        /* next center (absolute index) to process */
    uint64_t next_report = REPORT_EVERY;
    int      eof = 0;
    struct timespec t0;
    clock_gettime(CLOCK_MONOTONIC, &t0);

    for (;;) {
        /* --- REFILL: top up the digit window, dropping non-digit bytes --- */
        while (!eof && dlen < DBUF_CAP) {
            size_t want = DBUF_CAP - dlen;
            if (want > RAW_CAP)
                want = RAW_CAP;
            ssize_t got = read(fd, raw, want);
            if (got < 0) {
                if (errno == EINTR)
                    continue;
                fprintf(stderr, "pipal: read error: %s\n", strerror(errno));
                return 1;
            }
            if (got == 0) { eof = 1; break; }
            /* Filtered output can only shrink, so `dlen + got <= DBUF_CAP`
             * guarantees the window never overflows. */
            for (ssize_t k = 0; k < got; k++) {
                uint8_t ch = raw[k];
                if ((uint8_t)(ch - '0') <= 9)
                    dbuf[dlen++] = ch;
            }
        }

        uint64_t total = base + dlen;   /* digits consumed so far */

        /* --- PROGRESS: throughput line on the terminal every 10^9 digits */
        if (stderr_tty && total >= next_report) {
            struct timespec t1;
            clock_gettime(CLOCK_MONOTONIC, &t1);
            double secs = (double)(t1.tv_sec - t0.tv_sec) +
                          (double)(t1.tv_nsec - t0.tv_nsec) * 1e-9;
            fprintf(stderr, "\r\033[K%.1fG digits, %.0f Mdigit/s, %d length(s) pending",
                    (double)total / 1e9, (double)total / secs / 1e6, remaining);
            next_report = (total / REPORT_EVERY + 1) * REPORT_EVERY;
        }

        /* --- PROCESS: every center whose right context is complete.
         * Mid-stream that means maxr digits past the center, plus one
         * because an even center also reads the digit right of the gap;
         * at EOF every remaining center is processable (expansion is then
         * clamped against dlen inside center_odd/center_even). --- */
        uint64_t limit = total;
        if (!eof)
            limit = (total > (uint64_t)maxr + 1) ? total - (uint64_t)maxr - 1 : 0;

        while (next_c < limit) {
            size_t i = (size_t)(next_c - base);
            if (min_odd)
                center_odd(dbuf, i, dlen, next_c);
            if (min_even && i + 1 < dlen)
                center_even(dbuf, i, dlen, next_c);
            next_c++;
        }

        if (remaining == 0 || (eof && next_c >= total))
            break;              /* all lengths found, or file exhausted */

        /* --- SLIDE: drop digits left of (next center - maxr); what
         * remains is exactly the left context future centers need. --- */
        size_t keep_from = 0;
        if (next_c - base > (uint64_t)maxr)
            keep_from = (size_t)(next_c - base) - (size_t)maxr;
        if (keep_from > 0) {
            memmove(dbuf, dbuf + keep_from, dlen - keep_from);
            dlen -= keep_from;
            base += keep_from;
        }
    }

    /* --- SUMMARY --- */
    uint64_t total = base + dlen;
    if (stderr_tty)
        fprintf(stderr, "\r\033[K");
    fprintf(stderr, "done: scanned %" PRIu64 " digits, %d of %d lengths found\n",
            total, maxn - remaining, maxn);

    fprintf(out, "# scanned %" PRIu64 " digits of Pi\n", total);
    if (remaining) {
        fprintf(out, "# no n-digit palindrome found for n =");
        for (int n = 1; n <= maxn; n++)
            if (!found[n])
                fprintf(out, " %d", n);
        fprintf(out, "\n");
    }
    if (out != stdout)
        fclose(out);
    return 0;
}
