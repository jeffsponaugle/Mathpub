/*
 * a287994 - search the decimal expansion of pi for OEIS A287994 / A290977.
 *
 * THE PROBLEM
 *   A287994(n) = position of the first time an n-digit number appears twice
 *                in a row after the decimal point of pi.
 *   A290977(n) = that number: the first n-digit number to appear twice in
 *                a row.
 *   Both describe one event - the first start p at which the n digits
 *   p..p+n-1 are immediately repeated as p+n..p+2n-1 - so one search
 *   answers both sequences.
 *
 *   Example: pi = 3.14159265358979323846264(33)... -> "3" repeats at
 *   position 24, so A287994(1) = 24 and A290977(1) = 3.
 *
 * CONVENTIONS
 *   - Positions are 1-based, counting the first digit after the decimal
 *     point as 1; the leading "3" is never part of a block.  Internally a
 *     position is a 0-based index into D[] and is printed as index + 1.
 *   - D[] holds ASCII '0'..'9', not digit values.
 *   - Leading zeros: a block such as "012012" is arguably not an "n-digit
 *     number", but the programs behind the published terms do not exclude
 *     it.  The tool tracks both readings side by side ("any" and "clean",
 *     see nres below) and reports both whenever they differ for some n.
 *
 * THE SEARCH
 *   A start p qualifies iff D[i] == D[i+n] for every i in [p, p+n).  Each
 *   window is checked back to front; if the first mismatch found is at i,
 *   no start in [i-n+1, i] can qualify, so the scan jumps to i+1.  On
 *   random digits a window check costs ~1.11 compares and advances ~n-0.11
 *   positions, i.e. 10/(9n-1) compares per digit (measured on 10^9 digits
 *   of pi: 0.11236 for n = 10, matching that formula to 4 decimals) -
 *   about n times fewer than testing every start from the left.  The
 *   lengths that stay open in a long run (n >= 9) cost about 0.1 compare
 *   per digit each, so several together still cost under one compare per
 *   digit, and the search outruns any disk that can feed it.
 *
 * THREADS AND EXACTNESS
 *   Start positions are split into fixed-size chunks (-C) that an atomic
 *   counter hands out in increasing order.  For each chunk a worker scans
 *   every still-open length and records the first qualifying start it
 *   finds; a shared table keeps the minimum per length.  A candidate is
 *   declared final only once every chunk before it has completed (the
 *   "frontier"), so results are exact regardless of thread scheduling and
 *   are printed the moment they are proven.  Lengths drop out of the scan
 *   as soon as they are resolved; the run ends when every length is
 *   resolved or the digits run out.
 *
 * INPUT FILES
 *   The pi file is mmap'd read-only and never read up front: only the
 *   first 64 MiB are sniffed to classify it.  A pure-digit file (y-cruncher
 *   or MIT text format: "3." then digits) is searched in place, each worker
 *   validating the bytes of its chunk as it scans, so the file streams from
 *   disk exactly once.  The mapping needs address space, not RAM, so
 *   multi-TB files work.  A file with junk near the start (line wraps,
 *   spaces) is compacted into RAM instead, which requires it to fit.
 *
 * OUTPUT
 *   stdout   one result line per length the moment it is confirmed, then a
 *            summary table.
 *   stderr   a self-overwriting status line (percent, digits confirmed,
 *            rate, ETA, open lengths); a full line every >= 30 s instead
 *            when stderr is not a terminal.
 *   -o FILE  appended: a "# a287994 ..." header, each confirmed result line
 *            (flushed immediately), and a "# done" footer.
 *
 * EXIT STATUS
 *   0 run finished (whether or not repeats were found); 1 usage error;
 *   2 fatal error (see die() in pi_common.h); 130 SIGINT/SIGTERM.
 *
 * Build:  cc -O3 -march=native -pthread -o a287994 a287994.c -lm
 *         (or "make"; "make test" checks known terms)
 */
#include "pi_common.h"      /* first: it sets _GNU_SOURCE / _FILE_OFFSET_BITS */
#include <pthread.h>
#include <stdatomic.h>

/* Longest block length -l accepts.  It only sizes the per-length tables and
 * the block-printing buffers; the search itself has no length limit. */
#define MAX_N 64

/*
 * Command-line options.  Set by main() before any worker starts and
 * read-only afterwards, so threads read them without locking.
 */
static struct {
    const char *pifile, *outfile;   /* -p pi source (required); -o results
                                       file, NULL = none                    */
    int nlo, nhi;            /* length range to search                  */
    uint64_t limit;          /* max digits to scan (UINT64_MAX = all)   */
    int threads;             /* -t workers; <= 0 = one per online CPU   */
    double progress_secs;    /* -P status interval in seconds; raised to
                                30 when stderr is not a terminal        */
    uint64_t chunk;          /* start positions per work unit           */
} opt = { NULL, NULL, 0, 0, UINT64_MAX, 0, 0.5, 8u << 20 };

/* ------------------------------------------------------------------ */
/* Digits                                                              */
/* ------------------------------------------------------------------ */
/* Set by load_digits(), read-only while the workers run. */
static const uint8_t *D;     /* ASCII digits, D[0] = first digit after "." */
static uint64_t ND;          /* number of digits available                 */
                             /* (main() clamps it to -n: digits searched)  */
static void *g_map;          /* whole-file mapping (may be NULL)           */
                             /* (NULL after compaction; D then = g_clean)  */
static size_t g_map_len;     /* length of g_map: the whole file            */
static uint8_t *g_clean;     /* compacted copy when the file has junk      */
                             /* (never freed; the process exit reclaims it) */

/* ------------------------------------------------------------------ */
/* Results                                                             */
/* ------------------------------------------------------------------ */
/*
 * Per-length search state, indexed by n (R[0] and lengths outside -l are
 * unused).  Positions are 0-based indices into D[]; NOPOS means "none yet".
 * Two readings of the definition are tracked side by side:
 *   any   - the first doubled block of any kind;
 *   clean - the first doubled block that does not start with '0', i.e. a
 *           true "n-digit number".
 * Invariant: any <= clean, since a clean repeat is also an "any" repeat.
 * A value is final once no earlier start can still turn up; a final NOPOS
 * means none exists in the digits searched.  Guarded by g_lock.
 */
#define NOPOS UINT64_MAX
typedef struct {
    uint64_t any;            /* best candidate start (0-based), NOPOS=none */
    uint64_t clean;          /* same, but block must not start with '0'    */
    int any_final, clean_final;   /* 1 = value above can no longer improve */
    int reported;            /* 1 = printed; the length is no longer open  */
} nres;
static nres R[MAX_N + 1];

/*
 * Shared search state.  g_lock guards R[], g_chunk_done, g_frontier,
 * g_unresolved and g_dropped, and serializes result printing.  The atomics
 * are read without the lock by the main thread (and g_next_chunk /
 * g_all_done by the workers).
 */
static pthread_mutex_t g_lock = PTHREAD_MUTEX_INITIALIZER;
static uint8_t *g_chunk_done;        /* one flag per chunk, 1 = searched  */
static uint64_t g_nchunks;           /* ceil(ND / opt.chunk), fixed       */
static uint64_t g_frontier;          /* chunks 0..g_frontier-1 all done   */
static int g_unresolved;             /* lengths not yet fully reported    */
static _Atomic uint64_t g_next_chunk;  /* next chunk index to hand out    */
static _Atomic int g_all_done;       /* 1 = every length reported: stop   */
static _Atomic uint64_t g_searched;  /* confirmed frontier in digits      */

static FILE *g_out;                  /* -o file (NULL if none)            */
static double g_t0;                  /* now_sec() when the workers start  */
static int g_tty;                    /* stderr is a terminal              */
static int g_status_shown;           /* a status line is on screen now    */

/*
 * clear_status() - erase the status line before a result is printed.
 *
 *   In:       nothing (uses g_tty, g_status_shown).
 *   Out:      if a status line is showing on a terminal, writes "\r" plus
 *             the ANSI erase-to-end-of-line sequence to stderr and clears
 *             g_status_shown.
 *   Returns:  nothing.
 *   Locking:  workers call it with g_lock held (via report_n()); the main
 *             thread calls it once the workers are joined.
 *   Fails:    never; write errors are ignored.
 *   Notes:    print_status() writes the status line and sets
 *             g_status_shown without g_lock, so a result printed at the
 *             same moment as a status refresh can end up on the status
 *             line.  That is cosmetic: the result text itself, and the -o
 *             file, are unaffected.
 */
static void clear_status(void)
{
    if (g_tty && g_status_shown) { fprintf(stderr, "\r\033[K"); g_status_shown = 0; }
}

/*
 * usage() - print the option summary to stderr and exit.
 *
 *   In:       argv0 - program name for the first line.
 *   Out:      help text on stderr.
 *   Returns:  never: exit(1).
 *   Called:   for -h, an unknown option, a missing option argument, or a
 *             missing -p / -l.
 *   Notes:    "non-digits are ignored" holds for files that get compacted
 *             (junk within the first 64 MiB).  In a file that sniffs clean
 *             a later non-digit is a fatal error (see validate_digits()).
 */
static void usage(const char *argv0)
{
    fprintf(stderr,
"Usage: %s -p <pifile> -l <len | lo-hi> [options]\n"
"\n"
"Searches pi for the first n-digit block that appears twice in a row:\n"
"OEIS A287994 (position) and A290977 (value).\n"
"\n"
"  -p FILE     pi source text file (3.14159... ; non-digits are ignored)\n"
"  -l SPEC     block length n, or an inclusive range: -l 9  or  -l 1-10\n"
"  -n COUNT    digits of pi to scan (500M, 10B, all)  [all]\n"
"  -t N        worker threads  [all cores]\n"
"  -o FILE     append confirmed results + summary to FILE\n"
"  -P SECS     progress interval  [0.5, min 30 if stderr is not a tty]\n"
"  -C COUNT    work chunk size in digits  [8M]\n"
"  -h          this help\n", argv0);
    exit(1);
}

/* ------------------------------------------------------------------ */
/* Loading                                                             */
/* ------------------------------------------------------------------ */
/*
 * No upfront pass over the file: only the first SNIFF_BYTES are checked to
 * classify it.  A clean file (pure digits after "3.", the usual y-cruncher /
 * MIT format) is searched straight off the read-only mapping, with each
 * worker validating its chunk's bytes as it goes - the file streams from
 * disk exactly once, during the timed search.  A file with junk near the
 * start (line wraps etc.) is compacted into RAM, which is only possible
 * when it fits.  Junk appearing later in a sniffed-clean file is a hard
 * error naming the offending position.
 */
#define SNIFF_BYTES (64u << 20)

static int g_lazy;            /* 1 = workers validate chunk bytes as they scan */
static uint64_t g_sniffed;    /* digits already validated up front             */
static size_t g_skip;         /* file offset of the first digit                */
static uint64_t g_dropped;    /* file offset below which pages were discarded  */

/*
 * validate_digits() - check that d[s .. e-1] are all ASCII digits.
 *
 *   In:       d - the digit array (always D); [s, e) - 0-based index
 *             range with s <= e <= ND (an empty range is fine).
 *   Out:      nothing.
 *   Returns:  only if every byte in the range is '0'..'9'.
 *   Fails:    at the first non-digit, die(): prints the byte value and its
 *             1-based digit position (file offset - g_skip + 1) and exits
 *             the whole process with status 2, from whichever worker found
 *             it.  Chunks are validated in parallel, so the byte reported
 *             is a non-digit, not necessarily the first one in the file.
 *             Results already confirmed stay valid: every byte they relied
 *             on was validated before it was compared.
 *   Notes:    one compare per byte - cheap next to disk I/O.
 */
static void validate_digits(const uint8_t *d, uint64_t s, uint64_t e)
{
    for (uint64_t i = s; i < e; i++) {
        if ((unsigned)(d[i] - '0') >= 10u)
            die("non-digit byte 0x%02x at digit position %" PRIu64 " - "
                "pi source is not pure digits; clean it first (e.g. tr -cd 0-9)",
                d[i], i + 1);
    }
}

/*
 * is_ws() - whitespace test, used only to trim the end of the file.
 *
 *   In:       c - one byte.
 *   Returns:  1 for '\n', '\r', ' ' or '\t'; otherwise 0.
 *   Notes:    other trailing bytes (form feed, NUL padding, a DOS EOF
 *             mark) are not trimmed.  In a clean-sniffed file they stop the
 *             run with a fatal non-digit error if the scan reaches them; a
 *             compacted file simply drops them.
 */
static int is_ws(unsigned char c)
{
    return c == '\n' || c == '\r' || c == ' ' || c == '\t';
}

/*
 * load_digits() - map the pi file and decide how it will be searched.
 *
 *   In:       opt.pifile; opt.limit (only to size a compacted copy).
 *   Out:      D, ND - the digits after the decimal point and their count
 *             (main() clamps ND to -n afterwards), and either
 *               lazy mode:    g_map/g_map_len (whole-file mapping), g_skip,
 *                             g_lazy = 1, g_sniffed = bytes checked;
 *               compact mode: g_clean holds the digits, the file is
 *                             unmapped (g_map = NULL).
 *   Returns:  nothing.
 *
 *   Steps:
 *     1. open() and fstat(): the size comes from fstat, nothing is read.
 *     2. Header (first 4 bytes): "3." -> skip 2 bytes, "3141" -> skip 1,
 *        "141" -> skip 0.  Anything else draws a warning and is assumed to
 *        begin at the first digit after the decimal point.
 *     3. Trailing whitespace (e.g. a final newline) is trimmed by reading
 *        backwards from the end in 4 KiB blocks.
 *     4. mmap the whole file read-only (MAP_PRIVATE, MADV_SEQUENTIAL) and
 *        close the descriptor; the mapping stays valid without it.
 *     5. Sniff the first min(ND, 64 MiB) bytes.  All digits: lazy mode,
 *        done.  The only I/O so far is the sniff plus a few small reads,
 *        so even a 10 TB file starts searching at once.
 *     6. Otherwise compact: copy the digits, dropping every non-digit
 *        byte, into anonymous memory sized min(ND, -n), then unmap the
 *        file.  Single-threaded, no progress display, and the search
 *        waits for it to finish.
 *
 *   Fails (die(), exit status 2): cannot open; not a regular file (pipes
 *     and devices are rejected); empty file; read error on the header or
 *     tail; no digits after the header; mmap failure - the file must fit
 *     in the virtual address space (128 TiB on typical 64-bit systems,
 *     less under a ulimit -v), not in RAM; compact mode only: the copy is
 *     larger than physical RAM or cannot be allocated.
 *   Warns: unrecognised header; under half of the compacted bytes were
 *     digits (probably the wrong file).
 *
 *   Pitfalls:
 *     - An unlisted header shifts every position.  "3\n1415..." or
 *       "3,1415..." makes the "3" digit 1, so every reported position
 *       would be one too high; the warning is the only sign.
 *     - Lines longer than 64 MiB hide a wrapped file from the sniff; the
 *       first separator then stops the run with a fatal error.
 *     - The tail trim assumes pread() returns full blocks, which holds for
 *       regular files.
 *     - The file must not shrink or change while mapped: touching a page
 *       past a truncated end, or an I/O error on a mapped page, raises
 *       SIGBUS and kills the process without a message.
 *     - The sniff reads up to 64 MiB even when -n asks for less.
 *     - Ctrl-C during compaction takes effect only after the copy (a
 *       second Ctrl-C exits at once).
 */
static void load_digits(void)
{
    int fd = open(opt.pifile, O_RDONLY);
    if (fd < 0) die("cannot open pi source '%s': %s", opt.pifile, strerror(errno));
    struct stat st;
    if (fstat(fd, &st) != 0 || !S_ISREG(st.st_mode))
        die("'%s' is not a regular file", opt.pifile);
    if (st.st_size == 0) die("pi source '%s' is empty", opt.pifile);
    size_t size = (size_t)st.st_size;

    unsigned char head[4] = {0};
    ssize_t hn = pread(fd, head, sizeof head, 0);
    if (hn < 0) die("read error on '%s': %s", opt.pifile, strerror(errno));
    size_t skip = 0;
    if (hn >= 2 && head[0] == '3' && head[1] == '.') skip = 2;
    else if (hn >= 4 && head[0] == '3' && head[1] == '1' && head[2] == '4' && head[3] == '1') skip = 1;
    else if (hn >= 3 && head[0] == '1' && head[1] == '4' && head[2] == '1') skip = 0;
    else warn("pi source does not start with '3.1415' or '1415' - assuming it begins at the first digit after the decimal point");

    /* Trim trailing whitespace (e.g. a final newline) by reading backwards:
     * each pass reads the last 4 KiB before `end`, strips whitespace from
     * its tail, and stops at the first block holding a non-whitespace byte. */
    uint64_t end = size;
    while (end > skip) {
        unsigned char tb[4096];
        size_t want = end - skip < sizeof tb ? (size_t)(end - skip) : sizeof tb;
        ssize_t rn = pread(fd, tb, want, (off_t)(end - want));
        if (rn <= 0) die("read error near end of '%s': %s", opt.pifile, strerror(errno));
        size_t k = (size_t)rn;
        while (k > 0 && is_ws(tb[k - 1])) k--;
        end -= (uint64_t)((size_t)rn - k);
        if (k > 0) break;
    }
    if (end <= skip) die("no digits in '%s'", opt.pifile);

    g_map = mmap(NULL, size, PROT_READ, MAP_PRIVATE, fd, 0);
    if (g_map == MAP_FAILED) die("mmap of '%s' failed: %s", opt.pifile, strerror(errno));
    g_map_len = size;
    g_skip = skip;
    close(fd);
#ifdef MADV_SEQUENTIAL
    madvise(g_map, size, MADV_SEQUENTIAL);
#endif

    D = (const uint8_t *)g_map + skip;
    ND = end - skip;

    /* Sniff the head; a wrapped/dirty file shows junk almost immediately. */
    uint64_t sniff = ND < SNIFF_BYTES ? ND : SNIFF_BYTES;
    uint64_t bad = NOPOS;
    for (uint64_t i = 0; i < sniff; i++)
        if ((unsigned)(D[i] - '0') >= 10u) { bad = i; break; }
    if (bad == NOPOS) {
        g_lazy = 1;
        g_sniffed = sniff;
        return;
    }

    /* Junk near the start (line-wrapped file etc.): compact into RAM.
     * Positions then count digits only, which is what the OEIS needs. */
    char b[32];
    uint64_t cap = ND < opt.limit ? ND : opt.limit;   /* only what -n will search */
    fprintf(stderr, "pi source has non-digit bytes (first at digit offset %" PRIu64 "); compacting %s into RAM...\n",
            bad + 1, fmt_bytes((double)cap, b, sizeof b));
    check_fits_in_ram(cap, "compacted pi digits");
    g_clean = alloc_huge(cap, 0, "compacted pi digits");
    uint64_t out = 0, scanned = 0;
    for (uint64_t k = 0; k < ND && out < cap; k++, scanned++) {
        unsigned c = (unsigned)(D[k] - '0');
        if (c < 10u) g_clean[out++] = D[k];
    }
    if (out < scanned / 2)
        warn("more than half of the pi source was non-digit bytes - wrong file?");
    munmap(g_map, g_map_len);
    g_map = NULL;
    D = g_clean;
    ND = out;
}

/* ------------------------------------------------------------------ */
/* Reporting (g_lock held)                                             */
/* ------------------------------------------------------------------ */
/*
 * print_result_line() - write the result line(s) for one length.
 *
 *   In:       f - destination (stdout or the -o file); n - block length.
 *             R[n] must hold final values (report_n() guarantees it).
 *   Out:      on f, one of:
 *               found, no leading zero (the normal case):
 *                 n=9   A287994(9) = 1267602413  A290977(9) = 669926997
 *                       ("669926997669926997" at position 1,267,602,413)
 *                 (all on one line);
 *               none found:
 *                 n=10  no repeat found in first 10,000,000,000 digits
 *               first repeat has a leading zero: a "LEADING ZERO" line
 *                 that also gives the first leading-zero-free repeat (or
 *                 says there is none), then a note with the a(n) that the
 *                 published convention would use.
 *   Returns:  nothing.
 *   Locking:  caller holds g_lock (reads R[]).
 *   Fails:    never; output errors (e.g. disk full on -o) are not checked.
 *   Notes:    copies n digits from D at R[n].any / R[n].clean; in lazy
 *             mode those pages may have been released and simply fault
 *             back in.  "No repeat found in first N digits" means no
 *             doubled block lies entirely within the N digits searched.
 */
static void print_result_line(FILE *f, int n)
{
    char pb[40], vb[MAX_N + 1], vb2[MAX_N + 1];
    if (R[n].any == NOPOS) {
        fprintf(f, "n=%-2d  no repeat found in first %s digits\n",
                n, fmt_u64(ND, pb, sizeof pb));
        return;
    }
    memcpy(vb, D + R[n].any, (size_t)n); vb[n] = 0;
    if (R[n].any == R[n].clean) {
        fprintf(f, "n=%-2d  A287994(%d) = %" PRIu64 "  A290977(%d) = %s   (\"%s%s\" at position %s)\n",
                n, n, R[n].any + 1, n, vb, vb, vb, fmt_u64(R[n].any + 1, pb, sizeof pb));
    } else {
        fprintf(f, "n=%-2d  first repeat \"%s%s\" at position %" PRIu64 " has a LEADING ZERO;",
                n, vb, vb, R[n].any + 1);
        if (R[n].clean == NOPOS) {
            fprintf(f, " no leading-zero-free repeat in first %s digits\n",
                    fmt_u64(ND, pb, sizeof pb));
        } else {
            memcpy(vb2, D + R[n].clean, (size_t)n); vb2[n] = 0;
            fprintf(f, " first n-digit-number repeat is %s at position %" PRIu64 "\n",
                    vb2, R[n].clean + 1);
        }
        fprintf(f, "      (published A287994/A290977 do not exclude leading zeros -> "
                   "a(%d) = %" PRIu64 " / %s by that convention)\n", n, R[n].any + 1, vb);
    }
}

/*
 * report_n() - publish a length whose answer has just become final.
 *
 *   In:       n - a length with any_final and clean_final set and reported
 *             clear (resolve_check() is the only caller).
 *   Out:      the result on stdout and, with -o, in the output file, each
 *             flushed at once so an interrupted run keeps every confirmed
 *             result; sets R[n].reported; decrements g_unresolved and sets
 *             g_all_done when it reaches 0, which stops the workers at the
 *             next chunk boundary and ends the main loop.
 *   Returns:  nothing.
 *   Locking:  caller holds g_lock; runs on a worker thread.
 *   Fails:    never (output errors are not checked).
 */
static void report_n(int n)
{
    R[n].reported = 1;
    g_unresolved--;
    clear_status();
    print_result_line(stdout, n);
    fflush(stdout);
    if (g_out) { print_result_line(g_out, n); fflush(g_out); }
    if (g_unresolved == 0) atomic_store(&g_all_done, 1);
}

/*
 * resolve_check() - turn candidates into confirmed answers.
 *
 *   The frontier fpos is the first start position of the first chunk not
 *   yet completed: every start below it has been searched for every open
 *   length.  A candidate p < fpos is therefore final - nothing earlier can
 *   still turn up.  Once all chunks are done (fpos = NOPOS) every value is
 *   final, including "none found".  A length is reported when both its
 *   "any" and "clean" values are final.
 *
 *   In:       g_frontier, g_nchunks, R[].
 *   Out:      may set any_final / clean_final and call report_n();
 *             publishes the frontier in digits to g_searched (ND once all
 *             chunks are done) for the status line and the main loop.
 *   Returns:  nothing.
 *   Locking:  caller holds g_lock.  Called after every change to R[] or to
 *             the frontier (from record() and mark_done()).
 *   Fails:    never.
 *   Notes:    a length whose first repeat has a leading zero stays open
 *             until a leading-zero-free repeat is also confirmed (or the
 *             digits run out), so it is reported later than its "any"
 *             answer was found.
 */
static void resolve_check(void)
{
    uint64_t fpos = g_frontier >= g_nchunks ? NOPOS : g_frontier * opt.chunk;
    atomic_store(&g_searched, g_frontier >= g_nchunks ? ND : fpos);
    for (int n = opt.nlo; n <= opt.nhi; n++) {
        if (R[n].reported) continue;
        if (!R[n].any_final   && (fpos == NOPOS || R[n].any   < fpos)) R[n].any_final = 1;
        if (!R[n].clean_final && (fpos == NOPOS || R[n].clean < fpos)) R[n].clean_final = 1;
        if (R[n].any_final && R[n].clean_final) report_n(n);
    }
}

/*
 * record() - offer a doubled block found by a worker.
 *
 *   In:       n - block length; p - 0-based start of the doubled block;
 *             is_clean - 1 if the block does not start with '0'.
 *   Out:      R[n].any = min(R[n].any, p), and R[n].clean likewise when
 *             is_clean (a clean repeat counts for both readings); then
 *             resolve_check(), which may report results.
 *   Returns:  nothing.
 *   Locking:  takes g_lock itself; the caller must not hold it.
 *   Fails:    never.
 *   Notes:    called at most twice per length per chunk, so the lock is
 *             not contended.
 */
static void record(int n, uint64_t p, int is_clean)
{
    pthread_mutex_lock(&g_lock);
    if (p < R[n].any) R[n].any = p;
    if (is_clean && p < R[n].clean) R[n].clean = p;
    resolve_check();
    pthread_mutex_unlock(&g_lock);
}

/*
 * drop_scanned_pages() - release file pages behind the frontier.
 *
 *   Workers only read at or after their own chunk's start, and every chunk
 *   below the frontier is finished, so no worker will touch those digits
 *   again.  Once at least 256 MiB more of the file lies behind the frontier
 *   (rounded down to 1 MiB) that range goes to madvise(MADV_DONTNEED).
 *
 *   In:       g_frontier, opt.chunk, g_skip, g_dropped.
 *   Out:      advances g_dropped; the kernel may release the pages.
 *   Returns:  nothing.  No-op in compact mode (g_map == NULL).
 *   Locking:  caller holds g_lock (mark_done()).
 *   Fails:    never; the madvise() result is ignored - a failure only
 *             means the pages stay resident longer.
 *   Platform: Linux unmaps the pages from the process at once (RSS drops;
 *             the page cache may keep them as clean, reclaimable memory).
 *             macOS treats the call only as a hint - measured: the
 *             resident size does not change - so the touched part of the
 *             file stays counted in RSS until the kernel reclaims it under
 *             memory pressure.  Either way these are clean file pages, so
 *             reclaiming them never needs swap, and multi-TB runs work on
 *             both systems.
 *   Notes:    a released page may safely be read again: the mapping is
 *             read-only, so the page is simply re-read from the file (the
 *             result printers do this for the few bytes of each answer).
 */
static void drop_scanned_pages(void)     /* g_lock held */
{
    if (!g_map) return;
    uint64_t fpos = g_frontier * opt.chunk;
    if (fpos > ND) fpos = ND;
    uint64_t new_end = ((uint64_t)g_skip + fpos) & ~((1ull << 20) - 1);
    if (new_end > g_dropped + (256ull << 20)) {
#ifdef MADV_DONTNEED
        madvise((char *)g_map + g_dropped, (size_t)(new_end - g_dropped), MADV_DONTNEED);
#endif
        g_dropped = new_end;
    }
}

/*
 * mark_done() - record that chunk c has been searched for every open length.
 *
 *   In:       c - chunk index, 0 <= c < g_nchunks, claimed by this worker.
 *   Out:      sets g_chunk_done[c]; advances g_frontier over the completed
 *             prefix of chunks; releases pages behind it; confirms and
 *             reports whatever the new frontier settles.
 *   Returns:  nothing.
 *   Locking:  takes g_lock itself.
 *   Fails:    never.
 */
static void mark_done(uint64_t c)
{
    pthread_mutex_lock(&g_lock);
    g_chunk_done[c] = 1;
    while (g_frontier < g_nchunks && g_chunk_done[g_frontier]) g_frontier++;
    drop_scanned_pages();
    resolve_check();
    pthread_mutex_unlock(&g_lock);
}

/* ------------------------------------------------------------------ */
/* Search                                                              */
/* ------------------------------------------------------------------ */
/*
 * scan_chunk_n() - search one chunk of start positions for one length.
 *
 *   Finds the first start p in [s, e) with D[p..p+n-1] == D[p+n..p+2n-1]
 *   and records it (if need_any), and the first such p whose block does
 *   not begin with '0' (if need_clean).  Returns as soon as every
 *   requested kind has been found, or at the end of the chunk.
 *
 *   In:       n - block length >= 1; [s, e) - start positions, e <= ND;
 *             need_any / need_clean - which readings this chunk could still
 *             improve (decided by worker()).
 *   Out:      record() calls.
 *   Returns:  nothing.
 *   Reads:    D[s .. e+2n-2] at most - up to 2n-1 bytes past the chunk
 *             end, never before s - with starts capped at ND-2n so every
 *             window lies inside the digits.  The caller must have
 *             validated that range.
 *   Locking:  caller must not hold g_lock (record() takes it).
 *   Fails:    never.
 *
 *   The skip: the inner loop walks i = p+n-1 down to p and stops at the
 *   first (that is, largest) i with D[i] != D[i+n].  Every start q in
 *   [i-n+1, i] needs D[i] == D[i+n], so none of them can qualify, and the
 *   next start worth testing is i+1 - which the loop variable j already
 *   holds.  After a hit the scan steps to p+1 instead of jumping, because
 *   the next start can be a hit too (inside a long run of one digit, say).
 *   Expected cost on random digits: 10/(9n-1) compares per start position.
 */
static void scan_chunk_n(int n, uint64_t s, uint64_t e, int need_any, int need_clean)
{
    if (ND < (uint64_t)(2 * n)) return;
    uint64_t cap = ND - (uint64_t)(2 * n) + 1;   /* exclusive bound on starts */
    if (e < cap) cap = e;
    const uint8_t *d = D;
    uint64_t p = s;
    while (p < cap) {
        /* need d[i] == d[i+n] for all i in [p, p+n); check back to front */
        uint64_t j = p + (uint64_t)n;
        while (j > p && d[j - 1] == d[j - 1 + (uint64_t)n]) j--;
        if (j > p) { p = j; continue; }          /* mismatch at j-1 kills starts <= j-1 */
        if (need_any) { record(n, p, 0); need_any = 0; }
        if (d[p] != '0') {
            if (need_clean) record(n, p, 1);
            need_clean = 0;
        }
        if (!need_any && !need_clean) return;
        p++;
    }
}

/*
 * worker() - thread body: claim chunks in order and search them.
 *
 *   Loops until every length is resolved (g_all_done), Ctrl-C (g_stop),
 *   or no chunks remain:
 *     1. claim the next chunk index c with an atomic fetch-add, so chunks
 *        go out in increasing order and the frontier advances smoothly;
 *     2. lazy mode: validate every byte the chunk's windows can read (the
 *        chunk plus 2*nhi-1 bytes past its end; the sniffed head is
 *        skipped);
 *     3. snapshot the current candidates under g_lock;
 *     4. for each length, scan only if this chunk could improve a
 *        candidate (candidate > s) - a length with an earlier repeat
 *        already known costs nothing here;
 *     5. mark_done(c).
 *   All lengths are scanned for one chunk before moving on, so the chunk
 *   is read from disk once and rescanned from RAM for the other lengths.
 *
 *   In:       arg - unused.
 *   Returns:  NULL.
 *   Locking:  takes g_lock briefly per chunk (the snapshot) and through
 *             record() / mark_done().
 *   Fails:    a non-digit byte in lazy mode -> die() (exit status 2).
 *   Notes:    Ctrl-C is honoured between chunks.  The chunk in progress is
 *             finished - milliseconds from cache, up to about a second when
 *             the disk is the bottleneck - and still counted, so the
 *             confirmed frontier stays exact.
 */
static void *worker(void *arg)
{
    (void)arg;
    for (;;) {
        if (atomic_load(&g_all_done) || g_stop) break;
        uint64_t c = atomic_fetch_add(&g_next_chunk, 1);
        if (c >= g_nchunks) break;
        uint64_t s = c * opt.chunk;
        uint64_t e = s + opt.chunk;
        if (e > ND) e = ND;

        if (g_lazy) {
            /* Validate the bytes this chunk can read (windows reach 2n-1
             * digits past the chunk end) before trusting the comparisons. */
            uint64_t ve = e + (uint64_t)(2 * opt.nhi) - 1;
            if (ve > ND) ve = ND;
            uint64_t vs = s < g_sniffed ? g_sniffed : s;
            if (vs < ve) validate_digits(D, vs, ve);
        }

        uint64_t snap_any[MAX_N + 1], snap_clean[MAX_N + 1];
        pthread_mutex_lock(&g_lock);
        for (int n = opt.nlo; n <= opt.nhi; n++) {
            snap_any[n] = R[n].any;
            snap_clean[n] = R[n].clean;
        }
        pthread_mutex_unlock(&g_lock);

        for (int n = opt.nlo; n <= opt.nhi; n++) {
            int need_any = snap_any[n] > s;      /* could this chunk beat it? */
            int need_clean = snap_clean[n] > s;
            if (need_any || need_clean)
                scan_chunk_n(n, s, e, need_any, need_clean);
        }
        mark_done(c);
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/* Progress                                                            */
/* ------------------------------------------------------------------ */
/*
 * print_status() - show progress on stderr (main thread, every -P seconds).
 *
 *   Fields: percent of ND confirmed; confirmed digits / ND; average rate
 *   since the scan started; ETA; the lengths still open.
 *     - "Confirmed" is the frontier (g_searched); it trails the work in
 *       flight by up to about one chunk per thread.
 *     - ETA = remaining digits / average rate, i.e. the time to reach the
 *       end of the digits.  The run ends earlier if every length resolves
 *       first, so it is an upper bound.  Until the first chunk completes
 *       the rate is 0 and the ETA shows 0:00.
 *   On a terminal the line is redrawn in place ("\r" + erase); otherwise
 *   each update is a full line (main() raises -P to >= 30 s then).
 *
 *   In:       g_searched, g_t0, ND, R[].reported, g_unresolved.
 *   Out:      one status line on stderr; sets g_status_shown on a tty.
 *   Returns:  nothing.
 *   Locking:  takes g_lock to read R[] and g_unresolved; prints without it.
 *   Fails:    never.  The open-lengths list is cut off, without an
 *             ellipsis, after ~120 characters (more than ~40 open lengths).
 */
static void print_status(void)
{
    uint64_t done = atomic_load(&g_searched);
    double t = now_sec() - g_t0;
    double rate = t > 0 ? (double)done / t : 0;
    double pct = ND ? 100.0 * (double)done / (double)ND : 100.0;
    char b1[32], b2[32], b3[32], d1[32];
    char left[128] = "";
    int ln = 0, first = 1;
    pthread_mutex_lock(&g_lock);
    int unresolved = g_unresolved;
    for (int n = opt.nlo; n <= opt.nhi && ln < (int)sizeof left - 8; n++) {
        if (R[n].reported) continue;
        ln += snprintf(left + ln, sizeof left - (size_t)ln, "%s%d", first ? "" : ",", n);
        first = 0;
    }
    pthread_mutex_unlock(&g_lock);
    double eta = rate > 0 ? (double)(ND - done) / rate : 0;
    if (g_tty) {
        fprintf(stderr, "\r\033[K%5.1f%%  %s / %s digits  %s/s  ETA %s  searching n=%s ",
                pct, fmt_u64(done, b1, sizeof b1), fmt_u64(ND, b2, sizeof b2),
                fmt_u64((uint64_t)rate, b3, sizeof b3),
                fmt_duration(eta, d1, sizeof d1), unresolved ? left : "-");
        g_status_shown = 1;
    } else {
        fprintf(stderr, "%5.1f%%  %s / %s digits  %s/s  ETA %s  searching n=%s\n",
                pct, fmt_u64(done, b1, sizeof b1), fmt_u64(ND, b2, sizeof b2),
                fmt_u64((uint64_t)rate, b3, sizeof b3),
                fmt_duration(eta, d1, sizeof d1), unresolved ? left : "-");
    }
    fflush(stderr);
}

/* ------------------------------------------------------------------ */
/* Main                                                                */
/* ------------------------------------------------------------------ */
/*
 * parse_lenspec() - parse the -l argument: "N" or "LO-HI" (inclusive).
 *
 *   In:       s - the option argument.
 *   Out:      opt.nlo, opt.nhi.
 *   Returns:  nothing.
 *   Fails:    die() unless it is one or two decimal integers with
 *             1 <= LO <= HI <= MAX_N; e.g. "0", "9-", "12-9", "5x" and
 *             "65" are all rejected.
 *   Notes:    strtol() also accepts leading spaces and a '+'.  A repeated
 *             -l replaces the earlier range.
 */
static void parse_lenspec(const char *s)
{
    char *end;
    long lo = strtol(s, &end, 10);
    long hi = lo;
    if (*end == '-') hi = strtol(end + 1, &end, 10);
    if (*end || lo < 1 || hi < lo || hi > MAX_N)
        die("bad length spec '%s' (want N or LO-HI, 1..%d)", s, MAX_N);
    opt.nlo = (int)lo;
    opt.nhi = (int)hi;
}

/*
 * main() - parse options, map the file, run the workers, report.
 *
 *   Options: see usage().  -n and -C take counts with 1000-based suffixes
 *   (K, M, B or G, T) via parse_count().  -t and -P go through atoi() /
 *   atof(), so a non-numeric -t means "all cores" and a non-numeric -P
 *   means "every 100 ms tick".
 *
 *   Flow:
 *     1. parse options; -p and -l are required;
 *     2. threads default to the number of online CPUs; -P is raised to
 *        30 s when stderr is not a terminal; SIGINT/SIGTERM set g_stop;
 *     3. load_digits(), then clamp ND to -n; at least 2*LO digits needed;
 *     4. open -o for append and write the "# a287994 ..." header;
 *     5. chunk bookkeeping: ceil(ND / chunk) chunks, one flag byte each;
 *     6. start the workers.  The main thread wakes every 100 ms and
 *        redraws the status line every -P seconds until every length is
 *        resolved, the frontier reaches ND, or Ctrl-C;
 *     7. join, then print UNCONFIRMED lines (only possible after Ctrl-C),
 *        the summary table (stdout), run statistics (stderr) and the -o
 *        footer.
 *
 *   Returns:  0 when the run finished, whether or not repeats were found;
 *             130 after SIGINT/SIGTERM.  usage() exits 1; die() exits 2.
 *   Fails:    die() on a bad -n/-C/-l value, too few digits, an -o file
 *             that cannot be opened, out of memory, or a pthread_create
 *             failure (threads already started end with the process).
 *   Notes:
 *     - After Ctrl-C, results printed before it are exact.  An UNCONFIRMED
 *       candidate is a genuine doubled block, so an upper bound on a(n),
 *       but an earlier one may sit in the unfinished chunks.  The -o file
 *       gets its "# done" footer even then; only stderr says "interrupted".
 *       A second Ctrl-C exits at once (status 130) with no summary.
 *     - The summary table shows the "any" reading and flags blocks with a
 *       leading zero; the result lines carry the full two-reading report.
 *     - A tiny -C is legal but slow: one flag byte and two lock round
 *       trips per chunk.  A -C larger than ND leaves a single chunk, so
 *       only one thread does any work.
 */
int main(int argc, char **argv)
{
    int c;
    while ((c = getopt(argc, argv, "p:l:n:t:o:P:C:h")) != -1) {
        switch (c) {
        case 'p': opt.pifile = optarg; break;
        case 'l': parse_lenspec(optarg); break;
        case 'n': if (parse_count(optarg, &opt.limit)) die("bad -n '%s'", optarg); break;
        case 't': opt.threads = atoi(optarg); break;
        case 'o': opt.outfile = optarg; break;
        case 'P': opt.progress_secs = atof(optarg); break;
        case 'C': if (parse_count(optarg, &opt.chunk) || opt.chunk == 0) die("bad -C '%s'", optarg); break;
        default: usage(argv[0]);
        }
    }
    if (!opt.pifile || !opt.nlo) usage(argv[0]);
    if (opt.threads <= 0) {
        long nc = sysconf(_SC_NPROCESSORS_ONLN);
        opt.threads = nc > 0 ? (int)nc : 1;
    }
    g_tty = isatty(2);
    if (!g_tty && opt.progress_secs < 30) opt.progress_secs = 30;
    install_signals();

    load_digits();
    if (opt.limit < ND) ND = opt.limit;
    if (ND < (uint64_t)(2 * opt.nlo))
        die("only %" PRIu64 " digits available - need at least %d", ND, 2 * opt.nlo);

    if (opt.outfile) {
        g_out = fopen(opt.outfile, "a");
        if (!g_out) die("cannot open output file '%s': %s", opt.outfile, strerror(errno));
    }

    char b1[32], b2[32];
    fprintf(stderr, "a287994: scanning %s digits of pi from '%s' for n=%d..%d, %d thread%s, %s-digit chunks\n",
            fmt_u64(ND, b1, sizeof b1), opt.pifile, opt.nlo, opt.nhi,
            opt.threads, opt.threads == 1 ? "" : "s",
            fmt_u64(opt.chunk, b2, sizeof b2));
    if (g_out) {
        fprintf(g_out, "# a287994 -p %s -l %d-%d -n %" PRIu64 " -t %d\n",
                opt.pifile, opt.nlo, opt.nhi, ND, opt.threads);
        fflush(g_out);
    }

    for (int n = 0; n <= MAX_N; n++) { R[n].any = R[n].clean = NOPOS; }
    g_unresolved = opt.nhi - opt.nlo + 1;
    g_nchunks = (ND + opt.chunk - 1) / opt.chunk;
    if (g_nchunks == 0) g_nchunks = 1;
    g_chunk_done = calloc((size_t)g_nchunks, 1);
    if (!g_chunk_done) die("out of memory for %" PRIu64 " chunk flags", g_nchunks);

    g_t0 = now_sec();
    pthread_t *tid = calloc((size_t)opt.threads, sizeof *tid);
    if (!tid) die("out of memory");
    for (int t = 0; t < opt.threads; t++)
        if (pthread_create(&tid[t], NULL, worker, NULL))
            die("pthread_create failed");

    /* Tick fast so completion is noticed promptly; print at -P intervals. */
    struct timespec ts = { 0, 100 * 1000 * 1000 };
    double next_print = now_sec() + opt.progress_secs;
    while (!atomic_load(&g_all_done) && !g_stop &&
           atomic_load(&g_searched) < ND) {
        nanosleep(&ts, NULL);
        if (now_sec() >= next_print) {
            print_status();
            next_print = now_sec() + opt.progress_secs;
        }
    }
    for (int t = 0; t < opt.threads; t++) pthread_join(tid[t], NULL);
    clear_status();

    double dt = now_sec() - g_t0;
    uint64_t searched = atomic_load(&g_searched);
    if (g_stop) fprintf(stderr, "interrupted - partial results up to %s digits are exact\n",
                        fmt_u64(searched, b1, sizeof b1));

    /* Anything never reported (only possible on interrupt): show best guess. */
    pthread_mutex_lock(&g_lock);
    for (int n = opt.nlo; n <= opt.nhi; n++) {
        if (R[n].reported) continue;
        clear_status();
        if (R[n].any == NOPOS)
            printf("n=%-2d  UNCONFIRMED: no repeat found in first %s searched digits\n",
                   n, fmt_u64(searched, b1, sizeof b1));
        else
            printf("n=%-2d  UNCONFIRMED (interrupted): best candidate so far at position %" PRIu64 "\n",
                   n, R[n].any + 1);
    }
    pthread_mutex_unlock(&g_lock);

    printf("\nSummary (positions are 1-based after the decimal point):\n");
    printf("  n    A287994 (position)    A290977 (value)\n");
    for (int n = opt.nlo; n <= opt.nhi; n++) {
        char vb[MAX_N + 1];
        if (R[n].any == NOPOS) {
            printf(" %2d    %-20s  not found in %s digits\n", n, "-",
                   fmt_u64(searched, b1, sizeof b1));
            continue;
        }
        memcpy(vb, D + R[n].any, (size_t)n); vb[n] = 0;
        printf(" %2d    %-20" PRIu64 "  %s%s%s\n", n, R[n].any + 1, vb,
               R[n].reported ? "" : "  (unconfirmed)",
               vb[0] == '0' ? "  [leading zero!]" : "");
    }
    fprintf(stderr, "scanned %s digits in %.1fs (%s digits/s), peak RSS %.0f MB\n",
            fmt_u64(searched, b1, sizeof b1), dt,
            fmt_u64(dt > 0 ? (uint64_t)((double)searched / dt) : 0, b2, sizeof b2),
            peak_rss_mb());
    if (g_out) {
        fprintf(g_out, "# done: scanned %" PRIu64 " digits in %.1fs\n", searched, dt);
        fclose(g_out);
    }
    if (g_map) munmap(g_map, g_map_len);
    return g_stop ? 130 : 0;
}
