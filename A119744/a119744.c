/*
 * a119744.c - explore OEIS A119744 and the "position in pi" map behind it.
 *
 * THE PROBLEM
 *
 * Write pi as one string of digits and number them from 1, so the leading
 * 3 is position 1:
 *
 *     position  1 2 3 4 5 6 7 8 9 10 11 ...
 *     digit     3 1 4 1 5 9 2 6 5  3  5 ...
 *
 * Let f(n) be the position where the decimal string of n first begins
 * (OEIS A032445). A119744 iterates f starting from 13:
 *
 *     a(1) = 13,  a(n) = f(a(n-1)):  13, 111, 154, 3645, 2699, ...
 *
 * because "13" first appears at position 111, "111" at 154, and so on.
 * Any seed s gives a sequence s, f(s), f(f(s)), ... (the OEIS entry calls
 * it "s<seed>"), and because f is a function each one must either
 *
 *   loop     revisit one of its own values and cycle forever
 *            (1 -> 2 -> 7 -> 14 -> 2 -> ...),
 *   join     reach a value an earlier seed's sequence already produced,
 *            after which the two continue identically, or
 *   run out  reach a value whose first occurrence lies beyond the digits
 *            searched, leaving its fate unknown ("unbounded" in the output).
 *
 * THE TECHNIQUE
 *
 * Each f(n) is computed by streaming the digit file from its start through
 * a Knuth-Morris-Pratt matcher for the string of n and stopping at the
 * first match (find_first). Nothing is indexed or held in memory beyond one
 * read buffer, so the file can be many terabytes. The cost is I/O: a term
 * found at position p costs a scan of about p digits, every search starts
 * over from the beginning of the file, and a sequence that runs out ends
 * with a scan of the whole file (or of the -n limit).
 *
 * Loops are caught by remembering the current sequence's terms. In a range
 * run (-s lo-hi) the terms of every finished seed are remembered too, so a
 * later seed stops as soon as it joins one, and the end-of-run summary
 * classifies each seed by the fate of the sequence it joined.
 *
 * INPUT, OUTPUT, EXIT STATUS
 *
 * Usage: a119744 [-s seed|lo-hi] [-n digits] [--max terms] [-b bufMB]
 *                [--short] pifile
 *
 * pifile holds pi's digits as text. Non-digit bytes ("3.", newlines,
 * spaces) are skipped and do not count as positions. A file whose digits
 * start "31" is used as-is; one that starts "14" (decimals only) gets a
 * synthetic leading 3 so positions keep the convention above. Anything
 * else draws a warning and is used as-is, with position 1 being the
 * file's first digit, so digit files of other constants work too.
 *
 * Results go to stdout: an "a(n) = ..." line per term by default, or one
 * comma-separated line per seed with --short. While a long search runs, a
 * progress line is shown on stderr if stderr is a terminal. It gets a row
 * of its own, below any unfinished --short line, and is erased when the
 * search ends.
 *
 * Exit status: 0 on success, including sequences that ran out of digits;
 *              1 if the file can't be opened or has no digits, a read
 *                fails, or memory runs out;
 *              2 on a bad command line.
 *
 * PORTABILITY AND LIMITS
 *
 * POSIX only (macOS, Linux): uses fseeko, fstat, isatty, and ioctl. On
 * 32-bit Linux, build with -D_FILE_OFFSET_BITS=64 so files over 2 GiB can
 * be sought. The file must be seekable because every search rewinds it;
 * pipes and process substitution fail with "Illegal seek". Seeds and terms
 * are uint64_t. The progress line uses standard ANSI terminal controls and
 * is skipped when TERM is unset or "dumb".
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <inttypes.h>
#include <errno.h>
#include <stdarg.h>

#ifndef _WIN32
#include <fcntl.h>
#include <unistd.h>
#include <sys/ioctl.h>
#include <sys/stat.h>
#endif

/*
 * Room for the decimal string of any uint64_t (at most 20 digits) plus its
 * terminating NUL. Sizes both the pattern buffer and the KMP table.
 */
#define MAX_PAT 24

/*
 * Bytes per read in find_first(), set by -b (1 to 4096 MiB). 8 MiB keeps
 * the read() call count low enough that a fast SSD, not syscall overhead,
 * sets the pace. It also sets how often the progress line can change,
 * since progress is checked once per buffer.
 */
static size_t buf_size = 8u << 20;

/*
 * Searches that end before this many digits never show the progress line:
 * they take a fraction of a second, and the line would only flicker.
 */
#define PROGRESS_MIN (16u << 20)

/* Where the progress line is drawn: nowhere, at the cursor, or at the start
 * of the row below the cursor. */
enum { PROG_OFF, PROG_HERE, PROG_BELOW };

/*
 * The progress line for one search. main() sets total once and line_len
 * before each search; progress_show() and progress_clear() manage the rest.
 */
struct progress {
    uint64_t total;   /* digits that 100% stands for; 0 = never draw */
    size_t line_len;  /* length of the unfinished --short line on stderr's
                         terminal; 0 if there is none there */
    int where;        /* PROG_OFF, PROG_HERE, or PROG_BELOW */
    int len;          /* characters of progress text on screen */
    size_t col;       /* PROG_BELOW: column where the --short line ends */
    uint32_t tenth;   /* percentage on screen in tenths, (uint32_t)-1 if
                         none yet */
};

/*
 * progress_show - draw the progress line, or update the one on screen.
 *
 * Inputs:   p     - the search's progress state.
 *           pat   - the digit string being searched for, shown in the line.
 *           tenth - progress in tenths of a percent, 0 to 1000.
 * Outputs:  text and cursor controls on stderr; sets p->where, p->len,
 *           and p->col.
 *
 * Function: the line must not overwrite anything on screen, and in --short
 *   mode the cursor's row holds the unfinished sequence line. So the first
 *   call picks a spot from the terminal width and p->line_len:
 *     - If the row is empty, or the sequence line ends exactly at the right
 *       margin (so the next character starts a new row anyway), the line
 *       is drawn at the cursor (PROG_HERE).
 *     - Otherwise it goes at the start of the row below (PROG_BELOW), and
 *       progress_clear() later returns the cursor to the end of the
 *       sequence line.
 *   Later calls step back over the old text and write the new text in its
 *   place. The text is at most 40 columns ("searching \"" + 20 digits +
 *   "\": 100.0%"). Uses standard ANSI controls: cursor back (ESC [ n D)
 *   and erase to end of line (ESC [ K); progress_clear() adds erase
 *   characters (ESC [ n X), cursor up (ESC [ A), and cursor to column
 *   (ESC [ n G).
 *
 * Failure modes:
 *   - Terminals 40 columns wide or narrower get no progress line: the text
 *     could wrap, and wrapped text can't be stepped back over.
 *   - It relies on the cursor being where the program's own output left
 *     it. Resizing the terminal during a search, or a pipe on stdout that
 *     doesn't lead to this terminal (main() assumes pipes do, for
 *     "| tee"), can leave later progress lines or the shell prompt a few
 *     columns off. Results written to files and pipes are never affected.
 */
static void progress_show(struct progress *p, const char *pat, uint32_t tenth)
{
    char text[64];
    int n = snprintf(text, sizeof text, "searching \"%s\": %u.%u%%",
                     pat, tenth / 10, tenth % 10);

    if (p->where == PROG_OFF) {
        size_t width = 80;
#ifdef TIOCGWINSZ
        struct winsize ws;
        if (ioctl(fileno(stderr), TIOCGWINSZ, &ws) == 0 && ws.ws_col > 0)
            width = ws.ws_col;
#endif
        if (width <= 40) return;
        p->col = p->line_len % width;
        if (p->col == 0) {
            p->where = PROG_HERE;
        } else {
            fputc('\n', stderr);
            p->where = PROG_BELOW;
        }
    } else {
        fprintf(stderr, "\033[%dD", p->len);
    }
    fprintf(stderr, "%s\033[K", text);
    p->len = n;
}

/*
 * progress_clear - erase the progress line, if one is drawn, and put the
 *                  cursor back where the next stdout character belongs.
 *
 * Inputs:   p - the search's progress state.
 * Outputs:  cursor controls on stderr; p->where is reset to PROG_OFF.
 *
 * Function: steps back over the text and erases exactly those characters
 *   (ESC [ n X). Erasing to the end of the row instead would, at column 0,
 *   make some terminals (tmux, for one) forget that the row above
 *   soft-wraps into this one, so a --short line that exactly filled a row
 *   would later copy and reflow as two lines. For PROG_BELOW it then moves
 *   up a row and over to the column where the unfinished --short line
 *   ends, so the next term continues that line. Does nothing when no line
 *   is drawn, so it is safe to call on every exit path of a search.
 *
 * Failure modes: none reported. A failed write to stderr only leaves stale
 *   text on the terminal; it cannot affect results.
 */
static void progress_clear(struct progress *p)
{
    if (p->where == PROG_OFF) return;
    fprintf(stderr, "\033[%dD\033[%dX", p->len, p->len);
    if (p->where == PROG_BELOW)
        fprintf(stderr, "\033[A\033[%zuG", p->col + 1);
    p->where = PROG_OFF;
}

/*
 * find_first - find where a digit string first occurs in pi.
 *
 * Inputs:
 *   f            the pi file. Must be seekable: it is rewound to offset 0
 *                on every call.
 *   pat, m       the pattern, a NUL-terminated string of m decimal digits
 *                with 1 <= m < MAX_PAT.
 *   prepend3     nonzero to feed a synthetic '3' ahead of the file's
 *                digits, for files that hold only the decimals "1415...".
 *   limit        maximum number of digits to search, counting the
 *                synthetic 3 if any; 0 means search to end of file. A match
 *                counts only if it ends within the first `limit` digits.
 *   prog         progress-line settings and state (struct progress). Its
 *                drawing state is reset on entry, and any line drawn is
 *                erased before returning.
 *   buf          scratch buffer of buf_size bytes.
 *   digits_seen  out: digits consumed when the search stopped. After a
 *                match this is the position of the match's last digit;
 *                after a miss it is the number of digits searched (the
 *                file's digit count, or `limit`). Not set on error.
 *
 * Returns:
 *   > 0  the 1-based position where the first occurrence begins, counting
 *        pi's leading 3 as position 1.
 *     0  no occurrence in the digits searched.
 *    -1  seek or read error; errno says why.
 *
 * Function: Knuth-Morris-Pratt matching. fail[i] is the length of the
 *   longest proper prefix of pat[0..i-1] that is also its suffix. The scan
 *   keeps k, the length of the longest pattern prefix ending at the
 *   current digit, and on a mismatch falls back through fail[] instead of
 *   re-reading input, so the file is read exactly once, front to back, in
 *   buf_size chunks. Every match has length m, so the first match to end
 *   is also the first to begin.
 *
 * Cost: time and I/O proportional to the position found (or to the whole
 *   search range on a miss); memory is fixed. Searches don't share work,
 *   so rescanning the same prefix repeatedly is fast only while the OS
 *   page cache still holds it.
 *
 * Failure modes:
 *   - A non-seekable stream (pipe, FIFO, terminal) makes fseeko fail:
 *     returns -1 with errno ESPIPE ("Illegal seek").
 *   - A read error (failing disk, network file system dropping out)
 *     returns -1.
 *   - Nothing checks that the digits really are pi beyond main()'s look
 *     at the first two.
 *   - The progress line measures digits consumed against prog->total,
 *     which main() takes from the file size in bytes. A file with
 *     non-digit bytes (line breaks every N digits, say) therefore finishes
 *     a full scan below 100%. The percentage math overflows past about
 *     1.8e16 digits, far beyond any existing pi file.
 */
static int64_t find_first(FILE *f, const char *pat, int m, int prepend3,
                          uint64_t limit, struct progress *prog,
                          unsigned char *buf, uint64_t *digits_seen)
{
    int fail[MAX_PAT + 1];
    int k = 0;               /* current KMP state */
    uint64_t pos = 0;        /* digits consumed so far */

    /* KMP failure function */
    fail[0] = fail[1] = 0;
    for (int i = 1; i < m; i++) {
        int j = fail[i];
        while (j && pat[i] != pat[j]) j = fail[j];
        fail[i + 1] = (pat[i] == pat[j]) ? j + 1 : 0;
    }

    prog->where = PROG_OFF;
    prog->tenth = (uint32_t)-1;

    if (fseeko(f, 0, SEEK_SET) != 0) return -1;

    if (prepend3) {
        pos = 1;
        while (k && pat[k] != '3') k = fail[k];
        if (pat[k] == '3') k++;
        if (k == m) return 1;   /* pattern was "3" itself */
        if (limit && pos >= limit) { *digits_seen = pos; return 0; }
    }

    for (;;) {
        size_t got = fread(buf, 1, buf_size, f);
        if (got == 0) {
            if (ferror(f)) { progress_clear(prog); return -1; }
            break;  /* EOF */
        }
        for (size_t i = 0; i < got; i++) {
            unsigned char c = buf[i];
            if (c < '0' || c > '9') continue;  /* skip ".", newlines, ... */
            pos++;
            while (k && pat[k] != (char)c) k = fail[k];
            if (pat[k] == (char)c) k++;
            if (k == m) {
                progress_clear(prog);
                *digits_seen = pos;
                return (int64_t)(pos - (uint64_t)m + 1);
            }
            if (limit && pos >= limit) {
                progress_clear(prog);
                *digits_seen = pos;
                return 0;
            }
        }
        if (prog->total && pos >= PROGRESS_MIN) {
            uint32_t tenth = (uint32_t)((pos * 1000) / prog->total);
            if (tenth > 1000) tenth = 1000;
            if (tenth != prog->tenth) {
                progress_show(prog, pat, tenth);
                prog->tenth = tenth;
            }
        }
    }
    progress_clear(prog);
    *digits_seen = pos;
    return 0;
}

/*
 * parse_amount - parse a digit count written like "5000000", "500M",
 *                "2.5b", or "1e10".
 *
 * Inputs:   s - the option's argument string.
 * Returns:  the value, rounded toward zero, or 0 on any error. 0 is never
 *           a useful digit limit, so it doubles as the error value and
 *           the caller rejects it.
 *
 * Function: strtod() reads the number, so plain integers, decimals, and
 *   e-notation all work. One optional suffix then scales it, ignoring
 *   case: K = 1e3, M = 1e6, B = 1e9, T = 1e12. A double holds every
 *   integer up to 2^53 (about 9e15) exactly, so counts like "4T" or
 *   "1e13" convert without rounding.
 *
 * Failure modes (each returns 0):
 *   - no number at all, or anything after the suffix ("12x", "5MB");
 *   - negative, NaN, or infinite values;
 *   - values that round down to 0 ("0.4") or exceed 1.8e19, just under
 *     UINT64_MAX.
 *   strtod also accepts leading whitespace and hex floats ("0x10"); both
 *   are harmless here.
 */
static uint64_t parse_amount(const char *s)
{
    char *end;
    double v = strtod(s, &end);
    if (end == s || !(v >= 0)) return 0;  /* !(v >= 0) also catches NaN */
    switch (*end) {
    case 'k': case 'K': v *= 1e3;  end++; break;
    case 'm': case 'M': v *= 1e6;  end++; break;
    case 'b': case 'B': v *= 1e9;  end++; break;
    case 't': case 'T': v *= 1e12; end++; break;
    default: break;  /* plain number or e-notation, handled by strtod */
    }
    if (*end != '\0' || v > 1.8e19) return 0;
    return (uint64_t)v;
}

/*
 * usage - print the option summary to stderr.
 *
 * Inputs:   argv0 - the program name as invoked, shown in the first line.
 * Outputs:  text on stderr only. The caller chooses the exit status
 *           (0 for -h, 2 for a bad command line).
 * Failure modes: none.
 */
static void usage(const char *argv0)
{
    fprintf(stderr,
        "usage: %s [-s seed] [-n digits] [--max terms] [-b bufMB] [--short] pifile\n"
        "  -s seed      starting term (default 13, i.e. A119744), or a\n"
        "               range like 1-15 to run each seed in turn; a\n"
        "               sequence that reaches a value from an earlier\n"
        "               seed stops with \"(seq nnn offset mmm)\"\n"
        "  -n digits    search at most this many digits of pi, so a large\n"
        "               file can be probed shallowly (default: whole file);\n"
        "               accepts K/M/B/T suffixes and e-notation, e.g.\n"
        "               500M, 2.5b, 1e10\n"
        "  --max terms  stop after this many terms (default: until loop,\n"
        "               join, or term not found)\n"
        "  -b bufMB     read buffer size in MiB (default 8)\n"
        "  --short      print terms comma-separated on one line; on a loop\n"
        "               just stop; if a term isn't found print \">n\" where\n"
        "               n is the number of pi digits searched\n"
        "  pifile       pi digits as text; may start with \"3.\", \"3\", or\n"
        "               \"14...\"; non-digit bytes are ignored; streamed,\n"
        "               never loaded into memory\n", argv0);
}

/* Characters printed so far on the current --short output line, which
 * stays open while its next term is searched for. */
static size_t out_col;

/*
 * outf - printf() to stdout for --short output, tracking out_col.
 *
 * Inputs:   fmt, ... - as for printf(); the text must not contain a
 *           newline (main() ends lines itself and resets out_col).
 * Outputs:  the text on stdout; out_col grows by its length.
 *
 * Function: the progress line needs the open line's length to find where
 *   the cursor is, so every --short write goes through here.
 *
 * Failure modes: a failed write adds nothing to out_col. The count only
 *   steers where the progress line is drawn; it never affects results.
 */
static void outf(const char *fmt, ...)
{
    va_list ap;
    va_start(ap, fmt);
    int r = vprintf(fmt, ap);
    va_end(ap);
    if (r > 0) out_col += (size_t)r;
}

/*
 * main - parse the command line, then iterate f for each requested seed.
 *
 * Inputs:  the command line described in usage(). Defaults: seed 13
 *          (A119744 itself), the whole file, unlimited terms, an 8 MiB
 *          buffer, and the verbose one-line-per-term output.
 * Outputs: results on stdout; warnings, errors, and progress on stderr;
 *          the exit status described at the top of this file.
 *
 * Function, in order:
 *   1. Parse and check the options.
 *   2. Open the file, allocate the read buffer, and work out what 100%
 *      means for the progress line.
 *   3. Look at the file's first two digits to decide whether it includes
 *      pi's leading 3.
 *   4. For each seed, compute terms until the sequence loops, joins an
 *      earlier seed's sequence, runs out of digits, or reaches --max.
 *      Each term is printed (and flushed) as soon as it is known, so a
 *      long run can be watched or interrupted without losing results.
 *   5. After each seed, record how it ended and add its terms to the
 *      table later seeds are checked against for joins.
 *   6. After a range, print the summary.
 *
 * Failure modes:
 *   - A bad option prints usage and exits 2. That includes a seed that
 *     is negative, overflows uint64_t, or equals UINT64_MAX (the seed
 *     loop's `seed <= seed_hi` test could never end there).
 *   - --max values are not checked: 0, a negative number, or text all
 *     mean "unlimited", which is also the default.
 *   - A read error mid-run prints the error, finishes the current output
 *     line, skips any remaining seeds and the summary, and exits 1. Lines
 *     already printed are complete and correct.
 *   - Running out of memory exits 1 at once; output so far stands.
 *   - --max stops a sequence before its last printed term is checked for
 *     a loop or join, so that term is never reported as one and is not
 *     added to the join table. Seeds cut off this way are counted as
 *     "undetermined" in the summary.
 *   - The loop and join checks are linear scans. The loop check is tiny
 *     (the longest sequence in a 10^11-digit survey of seeds 1-1000 has
 *     82 terms), but every term is compared with every earlier seed's
 *     terms, so the join check grows quadratically with the total term
 *     count. That is negligible next to the I/O for ranges of a few
 *     thousand seeds, but ranges of 10^5 seeds and up spend real CPU
 *     time there.
 *   - A range needs 2 bytes per seed up front plus 24 bytes per distinct
 *     term; a range too big for that fails with "out of memory".
 */
int main(int argc, char **argv)
{
    uint64_t seed_lo = 13, seed_hi = 13;
    uint64_t max_terms = 0;    /* 0 = unlimited */
    uint64_t digit_limit = 0;  /* 0 = whole file */
    int short_mode = 0;
    const char *path = NULL;

    /* ---- 1. Command line ---- */
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--short")) {
            short_mode = 1;
        } else if (!strcmp(argv[i], "-s") && i + 1 < argc) {
            char *end;
            seed_lo = strtoull(argv[++i], &end, 10);
            if (*end == '-') {
                seed_hi = strtoull(end + 1, &end, 10);
            } else {
                seed_hi = seed_lo;
            }
            /* strtoull wraps a leading '-' around to a huge value and
             * saturates overflow at UINT64_MAX, where the seed loop's
             * `seed <= seed_hi` test could never fail. */
            if (*end != '\0' || seed_hi < seed_lo || seed_hi == UINT64_MAX
                    || argv[i][0] == '-') {
                fprintf(stderr, "bad seed or seed range: %s\n", argv[i]);
                usage(argv[0]); return 2;
            }
        } else if (!strcmp(argv[i], "-n") && i + 1 < argc) {
            digit_limit = parse_amount(argv[++i]);
            if (digit_limit == 0) {
                fprintf(stderr, "bad digit count: %s\n", argv[i]);
                usage(argv[0]); return 2;
            }
        } else if (!strcmp(argv[i], "--max") && i + 1 < argc) {
            max_terms = strtoull(argv[++i], NULL, 10);
        } else if (!strcmp(argv[i], "-b") && i + 1 < argc) {
            uint64_t mb = strtoull(argv[++i], NULL, 10);
            if (mb == 0 || mb > 4096) { usage(argv[0]); return 2; }
            buf_size = (size_t)mb << 20;
        } else if (!strcmp(argv[i], "-h") || !strcmp(argv[i], "--help")) {
            usage(argv[0]); return 0;
        } else if (!path) {
            path = argv[i];
        } else {
            usage(argv[0]); return 2;
        }
    }
    if (!path) { usage(argv[0]); return 2; }

    /* ---- 2. File, buffer, progress total ---- */
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s: %s\n", path, strerror(errno)); return 1; }

    unsigned char *buf = malloc(buf_size);
    if (!buf) { fprintf(stderr, "cannot allocate %zu-byte buffer\n", buf_size); return 1; }
    setvbuf(f, NULL, _IONBF, 0);  /* we do our own buffering */
#ifdef POSIX_FADV_SEQUENTIAL
    posix_fadvise(fileno(f), 0, 0, POSIX_FADV_SEQUENTIAL);
#endif

    /* The stderr progress line. Its total is the number of digits a search
     * can cover: the file size in bytes (a close-enough estimate of the
     * digit count), or the -n limit if smaller. It stays 0, disabling the
     * line, when stderr is not a terminal, the terminal can't take cursor
     * controls (TERM unset or "dumb"), or the size is unknown (block
     * devices report 0) and no -n limit was given. */
    struct progress prog = {0};
    int out_on_tty = 0;  /* --short lines show on stderr's terminal */
#ifndef _WIN32
    const char *term = getenv("TERM");
    if (isatty(fileno(stderr)) && term && strcmp(term, "dumb") != 0) {
        struct stat st;
        if (fstat(fileno(f), &st) == 0 && st.st_size > 0)
            prog.total = (uint64_t)st.st_size;
        if (digit_limit && (prog.total == 0 || digit_limit < prog.total))
            prog.total = digit_limit;

        /* stdout output lands on this terminal if stdout is the same
         * terminal, and probably does if stdout is a pipe ("| tee"). A
         * regular file or another device never shows here. */
        struct stat so, se;
        if (fstat(fileno(stdout), &so) == 0 && fstat(fileno(stderr), &se) == 0)
            out_on_tty = isatty(fileno(stdout))
                ? so.st_rdev == se.st_rdev
                : S_ISFIFO(so.st_mode) || S_ISSOCK(so.st_mode);
    }
#endif

    /* ---- 3. Does the file include pi's leading 3? ----
     * Peek at the first two digit characters. Only these two are checked,
     * so a file of some other constant that happens to start "31" or "14"
     * is not flagged. find_first() rewinds before every search, so this
     * read does not disturb positions. */
    int prepend3 = 0;
    {
        int d1 = -1, d2 = -1, c;
        while ((c = fgetc(f)) != EOF) {
            if (c >= '0' && c <= '9') {
                if (d1 < 0) d1 = c;
                else { d2 = c; break; }
            }
        }
        if (d1 < 0) { fprintf(stderr, "%s contains no digits\n", path); return 1; }
        if (d1 == '3' && d2 == '1') {
            prepend3 = 0;
        } else if (d1 == '1' && d2 == '4') {
            prepend3 = 1;
            fprintf(stderr, "note: file starts \"14...\"; supplying the "
                            "leading 3 so positions match OEIS.\n");
        } else {
            fprintf(stderr, "warning: file digits start \"%c%c...\", which "
                            "looks like neither \"31\" nor \"14\"; using it "
                            "as-is.\n", d1, d2 < 0 ? '?' : d2);
        }
    }

    /* Terms of the current sequence, in order: seen[i] is a(i+1). Used for
     * loop detection and, once the seed finishes, copied into gseen. */
    uint64_t *seen = NULL;
    size_t nseen = 0, capseen = 0;

    /* Every term of every finished seed in this run, as (value, seed,
     * 1-based index in that seed's sequence), so later seeds can stop as
     * soon as they join one. A sequence stops at its first already-known
     * value, so the values are all distinct and each is credited to the
     * earliest seed that reached it. */
    struct gterm { uint64_t val, seed, idx; };
    struct gterm *gseen = NULL;
    size_t ngseen = 0, capgseen = 0;

    /* How each seed ended, for the summary. raw_arr records how the
     * sequence itself stopped; res_arr follows a join to the fate of the
     * sequence it joined. Joins only point back to earlier seeds, which
     * are already resolved, so res_arr never holds R_JOIN. */
    enum {
        R_LOOP,     /* revisited one of its own terms */
        R_UNBOUND,  /* a term was not found in the digits searched */
        R_JOIN,     /* reached a term of an earlier seed's sequence */
        R_TRUNC     /* stopped by --max before its fate was known */
    };
    size_t nseeds = (size_t)(seed_hi - seed_lo) + 1;
    unsigned char *raw_arr = malloc(nseeds);
    unsigned char *res_arr = malloc(nseeds);
    if (!raw_arr || !res_arr) { fprintf(stderr, "out of memory\n"); return 1; }
    uint64_t file_digits = 0;  /* digits a failed search covered, for the
                                  summary heading; 0 until one fails */

    /* ---- 4. Iterate each seed ---- */
    int exit_code = 0;
    int multi = seed_hi > seed_lo;
    for (uint64_t seed = seed_lo; seed <= seed_hi && exit_code == 0; seed++) {
        nseen = 0;
        int raw = R_TRUNC;       /* outcome if we fall out via max_terms */
        uint64_t jt = seed;      /* join target when raw == R_JOIN */
        uint64_t term = seed;
        if (short_mode) {
            if (multi) outf("s%" PRIu64 ": ", seed);
            outf("%" PRIu64, term);
        } else {
            if (multi) printf("=== seed %" PRIu64 " ===\n", seed);
            printf("a(1) = %" PRIu64 "\n", term);
        }
        fflush(stdout);

        /* Each pass takes term = a(n-1), checks whether it closes a loop
         * or joins an earlier seed, and if not searches for a(n). */
        for (uint64_t n = 2; ; n++) {
            if (max_terms && n > max_terms) {
                if (short_mode)
                    outf(",...");
                else
                    printf("stopped: reached max terms (%" PRIu64 ")\n", max_terms);
                break;
            }

            /* record previous term, checking for a loop */
            int looped = 0;
            for (size_t i = 0; i < nseen; i++) {
                if (seen[i] == term) {
                    if (short_mode) {
                        outf(" (loops)");
                    } else {
                        size_t cyclen = nseen - i;
                        printf("loop detected: a(%zu) = a(%" PRIu64 ") = %" PRIu64
                               "  (cycle length %zu: ", i + 1, n - 1, term, cyclen);
                        for (size_t j = i; j < nseen; j++)
                            printf("%s%" PRIu64, j > i ? "," : "", seen[j]);
                        printf(")\n");
                    }
                    raw = R_LOOP;
                    looped = 1;
                    break;
                }
            }
            if (looped) break;

            /* does this term join an earlier seed's sequence? */
            for (size_t i = 0; i < ngseen; i++) {
                if (gseen[i].val == term) {
                    if (short_mode)
                        outf(" (seq %" PRIu64 " offset %" PRIu64 ")",
                             gseen[i].seed, gseen[i].idx);
                    else
                        printf("join detected: a(%" PRIu64 ") = %" PRIu64
                               " = term %" PRIu64 " of the seed-%" PRIu64
                               " sequence; it continues identically from there.\n",
                               n - 1, term, gseen[i].idx, gseen[i].seed);
                    raw = R_JOIN;
                    jt = gseen[i].seed;
                    looped = 1;
                    break;
                }
            }
            if (looped) break;

            if (nseen == capseen) {
                capseen = capseen ? capseen * 2 : 64;
                seen = realloc(seen, capseen * sizeof *seen);
                if (!seen) { fprintf(stderr, "out of memory\n"); return 1; }
            }
            seen[nseen++] = term;

            char pat[MAX_PAT];
            int m = snprintf(pat, sizeof pat, "%" PRIu64, term);

            uint64_t digits_seen = 0;
            prog.line_len = (short_mode && out_on_tty) ? out_col : 0;
            int64_t pos = find_first(f, pat, m, prepend3, digit_limit,
                                     &prog, buf, &digits_seen);
            if (pos < 0) {
                fprintf(stderr, "read error on %s: %s\n", path, strerror(errno));
                exit_code = 1;
                break;
            }
            if (pos == 0) {
                raw = R_UNBOUND;
                file_digits = digits_seen;
                if (short_mode)
                    outf(",>%" PRIu64, digits_seen);
                else
                    printf("stopped: \"%s\" not found in the first %" PRIu64
                           " digits of the file; a larger pi file is needed.\n",
                           pat, digits_seen);
                break;
            }
            term = (uint64_t)pos;
            if (short_mode)
                outf(",%" PRIu64, term);
            else
                printf("a(%" PRIu64 ") = %" PRIu64 "   (\"%s\" found at position %"
                       PRIu64 ", scanned %" PRIu64 " digits)\n",
                       n, term, pat, term, digits_seen);
            fflush(stdout);
        }
        if (short_mode) {
            putchar('\n');
            out_col = 0;
        }

        /* ---- 5. Record the outcome; register terms for later joins ---- */
        raw_arr[seed - seed_lo] = (unsigned char)raw;
        res_arr[seed - seed_lo] =
            (raw == R_JOIN) ? res_arr[jt - seed_lo] : (unsigned char)raw;

        /* A sequence stops on its first already-known value, so every
         * recorded term here is globally new — no dup check needed. */
        for (size_t i = 0; i < nseen; i++) {
            if (ngseen == capgseen) {
                capgseen = capgseen ? capgseen * 2 : 64;
                gseen = realloc(gseen, capgseen * sizeof *gseen);
                if (!gseen) { fprintf(stderr, "out of memory\n"); return 1; }
            }
            gseen[ngseen].val = seen[i];
            gseen[ngseen].seed = seed;
            gseen[ngseen].idx = (uint64_t)i + 1;
            ngseen++;
        }
    }

    /* ---- 6. Summary for a range ----
     * "unbounded" counts every seed whose sequence (directly or through
     * joins) ran out of digits; it splits into the distinct sequences that
     * hit the end of the search themselves and the seeds that joined one.
     * The seed lists are left out for ranges over 25 seeds to keep the
     * output readable. */
    if (multi && exit_code == 0) {
        int c_loop = 0, c_unb = 0, c_uniq = 0, c_ujoin = 0, c_undet = 0;
        for (size_t i = 0; i < nseeds; i++) {
            if (res_arr[i] == R_LOOP) c_loop++;
            else if (res_arr[i] == R_UNBOUND) {
                c_unb++;
                if (raw_arr[i] == R_UNBOUND) c_uniq++; else c_ujoin++;
            } else c_undet++;
        }

        int show_lists = nseeds <= 25;

/* Print "  [seed,seed,...]\n" for the seeds whose index i satisfies cond,
 * or just "\n" when the range is too large to list. */
#define SEED_LIST(cond) do {                                            \
            if (!show_lists) { printf("\n"); break; }                   \
            int first_ = 1;                                             \
            printf("  [");                                              \
            for (size_t i = 0; i < nseeds; i++)                         \
                if (cond) {                                             \
                    printf("%s%" PRIu64, first_ ? "" : ",",             \
                           seed_lo + (uint64_t)i);                      \
                    first_ = 0;                                         \
                }                                                       \
            printf("]\n");                                              \
        } while (0)

        printf("\n--- summary: seeds %" PRIu64 "-%" PRIu64 " (%zu sequences) ---\n",
               seed_lo, seed_hi, nseeds);
        printf("looping (or joins a looping sequence): %d", c_loop);
        SEED_LIST(res_arr[i] == R_LOOP);
        if (file_digits)
            printf("unbounded (no end within %" PRIu64 " digits): %d",
                   file_digits, c_unb);
        else
            printf("unbounded (no end within the pi file): %d", c_unb);
        SEED_LIST(res_arr[i] == R_UNBOUND);
        printf("  unique unbounded (hit end of file themselves): %d", c_uniq);
        SEED_LIST(res_arr[i] == R_UNBOUND && raw_arr[i] == R_UNBOUND);
        printf("  joined another unbounded sequence: %d", c_ujoin);
        SEED_LIST(res_arr[i] == R_UNBOUND && raw_arr[i] == R_JOIN);
        if (c_undet) {
            printf("undetermined (stopped at --max limit, or joined one): %d",
                   c_undet);
            SEED_LIST(res_arr[i] == R_TRUNC);
        }
#undef SEED_LIST
    }

    free(raw_arr);
    free(res_arr);
    free(gseen);
    free(seen);
    free(buf);
    fclose(f);
    return exit_code;
}
