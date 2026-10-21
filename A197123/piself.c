/*
 * piself.c - find self-locating numbers in the digits of pi
 *
 * A number k is "self-locating" when the decimal digits of k appear in pi
 * starting at the position that k itself names.  The literature counts
 * positions several ways; all reduce to one rule: the digit window starting
 * at 1-based after-decimal position p equals p + d for a fixed offset d.
 *
 *   d = -1  0-based: position 0 is the first digit after the decimal point
 *           (OEIS A064810: 6, 27, 13598, 43611, 24643510, ...)
 *   d =  0  1-based: position 1 is the first digit after the decimal point
 *           (OEIS A057680: 1, 16470, 44899, 79873884, ...)
 *   d =  1  3-first: the leading 3 itself is digit 1, so "5" at digit 5
 *           (OEIS A057679: 5, 242424, 271070, 9292071, ...)
 *   d =  2  "k-2": the 3 and the decimal point both count as characters
 *           (OEIS A153220: 4, 315, 360, 384, 47696, ...)
 *   d =  3  "k-3": k found at after-decimal position k-3
 *           (OEIS A153221: 51, 875, 62843, 242424, ...)
 *   d =  4  "k-4" (OEIS A153223: 9, 233, 1614, 9218, ...)
 *   d =  5  "k-5" (OEIS A153224: 26, 32, 41, 86, 2799, ...)
 *
 * Any other offset can be requested with -d N (negative N allowed).
 *
 * The multiplicative variants place k at a multiple of itself: the window
 * at 1-based after-decimal position m*k equals k.
 *   m = 2  "2k" (OEIS A153227: 5, 95, 171, 529, 1913, 2753, ...)
 *   m = 3  "3k" (OEIS A153228: 1, 2, 3, 85, 200, 447263, ...)
 * Other multipliers can be requested with -x N.
 *
 * The reversed variants (-r) place the digit-reversal of k at the position
 * k names ("0161" starting at position 1610):
 *   d = 0  "rev-1-based" (OEIS A366831: 1, 50, 576, 242424, 746074, ...)
 *   d = 1  "rev-3-first" (OEIS A366830: 5, 1610, 5833, 82699856, ...)
 * Any other offset can be requested with -r N.
 *
 * The residue variants (-m) only require k mod M at position k:
 *   M = 100   "mod-100"  (OEIS A153225: 1, 102, 104, 189, 193, ...)
 *   M = 1000  "mod-1000" (OEIS A153226: 1, 1005, 1053, 1255, ...)
 * These are dense (~1.9% of positions hit for M=100, ~0.28% for M=1000),
 * so they are opt-in and not part of the default scan.
 *
 * "Pithy numbers" (--pithy) are the non-overlapping variant: chop pi into
 * consecutive m-tuples of digits; an m-digit k is pithy when the k-th
 * m-tuple is exactly k.  Again two conventions:
 *   pithy:   tuples start after the decimal point
 *            (OEIS A109513: 1, 19, 94, 3542, 7295, 318320, ...)
 *   pithy-3: tuples start at the leading 3
 *            (OEIS A109514: 5, 9696, 19781, 199898, ...)
 *
 * Engine.  Every check depends only on absolute positions, so a reader
 * thread cuts the digit stream into chunks and -t worker threads scan them
 * independently.  Workers prefilter on two digits: over a stretch where
 * every target number has the same length and the same two leading digits,
 * a window can only match if it carries those two digits (at its start, or
 * at its end for the reversed family), so only ~1% of candidates are
 * compared in full.  Strided checks (multipliers, pithy tuples) visit only
 * their own positions.  The main thread prints each chunk's hits sorted by
 * position, so the output is the same for any thread count; --slow tests
 * every candidate directly, as a self-check of the prefilter.
 *
 * Usage:  piself [-p] <pi-file> [-n digits] [-t threads] [-o hits] [checks]
 */
#include "pi_common.h"          /* digit sources (text/ycd), POW10, timing and formatting helpers */

/* Overlap window between chunks: every position in a chunk has this many
 * digits after it.  The longest compare is a doubled 16-digit block (32);
 * numbers are at most 20 digits. */
#define SELF_L      32
#define MAX_OFF     32                          /* per family (-d/-r together, -x, -m) */
#define PITHY_MAXM  18                          /* (10^18-1)*18 still fits in a uint64 position */
#define MAX_CHECKS  (3 * MAX_OFF + 2 * PITHY_MAXM)
#define GROUP_SPAN  1000                        /* offsets further apart get separate prefilter passes */
#define BLOCK       (1u << 18)                  /* positions per cache-sized block within a chunk */
#define POS_LIMIT   (1ULL << 62)                /* keeps p + d and a*k arithmetic far from overflow */

/*
 * usage - print the command-line help to stderr and exit(1).
 */
static void usage(const char *argv0)
{
    fprintf(stderr,
        "piself v" PI_TOOLS_VERSION " - self-locating numbers in pi\n"
        "Usage: %s [-p] <pi-file> [options]\n"
        "\n"
        "Scan pi for self-locating numbers: numbers k whose decimal digits\n"
        "appear in pi starting at the position k names.\n"
        "\n"
        "Options:\n"
        "  -p FILE   pi digit source (may also be given as a bare argument)\n"
        "  -n N      scan only the first N digits (500M, 1B, all; default all)\n"
        "  -s POS    start at position POS: resume an interrupted run, or split a\n"
        "            scan across machines (windows starting before POS are not\n"
        "            tested; every check uses absolute positions)\n"
        "  -o FILE   also write hits to FILE (one per line: convention number)\n"
        "  -t N      worker threads [min(8, CPUs)]\n"
        "  -c SIZE   digits per chunk handed to a worker [16M]\n"
        "  -I SECS   status line interval when stderr is not a terminal [60];\n"
        "            on a terminal the line updates in place every second\n"
        "  --slow    test every candidate directly, no prefilter (self-check)\n"
        "\n"
        "Checks:\n"
        "  -1        1-based hits, A057680 (position 1 = first decimal)\n"
        "  -0        0-based hits, A064810 (position 0 = first decimal)\n"
        "  -3        3-first hits, A057679 (the leading 3 is digit 1)\n"
        "  -d N      k at after-decimal position k-N; N may be negative and\n"
        "            may be a comma list.  -d 2,3,4,5 = A153220/21/23/24;\n"
        "            -d 0/-d -1/-d 1 are the same as -1/-0/-3\n"
        "  -x N      k at after-decimal position N*k; comma list allowed.\n"
        "            -x 2 = A153227, -x 3 = A153228\n"
        "  -r N      k REVERSED at after-decimal position k-N; N may be negative\n"
        "            and may be a comma list.  -r 0 = A366831, -r 1 = A366830\n"
        "  -m N      k mod N at after-decimal position k; comma list allowed.\n"
        "            -m 100 = A153225, -m 1000 = A153226.  Dense: expect about\n"
        "            2%% of positions to hit for -m 100 - use with -n\n"
        "  --pithy   pithy hits: the k-th non-overlapping m-tuple equals the\n"
        "            m-digit k; A109513 (after decimal) and A109514 (3 first)\n"
        "\n"
        "Record sequences (first occurrences and counts, summarised at the end):\n"
        "  --runs    runs of equal digits: A049522/3, A084073, A084144/5, and per\n"
        "            digit A050279, A035117, A050281-7, A048940 (at least n),\n"
        "            A096755-64 (exactly n)\n"
        "  --prefix  prefixes: pi's own (A081876, A065593), e's (A090898),\n"
        "            1,2,...,n concatenated (A121280, A068987), pi's after the\n"
        "            point (A323036)\n"
        "  --counts  digit counts in the first 10^n digits: A099291-A099300\n"
        "  --doubles first n-digit block repeated at once: A287994 (position),\n"
        "            A290977 (block)\n"
        "  --missing smallest / largest number missing from the first 10^n\n"
        "            digits: A228988, A260627 (needs the scan to start at 1)\n"
        "  --records all five\n"
        "  -R FILE   write record terms to FILE as found, then the summary\n"
        "\n"
        "Check flags may be combined; with none given, everything except the\n"
        "dense -m checks is run (offsets -1..5, reversed offsets 0 and 1,\n"
        "multipliers 2 and 3, both pithy variants, all record sequences).\n"
        "  -V        print version and exit\n"
        "  -h        this help\n", argv0);
    exit(1);
}

/* ------------------------------------------------------------------ */
/* Checks                                                              */
/* ------------------------------------------------------------------ */
enum { K_SLIDE, K_MULT, K_MOD, K_PITHY };

typedef struct {
    int kind;
    int rev;                /* K_SLIDE: the window holds k's digits reversed   */
    int64_t d;              /* K_SLIDE: k = p + d for the window at position p */
    uint64_t a, nb;         /* K_MULT/K_PITHY: k is tested at position a*k - nb */
    uint64_t kmin, kmax;    /* ... for k in [kmin, kmax]                        */
    int m;                  /* K_PITHY: tuple length (= digits of k)            */
    uint64_t mod;           /* K_MOD: k mod `mod` must sit at position k        */
    uint8_t *tab;           /* K_MOD: per residue [len, digit, digit, ...]      */
    int esz;
    char label[32], oeis[12];
} check_t;

/* The check index is also the output order among hits at one position:
 * offsets in command-line order, then multipliers, residues, pithy (v, m). */
static check_t ck[MAX_CHECKS];
static int nck;

/* what the command line asked for (deduplicated, in order) */
static int64_t opt_d[MAX_OFF];
static int opt_rev[MAX_OFF], nopt_off;
static uint64_t opt_mult[MAX_OFF];
static int nopt_mult;
static uint64_t opt_mod[MAX_OFF];
static int nopt_mod;
static int opt_pithy;

/*
 * add_offset - request an offset convention (window at position p must
 * equal p+d), forward or reversed.
 */
static void add_offset(int64_t d, int rev)
{
    if (d < -1000000000000LL || d > 1000000000000LL) die("offset %lld out of range", (long long)d);
    for (int j = 0; j < nopt_off; j++) if (opt_d[j] == d && opt_rev[j] == rev) return;
    if (nopt_off >= MAX_OFF) die("too many -d/-r offsets (max %d)", MAX_OFF);
    opt_d[nopt_off] = d;
    opt_rev[nopt_off++] = rev;
}

/*
 * parse_offsets - parse a comma list of -d/-r offsets into add_offset.
 */
static void parse_offsets(const char *arg, int rev)
{
    const char *s = arg;
    while (*s) {
        char *end;
        errno = 0;
        long long v = strtoll(s, &end, 10);
        if (end == s || errno != 0) die("bad offset list '%s'", arg);
        add_offset((int64_t)v, rev);
        s = end;
        if (*s == ',') s++;
        else if (*s) die("bad offset list '%s'", arg);
    }
}

/*
 * add_mult - request a multiplier convention (k found at position m*k).
 */
static void add_mult(uint64_t m)
{
    if (m < 2 || m > 1000000000000ULL) die("multiplier %" PRIu64 " out of range (2..1e12)", m);
    for (int j = 0; j < nopt_mult; j++) if (opt_mult[j] == m) return;
    if (nopt_mult >= MAX_OFF) die("too many -x multipliers (max %d)", MAX_OFF);
    opt_mult[nopt_mult++] = m;
}

/*
 * add_mod - request a residue convention (only k mod m must appear at
 * position k).
 */
static void add_mod(uint64_t m)
{
    if (m < 2 || m > 10000000) die("modulus %" PRIu64 " out of range (2..1e7)", m);
    for (int j = 0; j < nopt_mod; j++) if (opt_mod[j] == m) return;
    if (nopt_mod >= MAX_OFF) die("too many -m moduli (max %d)", MAX_OFF);
    opt_mod[nopt_mod++] = m;
}

/*
 * parse_u64_list - parse a comma list of unsigned values into add().
 */
static void parse_u64_list(const char *arg, const char *what, void (*add)(uint64_t))
{
    const char *s = arg;
    while (*s) {
        char *end;
        errno = 0;
        if (*s == '-') die("bad %s list '%s'", what, arg);
        unsigned long long v = strtoull(s, &end, 10);
        if (end == s || errno != 0) die("bad %s list '%s'", what, arg);
        add((uint64_t)v);
        s = end;
        if (*s == ',') s++;
        else if (*s) die("bad %s list '%s'", what, arg);
    }
}

/*
 * build_checks - turn the requested conventions into the check table, in
 * the output order (offsets, multipliers, residues, pithy), with labels,
 * OEIS ids, the strided form of multiplier/pithy checks and the residue
 * digit tables.
 */
static void build_checks(void)
{
    for (int j = 0; j < nopt_off; j++) {
        check_t *c = &ck[nck++];
        int64_t d = opt_d[j];
        int rev = opt_rev[j];
        memset(c, 0, sizeof *c);
        c->kind = K_SLIDE;
        c->d = d;
        c->rev = rev;
        const char *pre = rev ? "rev-" : "";
        if (d == -1)     snprintf(c->label, sizeof c->label, "%s0-based", pre);
        else if (d == 0) snprintf(c->label, sizeof c->label, "%s1-based", pre);
        else if (d == 1) snprintf(c->label, sizeof c->label, "%s3-first", pre);
        else if (d > 0)  snprintf(c->label, sizeof c->label, "%sk-%lld", pre, (long long)d);
        else             snprintf(c->label, sizeof c->label, "%sk+%lld", pre, (long long)-d);
        if (rev)
            strcpy(c->oeis, d == 0 ? "A366831" : d == 1 ? "A366830" : "");
        else
            strcpy(c->oeis, d == -1 ? "A064810" : d == 0 ? "A057680" : d == 1 ? "A057679" :
                            d == 2  ? "A153220" : d == 3 ? "A153221" : d == 4 ? "A153223" :
                            d == 5  ? "A153224" : "");
    }
    for (int j = 0; j < nopt_mult; j++) {
        check_t *c = &ck[nck++];
        uint64_t m = opt_mult[j];
        memset(c, 0, sizeof *c);
        c->kind = K_MULT;
        c->a = m; c->nb = 0;
        c->kmin = 1; c->kmax = UINT64_MAX;
        snprintf(c->label, sizeof c->label, "%" PRIu64 "k", m);
        strcpy(c->oeis, m == 2 ? "A153227" : m == 3 ? "A153228" : "");
    }
    for (int j = 0; j < nopt_mod; j++) {
        check_t *c = &ck[nck++];
        uint64_t m = opt_mod[j];
        memset(c, 0, sizeof *c);
        c->kind = K_MOD;
        c->mod = m;
        snprintf(c->label, sizeof c->label, "mod-%" PRIu64, m);
        strcpy(c->oeis, m == 100 ? "A153225" : m == 1000 ? "A153226" : "");
        int dl = 1;
        for (uint64_t v = m - 1; v >= 10; v /= 10) dl++;
        c->esz = 1 + dl;
        c->tab = malloc((size_t)m * (size_t)c->esz);
        if (!c->tab) die("cannot allocate residue table for mod %" PRIu64, m);
        for (uint64_t v = 0; v < m; v++) {
            uint8_t *e = c->tab + v * (uint64_t)c->esz;
            char tmp[24];
            int n = snprintf(tmp, sizeof tmp, "%" PRIu64, v);
            e[0] = (uint8_t)n;
            for (int i = 0; i < n; i++) e[1 + i] = (uint8_t)(tmp[i] - '0');
        }
    }
    if (opt_pithy) {
        for (int v = 0; v < 2; v++)
            for (int m = 1; m <= PITHY_MAXM; m++) {
                check_t *c = &ck[nck++];
                memset(c, 0, sizeof *c);
                c->kind = K_PITHY;
                c->m = m;
                /* A109513: the k-th m-tuple starts at after-decimal position
                 * (k-1)m+1.  A109514 counts the 3 as digit 1, so its k-th
                 * tuple starts at after-decimal position (k-1)m (for m=1,
                 * k=1 that is the 3 itself, which is never tested). */
                c->a = (uint64_t)m;
                c->nb = v == 0 ? (uint64_t)m - 1 : (uint64_t)m;
                c->kmin = POW10[m - 1];
                c->kmax = POW10[m] - 1;
                strcpy(c->label, v == 0 ? "pithy" : "pithy-3");
                strcpy(c->oeis, v == 0 ? "A109513" : "A109514");
            }
    }
}

/* Offsets of one direction, clustered so that one prefilter pass serves a
 * group: within a group every target p+d shares its leading two digits
 * except near a boundary, which the recursion below splits off. */
typedef struct {
    int rev, n;
    int64_t dmin, dmax;
    int64_t d[MAX_OFF];     /* sorted */
    int c[MAX_OFF];         /* check index of d[q] */
} dgroup;

static dgroup grp[MAX_OFF];
static int ngrp;
static int stride_c[MAX_CHECKS], nstride;      /* K_MULT and K_PITHY checks */
static int mod_c[MAX_CHECKS], nmodc;           /* K_MOD checks */

/*
 * build_groups - sort each direction's offsets and cluster them (span <=
 * GROUP_SPAN per group); list the strided and residue checks.
 */
static void build_groups(void)
{
    for (int rev = 0; rev < 2; rev++) {
        int idx[MAX_OFF], n = 0;
        for (int c = 0; c < nck; c++)
            if (ck[c].kind == K_SLIDE && ck[c].rev == rev) idx[n++] = c;
        for (int i = 1; i < n; i++) {
            int t = idx[i], j = i;
            while (j > 0 && ck[idx[j - 1]].d > ck[t].d) { idx[j] = idx[j - 1]; j--; }
            idx[j] = t;
        }
        for (int i = 0; i < n; ) {
            dgroup *g = &grp[ngrp++];
            memset(g, 0, sizeof *g);
            g->rev = rev;
            g->dmin = ck[idx[i]].d;
            while (i < n && ck[idx[i]].d - g->dmin <= GROUP_SPAN) {
                g->d[g->n] = ck[idx[i]].d;
                g->c[g->n++] = idx[i++];
            }
            g->dmax = g->d[g->n - 1];
        }
    }
    for (int c = 0; c < nck; c++) {
        if (ck[c].kind == K_MULT || ck[c].kind == K_PITHY) stride_c[nstride++] = c;
        else if (ck[c].kind == K_MOD) mod_c[nmodc++] = c;
    }
}

/* ------------------------------------------------------------------ */
/* Hits                                                                */
/* ------------------------------------------------------------------ */
typedef struct { uint64_t p, k; uint32_t c; } hit_t;   /* window position, number, check */
typedef struct { hit_t *v; size_t n, cap; } hitvec;

/*
 * hv_push - append a hit to a chunk's hit list.
 */
static void hv_push(hitvec *h, uint64_t p, uint64_t k, int c)
{
    if (h->n == h->cap) {
        h->cap = h->cap ? 2 * h->cap : 256;
        h->v = realloc(h->v, h->cap * sizeof *h->v);
        if (!h->v) die("out of memory for hits");
    }
    h->v[h->n].p = p;
    h->v[h->n].k = k;
    h->v[h->n].c = (uint32_t)c;
    h->n++;
}

/*
 * hit_cmp - order hits by position, then by check index (the order the
 * single-loop scan reported them in).
 */
static int hit_cmp(const void *a, const void *b)
{
    const hit_t *x = a, *y = b;
    if (x->p != y->p) return x->p < y->p ? -1 : 1;
    return (x->c > y->c) - (x->c < y->c);
}

/* ------------------------------------------------------------------ */
/* Digit helpers                                                       */
/* ------------------------------------------------------------------ */
/*
 * ndig - number of decimal digits of v.
 */
static inline int ndig(uint64_t v)
{
    int n = 1;
    while (n < 20 && v >= POW10[n]) n++;
    return n;
}

/*
 * u64_digits - write v's decimal digits (values 0..9, most significant
 * first) to out; returns how many.
 */
static int u64_digits(uint64_t v, uint8_t *out)
{
    uint8_t t[20];
    int n = 0;
    do { t[n++] = (uint8_t)(v % 10); v /= 10; } while (v);
    for (int i = 0; i < n; i++) out[i] = t[n - 1 - i];
    return n;
}

/*
 * ld16 - two adjacent digits as one 16-bit value (native byte order;
 * patterns are built the same way, so the order never matters).
 */
static inline uint16_t ld16(const uint8_t *p)
{
    uint16_t v;
    memcpy(&v, p, 2);
    return v;
}

static inline uint16_t pat16(uint8_t first, uint8_t second)
{
    const uint8_t b[2] = { first, second };
    return ld16(b);
}

/* ------------------------------------------------------------------ */
/* Chunk scanning                                                      */
/* ------------------------------------------------------------------ */
typedef struct {
    const uint8_t *buf;     /* buf[i] is the digit at position base + i */
    uint64_t base;
    size_t ndigits;
    int slow;               /* no prefilter: --slow, or the room-limited final chunk */
    hitvec *hits;
} chunkctx;

static int g_slow;

/*
 * window_is - the exact test: do the digits at chunk index i spell k
 * (reversed if rev), with every digit inside the scanned data?
 */
static int window_is(const chunkctx *cx, size_t i, uint64_t k, int rev)
{
    uint8_t dg[20];
    int n = u64_digits(k, dg);
    if ((size_t)n > cx->ndigits - i) return 0;
    const uint8_t *w = cx->buf + i;
    for (int j = 0; j < n; j++)
        if (w[j] != dg[rev ? n - 1 - j : j]) return 0;
    return 1;
}

/*
 * slow_slide - offset check c over positions [x, y) by the definition:
 * k = p + d (skipped while negative), compared digit by digit.
 */
static void slow_slide(const chunkctx *cx, int c, uint64_t x, uint64_t y)
{
    const int64_t d = ck[c].d;
    const int rev = ck[c].rev;
    for (uint64_t p = x; p < y; p++) {
        int64_t k = (int64_t)p + d;
        if (k < 0) continue;
        if (window_is(cx, (size_t)(p - cx->base), (uint64_t)k, rev))
            hv_push(cx->hits, p, (uint64_t)k, c);
    }
}

/*
 * dense_fast - one prefilter pass for an offset group over [x, y), where
 * every target p+d has L digits beginning t1 t2.  A window passing the
 * filter is read as a number (W, or R for the reversed family), and
 * W - p names the only offset it could satisfy; equality of numbers with
 * the target's exact length is equality of digit strings.
 */
static void dense_fast(const chunkctx *cx, const dgroup *g, uint64_t x, uint64_t y,
                       int L, uint8_t t1, uint8_t t2)
{
    const uint8_t *b = cx->buf;
    const uint64_t base = cx->base;
    const size_t i0 = (size_t)(x - base), i1 = (size_t)(y - base);
    const uint64_t span = (uint64_t)(g->dmax - g->dmin);
    if (!g->rev) {
        const uint16_t pv = pat16(t1, t2);              /* the window's first two digits */
        for (size_t i = i0; i < i1; i++) {
            if (ld16(b + i) != pv) continue;
            uint64_t w = 0;
            for (int j = 0; j < L; j++) w = w * 10 + b[i + j];
            int64_t D = (int64_t)w - (int64_t)(base + i);
            if ((uint64_t)(D - g->dmin) > span) continue;
            for (int q = 0; q < g->n; q++)
                if (g->d[q] == D) { hv_push(cx->hits, base + i, w, g->c[q]); break; }
        }
    } else {
        const uint8_t *bl = b + L - 2;
        const uint16_t pv = pat16(t2, t1);              /* the window's last two digits */
        for (size_t i = i0; i < i1; i++) {
            if (ld16(bl + i) != pv) continue;
            uint64_t r = 0;
            for (int j = L - 1; j >= 0; j--) r = r * 10 + b[i + (size_t)j];
            int64_t D = (int64_t)r - (int64_t)(base + i);
            if ((uint64_t)(D - g->dmin) > span) continue;
            for (int q = 0; q < g->n; q++)
                if (g->d[q] == D) { hv_push(cx->hits, base + i, r, g->c[q]); break; }
        }
    }
}

/*
 * dense_range - offset group g over positions [x, y).  If every target in
 * the range has one length L (3..19) and fixed leading digits, run the
 * prefilter pass; otherwise halve the range, and test small mixed ranges
 * (decade and leading-digit boundaries, the first positions) directly.
 */
static void dense_range(const chunkctx *cx, const dgroup *g, uint64_t x, uint64_t y)
{
    if (y <= x) return;
    if (!cx->slow) {
        int64_t vlo = (int64_t)x + g->dmin, vhi = (int64_t)(y - 1) + g->dmax;
        if (vlo >= 100) {
            int L = ndig((uint64_t)vlo);
            if (L <= 19 && ndig((uint64_t)vhi) == L &&
                (uint64_t)vlo / POW10[L - 2] == (uint64_t)vhi / POW10[L - 2]) {
                dense_fast(cx, g, x, y, L, (uint8_t)((uint64_t)vlo / POW10[L - 1]),
                           (uint8_t)((uint64_t)vlo / POW10[L - 2] % 10));
                return;
            }
        }
        if (y - x > 64) {
            uint64_t mid = x + (y - x) / 2;
            dense_range(cx, g, x, mid);
            dense_range(cx, g, mid, y);
            return;
        }
    }
    for (int q = 0; q < g->n; q++) slow_slide(cx, g->c[q], x, y);
}

/*
 * stride_fast - strided check c for k in [ka, kb), all L digits beginning
 * t1 t2: only windows at a*k - nb carrying t1 t2 are read in full.
 */
static void stride_fast(const chunkctx *cx, int c, uint64_t ka, uint64_t kb,
                        int L, uint8_t t1, uint8_t t2)
{
    const check_t *C = &ck[c];
    const uint8_t *b = cx->buf;
    const uint16_t pv = pat16(t1, t2);
    const size_t step = (size_t)C->a;
    size_t i = (size_t)(C->a * ka - C->nb - cx->base);
    for (uint64_t k = ka; k < kb; k++, i += step) {
        if (ld16(b + i) != pv) continue;
        uint64_t w = 0;
        for (int j = 0; j < L; j++) w = w * 10 + b[i + (size_t)j];
        if (w == k) hv_push(cx->hits, cx->base + i, k, c);
    }
}

/*
 * stride_range - strided check c for k in [ka, kb): prefilter where the
 * k's share their length and leading digits, else split / test directly.
 */
static void stride_range(const chunkctx *cx, int c, uint64_t ka, uint64_t kb)
{
    if (kb <= ka) return;
    if (!cx->slow) {
        uint64_t khi = kb - 1;
        if (ka >= 100) {
            int L = ndig(ka);
            if (L <= 19 && ndig(khi) == L && ka / POW10[L - 2] == khi / POW10[L - 2]) {
                stride_fast(cx, c, ka, kb, L, (uint8_t)(ka / POW10[L - 1]), (uint8_t)(ka / POW10[L - 2] % 10));
                return;
            }
        }
        if (kb - ka > 64) {
            uint64_t mid = ka + (kb - ka) / 2;
            stride_range(cx, c, ka, mid);
            stride_range(cx, c, mid, kb);
            return;
        }
    }
    const check_t *C = &ck[c];
    for (uint64_t k = ka; k < kb; k++) {
        uint64_t p = C->a * k - C->nb;
        if (window_is(cx, (size_t)(p - cx->base), k, 0)) hv_push(cx->hits, p, k, c);
    }
}

/*
 * mod_scan - residue check c over positions [x, y): does the window spell
 * p mod M?  (Dense by nature; one table compare per position.)
 */
static void mod_scan(const chunkctx *cx, int c, uint64_t x, uint64_t y)
{
    const check_t *C = &ck[c];
    uint64_t r = x % C->mod;
    for (uint64_t p = x; p < y; p++) {
        const uint8_t *e = C->tab + r * (uint64_t)C->esz;
        size_t i = (size_t)(p - cx->base);
        int rl = e[0];
        if ((size_t)rl <= cx->ndigits - i) {
            const uint8_t *w = cx->buf + i;
            int j = 0;
            while (j < rl && w[j] == e[1 + j]) j++;
            if (j == rl) hv_push(cx->hits, p, p, c);
        }
        if (++r == C->mod) r = 0;
    }
}

/* ------------------------------------------------------------------ */
/* Record families (--runs, --prefix, --counts)                        */
/* ------------------------------------------------------------------ */
/* First occurrences and digit counts.  Each chunk is summarised by its
 * worker (runs that start and end inside it, its first and last run, the
 * first window carrying each prefix length, digit counts up to each power
 * of ten inside it) and the main thread merges the summaries in order,
 * joining runs that cross chunk boundaries. */
#define RCAP      64        /* run lengths kept exactly below this; RCAP means "RCAP or more" */
#define NPFX      4         /* prefix patterns: pi itself, e, 1,2,...,n, pi after the point */
#define PFX_MAX   19        /* longest prefix tracked */
#define NPOW_MAX  20
#define DMAX      16        /* doubled blocks up to 16 digits (32-digit windows) */
#define DBLOCK    (1u << 20)/* positions per cache-sized block of the doubled-block search */

typedef struct {
    uint8_t head_d, tail_d;
    size_t head_len, tail_len;      /* head_len == npos: the whole chunk is one run */
    uint64_t rfirst[10][RCAP + 1];  /* first start of a run of digit d, length L, inside the chunk */
    uint64_t pfirst[NPFX][PFX_MAX + 1];
    uint64_t cnt[10];
    int npow;
    uint64_t pow_at[NPOW_MAX], pow_cnt[NPOW_MAX][10];
    uint64_t dpos[2][DMAX + 1];     /* first doubled n-block in the chunk: [0] any, [1] no leading zero */
    uint64_t dval[2][DMAX + 1];
} recinfo;

static int g_runs, g_prefix, g_counts, g_doubles, g_missing;

/* byte k of a word loaded from memory is its k-th digit: find the first
 * flagged byte, or clear the flags of the first n bytes */
#if defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_BIG_ENDIAN__
#define FIRST_FLAG_BYTE(z)   ((size_t)__builtin_clzll(z) >> 3)
#define DROP_BELOW(z, n)     ((z) & (~0ULL >> (8 * (n))))
#else
#define FIRST_FLAG_BYTE(z)   ((size_t)__builtin_ctzll(z) >> 3)
#define DROP_BELOW(z, n)     ((z) & (~0ULL << (8 * (n))))
#endif

static const char *const PFX_SRC[NPFX] = {
    "3141592653589793238",          /* pi from its 3: A081876, A065593 */
    "2718281828459045235",          /* e: A090898 */
    "1234567891011121314",          /* 1,2,...,14 concatenated: A121280, A068987 */
    "1415926535897932384",          /* pi after the point, second occurrence: A323036 */
};
#define PFX_SKIP1 3                 /* this pattern trivially occurs at position 1: skip it */
static uint8_t pfx[NPFX][PFX_MAX];
static uint64_t pfx_pat[NPFX], pfx_mask[9];     /* pattern's first 8 digits; mask of the first m bytes */

/*
 * prefix_init - digit values and 64-bit compare masks for the prefixes
 * (built from byte arrays, so they work in either byte order).
 */
static void prefix_init(void)
{
    for (int f = 0; f < NPFX; f++) {
        for (int j = 0; j < PFX_MAX; j++) pfx[f][j] = (uint8_t)(PFX_SRC[f][j] - '0');
        memcpy(&pfx_pat[f], pfx[f], 8);
    }
    for (int m = 0; m <= 8; m++) {
        uint8_t b[8] = { 0 };
        memset(b, 0xFF, (size_t)m);
        memcpy(&pfx_mask[m], b, 8);
    }
}

/* ------------------------------------------------------------------ */
/* Chunk ring: reader thread -> workers -> main thread (printing)      */
/* ------------------------------------------------------------------ */
typedef struct slot_s {
    uint8_t *buf;
    size_t ndigits;         /* digits in buf (window overlap included)   */
    uint64_t base;          /* position of buf[0]                         */
    uint64_t first;         /* positions first .. first+npos-1 are tested */
    size_t npos;
    int tail;               /* final chunk: windows may run off the end   */
    int state;              /* 0 free, 1 published, 2 taken, 3 done       */
    hitvec hits;
    recinfo rec;
} slot_t;

/*
 * run_scan - runs of equal digits over the chunk's own positions: the
 * first run (it may continue a run from the previous chunk), the first
 * start of each (digit, length) among the runs that start and end inside,
 * and the last run (it may continue into the next chunk).
 */
static void run_scan(slot_t *s)
{
    recinfo *R = &s->rec;
    const uint8_t *b = s->buf + (size_t)(s->first - s->base);
    const size_t n = s->npos;
    memset(R->rfirst, 0, sizeof R->rfirst);
    uint8_t c = b[0];
    size_t hs = 1;
    while (hs < n && b[hs] == c) hs++;
    R->head_d = c;
    R->head_len = hs;
    if (hs == n) { R->tail_d = c; R->tail_len = n; return; }
    size_t ts = n - 1;                          /* the last run is [ts, n) */
    while (b[ts - 1] == b[n - 1]) ts--;
    R->tail_d = b[n - 1];
    R->tail_len = n - ts;
    /* runs strictly inside [hs, ts).  Scalar until every digit has its
     * first one-digit run (a few dozen positions); after that one-digit
     * runs add nothing, and equal neighbours are found 8 at a time. */
    size_t j = hs;
    int need1 = 10;
    while (j < ts && need1) {
        size_t e = j + 1;
        while (e < ts && b[e] == b[j]) e++;
        size_t L = e - j;
        if (L > RCAP) L = RCAP;
        if (!R->rfirst[b[j]][L]) { R->rfirst[b[j]][L] = s->first + j; if (L == 1) need1--; }
        j = e;
    }
    const uint64_t lo7 = 0x7F7F7F7F7F7F7F7FULL, hi = 0x8080808080808080ULL;
#define EQZ(x) (~((((x) & lo7) + lo7) | (x)) & hi)    /* flag bytes that are zero */
    /* runs of two or more: equal neighbours, until every digit has its
     * first two-digit run; then runs of three or more (1% of positions) */
    int need2 = 0;
    for (int d = 0; d < 10; d++) need2 += !R->rfirst[d][2];
    for (int phase = need2 ? 2 : 3; phase <= 3; phase++) {
        while (j + 10 <= ts && (phase == 3 || need2)) {     /* windows j+k .. j+k+phase-1, k < 8, inside */
            uint64_t w0, w1, w2;
            memcpy(&w0, b + j, 8);
            memcpy(&w1, b + j + 1, 8);
            uint64_t z = EQZ(w0 ^ w1);                      /* b[j+k] == b[j+k+1] */
            if (phase == 3) { memcpy(&w2, b + j + 2, 8); z &= EQZ(w1 ^ w2); }
            size_t next = j + 8;
            while (z) {
                /* a run of >= phase digits starts here: anything earlier
                 * that it could continue was consumed already */
                size_t st = j + FIRST_FLAG_BYTE(z), e = st + (size_t)phase;
                while (e < ts && b[e] == b[st]) e++;
                size_t L = e - st;
                if (L > RCAP) L = RCAP;
                if (!R->rfirst[b[st]][L]) {
                    R->rfirst[b[st]][L] = s->first + st;
                    if (L == 2) need2--;
                }
                if (e >= j + 8) { next = e; break; }
                z = DROP_BELOW(z, e - j);       /* the run's own windows, and anything before it */
            }
            j = next;
        }
    }
#undef EQZ
    while (j < ts) {                            /* the last few positions */
        size_t e = j + 1;
        while (e < ts && b[e] == b[j]) e++;
        size_t L = e - j;
        if (L > RCAP) L = RCAP;
        if (L > 1 && !R->rfirst[b[j]][L]) R->rfirst[b[j]][L] = s->first + j;
        j = e;
    }
}

/*
 * prefix_scan - for each prefix pattern, the first position in the chunk
 * whose window starts with the pattern's first len digits, for every len.
 * Once lengths 1..found are placed, only windows matching found+1 digits
 * can add anything, so the filter tightens as the chunk goes on.
 */
static void prefix_scan(slot_t *s)
{
    recinfo *R = &s->rec;
    memset(R->pfirst, 0, sizeof R->pfirst);
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    int found[NPFX] = { 0 };
    if (!s->tail) {                             /* every window has SELF_L digits of room */
        uint64_t mk[NPFX], pv[NPFX];
        for (int f = 0; f < NPFX; f++) { mk[f] = pfx_mask[1]; pv[f] = pfx_pat[f] & mk[f]; }
        for (size_t i = 0; i < s->npos; i++) {
            uint64_t w;
            memcpy(&w, b + i, 8);
            if (((w & mk[0]) != pv[0]) & ((w & mk[1]) != pv[1]) & ((w & mk[2]) != pv[2]) &
                ((w & mk[3]) != pv[3])) continue;
            for (int f = 0; f < NPFX; f++) {
                if ((w & mk[f]) != pv[f]) continue;
                if (f == PFX_SKIP1 && s->first + i == 1) continue;
                int l = 0;
                while (l < PFX_MAX && b[i + (size_t)l] == pfx[f][l]) l++;
                for (int k = found[f] + 1; k <= l; k++) R->pfirst[f][k] = s->first + i;
                if (l > found[f]) found[f] = l;
                if (found[f] == PFX_MAX) { mk[f] = ~0ULL; pv[f] = ~0ULL; }   /* digits never match 0xFF bytes */
                else {
                    int m = found[f] + 1 < 8 ? found[f] + 1 : 8;
                    mk[f] = pfx_mask[m];
                    pv[f] = pfx_pat[f] & mk[f];
                }
            }
        }
    } else {                                    /* final chunk: windows may be short */
        for (size_t i = 0; i < s->npos; i++) {
            size_t room = s->ndigits - (i0 + i);
            for (int f = 0; f < NPFX; f++) {
                if (f == PFX_SKIP1 && s->first + i == 1) continue;
                int l = 0;
                while (l < PFX_MAX && (size_t)l < room && b[i + (size_t)l] == pfx[f][l]) l++;
                for (int k = found[f] + 1; k <= l; k++) R->pfirst[f][k] = s->first + i;
                if (l > found[f]) found[f] = l;
            }
        }
    }
}

/*
 * hist - add the digit counts of b[0..n) to c.
 */
static void hist(const uint8_t *b, size_t n, uint64_t *c)
{
    uint32_t h[4][10];
    memset(h, 0, sizeof h);
    size_t i = 0;
    for (; i + 4 <= n; i += 4) { h[0][b[i]]++; h[1][b[i + 1]]++; h[2][b[i + 2]]++; h[3][b[i + 3]]++; }
    for (; i < n; i++) h[0][b[i]]++;
    for (int d = 0; d < 10; d++) c[d] += (uint64_t)h[0][d] + h[1][d] + h[2][d] + h[3][d];
}

/*
 * count_scan - digit counts over the chunk's own positions, plus the
 * counts up to and including each power of ten inside the chunk.
 */
static void count_scan(slot_t *s)
{
    recinfo *R = &s->rec;
    const uint8_t *b = s->buf + (size_t)(s->first - s->base);
    const uint64_t end = s->first + s->npos;
    uint64_t c[10] = { 0 };
    R->npow = 0;
    int e = 0;
    while (e < 19 && POW10[e] < s->first) e++;
    size_t i = 0;
    while (e < 19 && POW10[e] < end && R->npow < NPOW_MAX) {   /* count through position 10^e */
        size_t j = (size_t)(POW10[e] + 1 - s->first);
        hist(b + i, j - i, c);
        i = j;
        R->pow_at[R->npow] = POW10[e];
        memcpy(R->pow_cnt[R->npow], c, sizeof c);
        R->npow++;
        e++;
    }
    hist(b + i, s->npos - i, c);
    memcpy(R->cnt, c, sizeof c);
}

/*
 * double_find - from *pi, the first start i < lim whose n digits repeat at
 * once (b[i+j] == b[i+n+j] for j < n; b[i] != 0 if strict).  The n pairs
 * are tested right to left: a mismatch at t rules out every start up to
 * t, so a typical step skips n positions.  Returns 1 with *pi = the start,
 * or 0 with *pi = where to resume (>= lim).
 */
static int double_find(const uint8_t *b, size_t *pi, size_t lim, size_t n, int strict)
{
    size_t i = *pi;
    while (i < lim) {
        size_t t = i + n;
        while (t > i && b[t - 1] == b[t - 1 + n]) t--;
        if (t == i) {
            if (!strict || b[i]) { *pi = i; return 1; }
            i++;
        } else {
            i = t;
        }
    }
    *pi = i;
    return 0;
}

/*
 * double_scan - first doubled n-block (n = 1..DMAX) starting in the chunk,
 * with and without a leading zero allowed.  Blocks of positions are
 * scanned for every n before moving on, so the data stays in cache.
 */
static void double_scan(slot_t *s)
{
    recinfo *R = &s->rec;
    memset(R->dpos, 0, sizeof R->dpos);
    memset(R->dval, 0, sizeof R->dval);
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    size_t next[2][DMAX + 1];
    int done[2][DMAX + 1];
    for (int n = 1; n <= DMAX; n++) {
        next[0][n] = next[1][n] = 0;
        done[0][n] = room < 2 * (size_t)n;
        done[1][n] = 1;                     /* strict: only after a leading-zero find, from just past it */
    }
    for (size_t x = 0; x < s->npos; x += DBLOCK) {
        size_t y = s->npos - x > DBLOCK ? x + DBLOCK : s->npos;
        for (int n = 1; n <= DMAX; n++) {
            const size_t N = (size_t)n;
            if (done[0][n] && done[1][n]) continue;
            size_t lim = y;                     /* starts with 2n digits of data */
            if (lim > room - 2 * N + 1) lim = room - 2 * N + 1;
            for (int r = 0; r < 2; r++) {
                if (done[r][n] || next[r][n] >= lim) continue;
                if (!double_find(b, &next[r][n], lim, N, r)) continue;
                size_t a = next[r][n];
                uint64_t v = 0;
                for (size_t j = 0; j < N; j++) v = v * 10 + b[a + j];
                R->dpos[r][n] = s->first + a;
                R->dval[r][n] = v;
                done[r][n] = 1;
                if (r == 0) {
                    if (b[a]) { R->dpos[1][n] = s->first + a; R->dval[1][n] = v; }
                    else { next[1][n] = a + 1; done[1][n] = 0; }   /* leading zero: strict goes on */
                }
            }
        }
    }
}

/* Missing numbers (A228988, A260627): which numbers near the bottom of the
 * candidate range (smallest missing) or the top of the n-digit range
 * (largest missing) occur in windows ending within the first 10^n digits.
 * Presence is order-independent, so workers set bits in shared bitmaps. */
#define MISS_NMAX 14                /* 10^14 digits: the whole Google set */
#define MS_BITS   (1u << 20)        /* A228988(n): candidates [lo_n, lo_n + 2^20) */
#define ML_BITS   (1u << 16)        /* A260627(n): n-digit candidates [10^n - 2^16, 10^n) */
#define MISS_SLOW 100000000ULL      /* exhaustive checks for windows ending here or before */
static uint64_t *miss_s[MISS_NMAX + 1], *miss_l[MISS_NMAX + 1];
static uint64_t miss_lo[MISS_NMAX + 1], miss_lbase[MISS_NMAX + 1], miss_lsize[MISS_NMAX + 1];
static int ms_lmin[MISS_NMAX + 1], ms_lmax[MISS_NMAX + 1];     /* candidate lengths, A228988 range */
static uint8_t miss_tbl[100];           /* by the two leading digits: 1 bottom shape, 2 top shape */

static inline void bit_set(uint64_t *bm, uint64_t i)
{
    uint64_t m = 1ULL << (i & 63);
    if (!(__atomic_load_n(&bm[i >> 6], __ATOMIC_RELAXED) & m)) __atomic_fetch_or(&bm[i >> 6], m, __ATOMIC_RELAXED);
}

static inline int bit_get(const uint64_t *bm, uint64_t i)
{
    return (int)((bm[i >> 6] >> (i & 63)) & 1);
}

/*
 * missing_init - bitmaps and ranges.  For n >= 3 every number below
 * 10^(n-2) occurs in the first 10^n digits (A036903(n-2) < 10^n), so the
 * smallest missing number is searched from lo_n = 10^(n-2).
 */
static void missing_init(void)
{
    for (int n = 1; n <= MISS_NMAX; n++) {
        miss_lo[n] = n >= 3 ? POW10[n - 2] : 0;
        uint64_t lo = POW10[n - 1], hi = POW10[n];
        miss_lbase[n] = hi - lo > ML_BITS ? hi - ML_BITS : lo;
        miss_lsize[n] = hi - miss_lbase[n];
        ms_lmin[n] = miss_lo[n] ? ndig(miss_lo[n]) : 1;
        ms_lmax[n] = ndig(miss_lo[n] + MS_BITS - 1);
        miss_s[n] = calloc(MS_BITS / 64, 8);
        miss_l[n] = calloc((ML_BITS + 63) / 64, 8);
        if (!miss_s[n] || !miss_l[n]) die("out of memory");
    }
    miss_tbl[10] = miss_tbl[11] = 1;   /* 11 matters only for n = 9 (7-digit tail starting 1) */
    miss_tbl[99] = 2;
}

/*
 * missing_scan - windows of the chunk's own positions.  Early positions
 * (windows ending by 10^8) are tested exhaustively for lengths 1..9.  Later
 * only two shapes can matter: "1", zeros, then 7 digits below 2^20 (the
 * bottom of the 13- down to 8-digit candidate ranges), and a long run of
 * 9s (the top of the n-digit range); both are rare, so each position costs
 * one two-digit test.
 */
/* the shapes for n >= 9 at chunk index i (room r): bottom (1 0..0 then 7
 * digits below 2^20) or top (9..9 then 5 digits) of a candidate range */
static void miss_shape(const uint8_t *b, size_t i, size_t r, uint64_t p)
{
    if (r < 2) return;
    if (b[i] == 1 && b[i + 1] <= 1) {
        int z = 0;
        while (z < 6 && (size_t)(z + 2) <= r && b[i + 1 + (size_t)z] == 0) z++;
        for (int n = 9; n <= MISS_NMAX && n <= 9 + z; n++) {
            const int L = n - 1;                        /* the candidates have n-1 digits */
            if ((size_t)L > r || p + (uint64_t)L - 1 > POW10[n]) continue;
            uint64_t t = 0;
            for (int j = L - 7; j < L; j++) t = t * 10 + b[i + (size_t)j];
            if (t < MS_BITS) bit_set(miss_s[n], t);
        }
    } else if (b[i] == 9 && b[i + 1] == 9) {
        int z = 2;
        while (z < 14 && (size_t)z < r && b[i + (size_t)z] == 9) z++;
        for (int n = 9; n <= MISS_NMAX && n <= z + 5; n++) {
            if ((size_t)n > r || p + (uint64_t)n - 1 > POW10[n]) continue;
            uint64_t t = 0;
            for (int j = n - 5; j < n; j++) t = t * 10 + b[i + (size_t)j];
            if (t >= 100000 - ML_BITS) bit_set(miss_l[n], t - (100000 - ML_BITS));
        }
    }
}

static void missing_scan(slot_t *s)
{
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    /* n <= 8: windows ending by 10^8, every candidate length */
    for (size_t i = 0; i < s->npos && s->first + i <= MISS_SLOW; i++) {
        const uint64_t p = s->first + i;
        const size_t r = room - i;
        int n = 1;
        while (POW10[n] < p) n++;
        for (; n <= 8; n++) {
            for (int l = ms_lmin[n]; l <= ms_lmax[n]; l++) {
                if ((size_t)l > r || p + (uint64_t)l - 1 > POW10[n] || (l > 1 && b[i] == 0)) break;
                uint64_t v = 0;
                for (int j = 0; j < l; j++) v = v * 10 + b[i + (size_t)j];
                if (v >= miss_lo[n] && v - miss_lo[n] < MS_BITS) bit_set(miss_s[n], v - miss_lo[n]);
            }
            if (b[i] && (size_t)n <= r && p + (uint64_t)n - 1 <= POW10[n]) {
                uint64_t v = 0;
                for (int j = 0; j < n; j++) v = v * 10 + b[i + (size_t)j];
                if (v >= miss_lbase[n]) bit_set(miss_l[n], v - miss_lbase[n]);
            }
        }
    }
    /* n >= 9, every position: 8 at a time, only "10", "11" and "99" starts */
    const uint64_t lo7 = 0x7F7F7F7F7F7F7F7FULL, hi = 0x8080808080808080ULL, one = 0x0101010101010101ULL;
#define EQZ(x) (~((((x) & lo7) + lo7) | (x)) & hi)
    size_t i = 0;
    for (; i + 9 <= s->npos && i + 9 <= room; i += 8) {
        uint64_t x, y;
        memcpy(&x, b + i, 8);
        memcpy(&y, b + i + 1, 8);
        uint64_t m = (EQZ(x ^ one) & (EQZ(y) | EQZ(y ^ one))) | (EQZ(x ^ 9 * one) & EQZ(y ^ 9 * one));
        while (m) {
            size_t k = FIRST_FLAG_BYTE(m);
            miss_shape(b, i + k, room - i - k, s->first + i + k);
            m &= m - 1;
        }
    }
#undef EQZ
    for (; i < s->npos; i++) miss_shape(b, i, room - i, s->first + i);
}

static slot_t *slots;
static int nslots;
static pthread_mutex_t ring_mtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t ring_can_fill = PTHREAD_COND_INITIALIZER;
static pthread_cond_t ring_can_take = PTHREAD_COND_INITIALIZER;
static pthread_cond_t ring_done = PTHREAD_COND_INITIALIZER;
static uint64_t chunks_published, chunks_claimed;
static int producing_done;
static pireader rd;
static uint64_t g_shift;    /* PISELF_TEST_BASE - 1: positions shifted for synthetic tests */

/*
 * process_chunk - run every check over one chunk, block by block so the
 * passes share the cache, and sort its hits into output order.
 */
static void process_chunk(slot_t *s)
{
    chunkctx cx = { s->buf, s->base, s->ndigits, g_slow || s->tail, &s->hits };
    s->hits.n = 0;
    const uint64_t end = s->first + s->npos;
    for (uint64_t x = s->first; x < end; ) {
        uint64_t y = end - x > BLOCK ? x + BLOCK : end;
        for (int g = 0; g < ngrp; g++) dense_range(&cx, &grp[g], x, y);
        for (int j = 0; j < nstride; j++) {
            const check_t *C = &ck[stride_c[j]];
            /* k with x <= a*k - nb <= y-1 */
            uint64_t ka = (x + C->nb + C->a - 1) / C->a, kb = (y - 1 + C->nb) / C->a;
            if (ka < C->kmin) ka = C->kmin;
            if (kb > C->kmax) kb = C->kmax;
            if (ka <= kb) stride_range(&cx, stride_c[j], ka, kb + 1);
        }
        for (int j = 0; j < nmodc; j++) mod_scan(&cx, mod_c[j], x, y);
        x = y;
    }
    if (s->hits.n > 1) qsort(s->hits.v, s->hits.n, sizeof(hit_t), hit_cmp);
    if (g_runs) run_scan(s);
    if (g_prefix) prefix_scan(s);
    if (g_counts) count_scan(s);
    if (g_doubles) double_scan(s);
    if (g_missing) missing_scan(s);
}

/*
 * reader_main - cut the digit stream into chunks (each carrying the next
 * SELF_L-1 digits so every window is complete) and publish them in order;
 * the last, room-limited windows go out as a final "tail" chunk.
 */
static void *reader_main(void *arg)
{
    (void)arg;
    uint64_t seq = 0, next_pos = g_shift + rd.next_pos;
    while (!g_stop) {
        slot_t *s = &slots[seq % (uint64_t)nslots];
        pthread_mutex_lock(&ring_mtx);
        while (s->state != 0) pthread_cond_wait(&ring_can_fill, &ring_mtx);
        pthread_mutex_unlock(&ring_mtx);
        /* Decode straight into the slot instead of copying each chunk:
         * pireader_fill carries the last SELF_L-1 digits from the end of its
         * buffer to the front, so first put them at the same offsets of the
         * new buffer (the previous slot is only read here, as by workers). */
        if (rd.started && rd.buf != s->buf) {
            size_t keep = rd.ndigits < SELF_L - 1 ? rd.ndigits : SELF_L - 1;
            memcpy(s->buf + rd.ndigits - keep, rd.buf + rd.ndigits - keep, keep);
        }
        rd.buf = s->buf;
        size_t nwin = pireader_fill(&rd);
        int tail = nwin == 0;
        size_t avail = rd.ndigits, npos = tail ? avail : nwin;
        if (npos == 0) break;
        uint64_t base = rd.base + g_shift, first = base;
        if (base + avail > POS_LIMIT) die("positions beyond %" PRIu64 " are not supported", (uint64_t)POS_LIMIT);
        if (first > next_pos) die("internal error: chunk at %" PRIu64 " leaves a gap after %" PRIu64, first, next_pos);
        if (first < next_pos) {                     /* already published (never expected) */
            size_t skip = (size_t)(next_pos - first);
            if (skip >= npos) { if (tail) break; continue; }
            first += skip; npos -= skip;
        }
        s->ndigits = avail; s->base = base; s->first = first; s->npos = npos; s->tail = tail;
        next_pos = first + npos;
        pthread_mutex_lock(&ring_mtx);
        s->state = 1;
        chunks_published = ++seq;
        pthread_cond_broadcast(&ring_can_take);
        pthread_mutex_unlock(&ring_mtx);
        if (tail) break;
    }
    pthread_mutex_lock(&ring_mtx);
    producing_done = 1;
    pthread_cond_broadcast(&ring_can_take);
    pthread_cond_broadcast(&ring_done);
    pthread_mutex_unlock(&ring_mtx);
    return NULL;
}

/*
 * worker_main - claim published chunks in sequence order (claiming after
 * the wait, so no two workers take one chunk), scan them, mark them done.
 */
static void *worker_main(void *arg)
{
    (void)arg;
    for (;;) {
        pthread_mutex_lock(&ring_mtx);
        while (chunks_claimed >= chunks_published && !producing_done) pthread_cond_wait(&ring_can_take, &ring_mtx);
        if (chunks_claimed >= chunks_published) { pthread_mutex_unlock(&ring_mtx); break; }
        slot_t *s = &slots[chunks_claimed++ % (uint64_t)nslots];
        s->state = 2;
        pthread_mutex_unlock(&ring_mtx);
        process_chunk(s);
        pthread_mutex_lock(&ring_mtx);
        s->state = 3;
        pthread_cond_broadcast(&ring_done);
        pthread_mutex_unlock(&ring_mtx);
    }
    return NULL;
}

/* ------------------------------------------------------------------ */
/* Output                                                              */
/* ------------------------------------------------------------------ */
static uint64_t nhits;
static FILE *hits_fp;

/*
 * print_hit - print one hit to stdout (and the -o file) in the format of
 * its family: "<k> begins at position <p>", the residue form, or the
 * pithy "<k> is the k-th m-tuple".
 */
static void print_hit(const hit_t *h)
{
    const check_t *C = &ck[h->c];
    char s[24], b1[40], b2[40];
    uint8_t dg[20];
    int n;
    if (C->kind == K_MOD) {
        n = u64_digits(h->p % C->mod, dg);
        for (int j = 0; j < n; j++) s[j] = (char)('0' + dg[j]);
        s[n] = 0;
        if (C->oeis[0])
            printf("HIT (%s, %s): %s (%s begins at position %s)\n", C->label, C->oeis,
                   fmt_u64(h->p, b1, sizeof b1), s, fmt_u64(h->p, b2, sizeof b2));
        else
            printf("HIT (%s): %s (%s begins at position %s)\n", C->label,
                   fmt_u64(h->p, b1, sizeof b1), s, fmt_u64(h->p, b2, sizeof b2));
        if (hits_fp) fprintf(hits_fp, "%s %" PRIu64 " %s\n", C->label, h->p, C->oeis[0] ? C->oeis : "-");
        return;
    }
    n = u64_digits(h->k, dg);
    for (int j = 0; j < n; j++) s[j] = (char)('0' + dg[j]);
    s[n] = 0;
    if (C->kind == K_PITHY) {
        unsigned last2 = (unsigned)(h->k % 100), last1 = (unsigned)(h->k % 10);
        const char *suf = (last2 >= 11 && last2 <= 13) ? "th" :
                          last1 == 1 ? "st" : last1 == 2 ? "nd" :
                          last1 == 3 ? "rd" : "th";
        printf("HIT (%s, %s): %s is the %s%s %d-tuple\n", C->label, C->oeis, s,
               fmt_u64(h->k, b1, sizeof b1), suf, C->m);
        if (hits_fp) fprintf(hits_fp, "%s %s %s\n", C->label, s, C->oeis);
        return;
    }
    /* the classic conventions number positions so that position == the
     * number itself; the k-N family and multipliers report where in pi
     * (after the decimal point) it starts */
    uint64_t pos = (C->kind == K_SLIDE && C->d >= -1 && C->d <= 1) ? (uint64_t)((int64_t)h->p + C->d) : h->p;
    if (C->oeis[0])
        printf("HIT (%s, %s): %s begins at position %s\n", C->label, C->oeis, s, fmt_u64(pos, b1, sizeof b1));
    else
        printf("HIT (%s): %s begins at position %s\n", C->label, s, fmt_u64(pos, b1, sizeof b1));
    if (hits_fp) fprintf(hits_fp, "%s %s %s\n", C->label, s, C->oeis[0] ? C->oeis : "-");
}

/* ------------------------------------------------------------------ */
/* Record merging, terms and summary (main thread, chunks in order)    */
/* ------------------------------------------------------------------ */
enum { RS_EXACT, RS_EXACT_DIG, RS_ATLEAST, RS_ATLEAST_DIG, RS_RECORD, RS_DEXACT, RS_DATLEAST, RS_PFX, RS_COUNT,
       RS_DBL_POS, RS_DBL_VAL, RS_MISS_S, RS_MISS_L };

typedef struct {
    const char *id;
    int kind;
    int d;          /* digit (per-digit runs, counts) or prefix pattern */
    int off;        /* add to an after-decimal position: 1 where the 3 is index 1 */
    const char *what;
} recseq;

/* Positions in each sequence's own convention.  The "any digit" run
 * sequences count the 3 before the point as digit 1 (their a(1) is that 3);
 * the per-digit ones start after the point. */
static const recseq RSEQ[] = {
    { "A049523", RS_EXACT,       -1, 1, "first run of exactly n equal digits, start (3 = index 1)" },
    { "A084144", RS_EXACT_DIG,   -1, 0, "  ... its digit" },
    { "A049522", RS_ATLEAST,     -1, 1, "first run of at least n equal digits, start (3 = index 1)" },
    { "A084145", RS_ATLEAST_DIG, -1, 0, "  ... its digit" },
    { "A084073", RS_RECORD,      -1, 1, "record-breaking runs of equal digits, starts (3 = index 1)" },
    { "A050279", RS_DATLEAST, 0, 0, "first run of at least n 0's" },
    { "A035117", RS_DATLEAST, 1, 0, "first run of at least n 1's" },
    { "A050281", RS_DATLEAST, 2, 0, "first run of at least n 2's" },
    { "A050282", RS_DATLEAST, 3, 0, "first run of at least n 3's" },
    { "A050283", RS_DATLEAST, 4, 0, "first run of at least n 4's" },
    { "A050284", RS_DATLEAST, 5, 0, "first run of at least n 5's" },
    { "A050285", RS_DATLEAST, 6, 0, "first run of at least n 6's" },
    { "A050286", RS_DATLEAST, 7, 0, "first run of at least n 7's" },
    { "A050287", RS_DATLEAST, 8, 0, "first run of at least n 8's" },
    { "A048940", RS_DATLEAST, 9, 0, "first run of at least n 9's" },
    { "A096764", RS_DEXACT, 0, 0, "first run of exactly n 0's" },
    { "A096755", RS_DEXACT, 1, 0, "first run of exactly n 1's" },
    { "A096756", RS_DEXACT, 2, 0, "first run of exactly n 2's" },
    { "A096757", RS_DEXACT, 3, 0, "first run of exactly n 3's" },
    { "A096758", RS_DEXACT, 4, 0, "first run of exactly n 4's" },
    { "A096759", RS_DEXACT, 5, 0, "first run of exactly n 5's" },
    { "A096760", RS_DEXACT, 6, 0, "first run of exactly n 6's" },
    { "A096761", RS_DEXACT, 7, 0, "first run of exactly n 7's" },
    { "A096762", RS_DEXACT, 8, 0, "first run of exactly n 8's" },
    { "A096763", RS_DEXACT, 9, 0, "first run of exactly n 9's" },
    { "A081876", RS_PFX, 0, 0, "second occurrence of pi's first n digits (3 = index 0)" },
    { "A065593", RS_PFX, 0, 1, "second occurrence of pi's first n digits (3 = index 1)" },
    { "A090898", RS_PFX, 1, 0, "first occurrence of e's first n digits" },
    { "A121280", RS_PFX, 2, 0, "first occurrence of 1,2,...,n concatenated (3 = index 0)" },
    { "A068987", RS_PFX, 2, 1, "first occurrence of 1,2,...,n concatenated (3 = index 1)" },
    { "A323036", RS_PFX, 3, 0, "second occurrence of pi's first n digits after the point" },
    { "A287994", RS_DBL_POS, 0, 0, "first n-digit block repeated at once (no leading zero), start" },
    { "A290977", RS_DBL_VAL, 0, 0, "  ... the block" },
    { "A228988", RS_MISS_S, 0, 0, "smallest number missing from the first 10^n digits" },
    { "A260627", RS_MISS_L, 0, 0, "largest n-digit number missing from the first 10^n digits" },
    { "A099291", RS_COUNT, 0, 0, "0's in the first 10^n digits" },
    { "A099292", RS_COUNT, 1, 0, "1's in the first 10^n digits" },
    { "A099293", RS_COUNT, 2, 0, "2's in the first 10^n digits" },
    { "A099294", RS_COUNT, 3, 0, "3's in the first 10^n digits" },
    { "A099295", RS_COUNT, 4, 0, "4's in the first 10^n digits" },
    { "A099296", RS_COUNT, 5, 0, "5's in the first 10^n digits" },
    { "A099297", RS_COUNT, 6, 0, "6's in the first 10^n digits" },
    { "A099298", RS_COUNT, 7, 0, "7's in the first 10^n digits" },
    { "A099299", RS_COUNT, 8, 0, "8's in the first 10^n digits" },
    { "A099300", RS_COUNT, 9, 0, "9's in the first 10^n digits" },
};
#define NRSEQ ((int)(sizeof RSEQ / sizeof RSEQ[0]))
#define RTERMS 64               /* terms per sequence tracked */

static uint64_t ex_d[10][RCAP + 1];     /* first start of a run of exactly L of digit d (L = RCAP: RCAP or more) */
static int pend_ok, pend_poison;        /* a run is in progress at the end of what has been merged */
static uint8_t pend_d;
static uint64_t pend_start, pend_len;
static int open_ok;                     /* the run still open where the scan ended: at least open_len */
static uint8_t open_d;
static uint64_t open_start, open_len;
static uint64_t g_pfirst[NPFX][PFX_MAX + 1];
static uint64_t g_dpos[2][DMAX + 1], g_dval[2][DMAX + 1];   /* first doubled n-block: [0] any, [1] strict */
static uint64_t miss_upto;              /* missing-number terms are final for 10^n <= this (set at the end) */
static uint64_t g_cnt[10], cnt_at[20][10];
static int cnt_have[20];
static uint64_t merged_chunks;
static uint8_t announced[NRSEQ][RTERMS + 1];
static FILE *rec_fp;                    /* -R: every term as found, then the summary */
static int rec_dirty;                   /* something new to announce */
static int counts_partial;              /* -s: counts cover the scanned range only, not OEIS terms */

/*
 * record_run - a complete run (both ends seen) of digit d: keep the first
 * start per (digit, exact length).  Runs whose start may precede the scan
 * (-s) are dropped.
 */
static void record_run(uint8_t d, uint64_t start, uint64_t len, int poison)
{
    if (poison) return;
    uint64_t L = len > RCAP ? RCAP : len;
    if (!ex_d[d][L] || start < ex_d[d][L]) { ex_d[d][L] = start; rec_dirty = 1; }
}

/*
 * merge_records - fold one chunk's record summary into the totals, in
 * chunk order: its first run continues the run in progress, its last run
 * becomes the run in progress, prefix and count results are kept where
 * nothing earlier had them.
 */
static void merge_records(const slot_t *s)
{
    const recinfo *R = &s->rec;
    if (g_runs) {
        const int whole = R->head_len == s->npos;
        const int head_poison = merged_chunks == 0 && s->first > 1 && !g_shift;  /* -s: may continue an unseen run */
        if (pend_ok && pend_d == R->head_d) {
            pend_len += R->head_len;
            if (!whole) { record_run(pend_d, pend_start, pend_len, pend_poison); pend_ok = 0; }
        } else {
            if (pend_ok) record_run(pend_d, pend_start, pend_len, pend_poison);
            pend_ok = 0;
            if (whole) {
                pend_ok = 1; pend_poison = head_poison; pend_d = R->head_d;
                pend_start = s->first; pend_len = s->npos;
            } else {
                record_run(R->head_d, s->first, R->head_len, head_poison);
            }
        }
        if (!whole) {
            for (int d = 0; d < 10; d++)
                for (int L = 1; L <= RCAP; L++)
                    if (R->rfirst[d][L]) record_run((uint8_t)d, R->rfirst[d][L], (uint64_t)L, 0);
            pend_ok = 1; pend_poison = 0; pend_d = R->tail_d;
            pend_start = s->first + s->npos - R->tail_len; pend_len = R->tail_len;
        }
    }
    if (g_prefix)
        for (int f = 0; f < NPFX; f++)
            for (int k = 1; k <= PFX_MAX; k++)
                if (!g_pfirst[f][k] && R->pfirst[f][k]) { g_pfirst[f][k] = R->pfirst[f][k]; rec_dirty = 1; }
    if (g_doubles)
        for (int r = 0; r < 2; r++)
            for (int n = 1; n <= DMAX; n++)
                if (!g_dpos[r][n] && R->dpos[r][n]) {
                    g_dpos[r][n] = R->dpos[r][n];
                    g_dval[r][n] = R->dval[r][n];
                    rec_dirty = 1;
                }
    if (g_counts) {
        for (int j = 0; j < R->npow; j++) {
            int e = 0;
            while (e < 19 && POW10[e] != R->pow_at[j]) e++;
            for (int d = 0; d < 10; d++) cnt_at[e][d] = g_cnt[d] + R->pow_cnt[j][d];
            cnt_have[e] = 1;
            rec_dirty = 1;
        }
        for (int d = 0; d < 10; d++) g_cnt[d] += R->cnt[d];
    }
    merged_chunks++;
}

/* derived from ex_d (and the open run) by derive(): first starts of runs
 * of exactly / at least n, per digit and over all digits */
static uint64_t ex_any[RCAP + 1], atl_d[10][RCAP + 2], atl_any[RCAP + 2];
static int ex_any_dig[RCAP + 1], atl_any_dig[RCAP + 2];
static uint64_t rec_list[RCAP + 1];     /* A084073 terms after a(1), as after-decimal positions */
static int nrec_list;

/*
 * derive - recompute the derived run tables: "at least n" is the earliest
 * "exactly L" with L >= n (or the run still open at the end of the scan),
 * and the record-breaking runs are the distinct "at least n" starts.
 */
static void derive(void)
{
    for (int n = 1; n < RCAP; n++) {
        ex_any[n] = 0; ex_any_dig[n] = -1;
        for (int d = 0; d < 10; d++)
            if (ex_d[d][n] && (!ex_any[n] || ex_d[d][n] < ex_any[n])) { ex_any[n] = ex_d[d][n]; ex_any_dig[n] = d; }
    }
    for (int d = 0; d < 10; d++) {
        atl_d[d][RCAP + 1] = 0;
        for (int n = RCAP; n >= 1; n--) {
            uint64_t v = atl_d[d][n + 1], e = ex_d[d][n];
            if (e && (!v || e < v)) v = e;
            if (open_ok && open_d == d && open_len >= (uint64_t)n && (!v || open_start < v)) v = open_start;
            atl_d[d][n] = v;
        }
    }
    for (int n = 1; n <= RCAP; n++) {
        atl_any[n] = 0; atl_any_dig[n] = -1;
        for (int d = 0; d < 10; d++)
            if (atl_d[d][n] && (!atl_any[n] || atl_d[d][n] < atl_any[n])) { atl_any[n] = atl_d[d][n]; atl_any_dig[n] = d; }
    }
    nrec_list = 0;
    for (int n = 2; n <= RCAP && atl_any[n]; n++)
        if (!nrec_list || atl_any[n] != rec_list[nrec_list - 1]) rec_list[nrec_list++] = atl_any[n];
}

/*
 * rseq_enabled - is the family behind sequence q being computed?
 */
static int rseq_enabled(int q)
{
    int k = RSEQ[q].kind;
    if (k == RS_PFX) return g_prefix;
    if (k == RS_COUNT) return g_counts;
    if (k == RS_DBL_POS || k == RS_DBL_VAL) return g_doubles;
    if (k == RS_MISS_S || k == RS_MISS_L) return g_missing;
    return g_runs;
}

/*
 * rseq_term - a(n) of record sequence q, if known; *where gets the
 * position in pi it refers to (for deciding what to print live).
 */
static int rseq_term(int q, int n, uint64_t *val, uint64_t *where)
{
    const recseq *S = &RSEQ[q];
    uint64_t p;
    *where = 0;
    if (n < 1) return 0;
    switch (S->kind) {
    case RS_EXACT: case RS_EXACT_DIG: case RS_ATLEAST: case RS_ATLEAST_DIG: {
        if (n == 1) { *val = S->kind == RS_EXACT || S->kind == RS_ATLEAST ? 1 : 3; return 1; }   /* the 3 itself */
        int exact = S->kind == RS_EXACT || S->kind == RS_EXACT_DIG;
        if (n >= RCAP) return 0;
        p = exact ? ex_any[n] : atl_any[n];
        if (!p) return 0;
        *where = p;
        *val = S->kind == RS_EXACT || S->kind == RS_ATLEAST ? p + 1 : (uint64_t)(exact ? ex_any_dig[n] : atl_any_dig[n]);
        return 1;
    }
    case RS_RECORD:                      /* a(1) is the 3; then the distinct A049522 starts */
        if (n == 1) { *val = 1; return 1; }
        if (n - 2 >= nrec_list) return 0;
        *where = rec_list[n - 2];
        *val = rec_list[n - 2] + 1;
        return 1;
    case RS_DEXACT: case RS_DATLEAST:
        if (n >= RCAP) return 0;
        p = S->kind == RS_DEXACT ? ex_d[S->d][n] : atl_d[S->d][n];
        if (!p) return 0;
        *val = p + (uint64_t)S->off;
        *where = p;
        return 1;
    case RS_PFX: {
        int len = S->d == 2 ? (n <= 9 ? n : 9 + 2 * (n - 9)) : n;
        if (len < 1 || len > PFX_MAX || !g_pfirst[S->d][len]) return 0;
        *val = g_pfirst[S->d][len] + (uint64_t)S->off;
        *where = g_pfirst[S->d][len];
        return 1;
    }
    case RS_COUNT:
        if (counts_partial || n < 1 || n > 19 || !cnt_have[n]) return 0;
        *val = cnt_at[n][S->d];
        *where = POW10[n];
        return 1;
    case RS_DBL_POS: case RS_DBL_VAL:
        if (n > DMAX || !g_dpos[1][n]) return 0;
        *where = g_dpos[1][n];
        *val = S->kind == RS_DBL_POS ? g_dpos[1][n] : g_dval[1][n];
        return 1;
    case RS_MISS_S:                      /* smallest unset candidate */
        if (n > MISS_NMAX || POW10[n] > miss_upto) return 0;
        for (uint64_t i = 0; i < MS_BITS; i++)
            if (!bit_get(miss_s[n], i)) { *val = miss_lo[n] + i; *where = POW10[n]; return 1; }
        return 0;
    case RS_MISS_L:                      /* largest unset n-digit candidate */
        if (n > MISS_NMAX || POW10[n] > miss_upto) return 0;
        for (uint64_t i = miss_lsize[n]; i-- > 0; )
            if (!bit_get(miss_l[n], i)) { *val = miss_lbase[n] + i; *where = POW10[n]; return 1; }
        return 0;
    }
    return 0;
}

/*
 * announce_terms - print every record term that became known: always to
 * the -R file, to stdout only beyond position 10^9 (the early terms are
 * all in the final summary).
 */
static void announce_terms(void)
{
    char b1[40];
    derive();
    for (int q = 0; q < NRSEQ; q++) {
        if (!rseq_enabled(q)) continue;
        for (int n = 1; n <= RTERMS; n++) {
            uint64_t v, w;
            if (announced[q][n] || !rseq_term(q, n, &v, &w)) continue;
            announced[q][n] = 1;
            if (w >= 1000000000ULL)
                printf("TERM (%s): a(%d) = %s\n", RSEQ[q].id, n, fmt_u64(v, b1, sizeof b1));
            if (rec_fp) fprintf(rec_fp, "TERM %s %d %" PRIu64 "\n", RSEQ[q].id, n, v);
        }
    }
}

/*
 * print_summary - every record sequence with its terms up to the first
 * gap (plain numbers, ready for an OEIS data line), the first missing
 * term, and any later terms already known.
 */
static void print_summary(FILE *fp, uint64_t done_pos, uint64_t scan_start)
{
    char b1[40];
    derive();
    fprintf(fp, "Record sequences (first occurrences and counts, each in its own position convention):\n");
    if (scan_start > 1 && !g_shift)
        fprintf(fp, "  (scan started at position %s: first occurrences are within the scanned range)\n",
                fmt_u64(scan_start, b1, sizeof b1));
    for (int q = 0; q < NRSEQ; q++) {
        if (!rseq_enabled(q)) continue;
        fprintf(fp, "  %s  %s\n    ", RSEQ[q].id, RSEQ[q].what);
        int n = 1, col = 4;
        uint64_t v, w;
        for (; n <= RTERMS && rseq_term(q, n, &v, &w); n++) {
            char t[32];
            int l = snprintf(t, sizeof t, "%" PRIu64, v);
            if (n > 1) {
                if (col + l + 2 > 100) { fputs(",\n    ", fp); col = 4; }
                else { fputs(", ", fp); col += 2; }
            }
            fputs(t, fp);
            col += l;
        }
        if (n == 1) fputs("(none)", fp);
        if (RSEQ[q].kind == RS_COUNT || RSEQ[q].kind == RS_MISS_S || RSEQ[q].kind == RS_MISS_L) {
            if (n <= MISS_NMAX && (RSEQ[q].kind == RS_COUNT || POW10[n] > miss_upto))
                fprintf(fp, "\n    a(%d) needs the first 10^%d digits\n", n, n);
            else
                fprintf(fp, "\n    a(%d): no candidate missing in the range tracked\n", n);
            if (RSEQ[q].kind == RS_MISS_S && n > 3)
                fprintf(fp, "    (a(n) for n >= 3 is searched from 10^(n-2): every smaller number occurs in the first\n"
                            "     10^n digits, since A036903(n-2) < 10^n)\n");
            continue;
        }
        fprintf(fp, "\n    a(%d): not found in the first %s digits", n, fmt_u64(done_pos, b1, sizeof b1));
        for (int m = n + 1; m <= RTERMS; m++)
            if (rseq_term(q, m, &v, &w)) fprintf(fp, "; a(%d) = %" PRIu64, m, v);
        fputc('\n', fp);
    }
    if (g_doubles)
        for (int n = 1; n <= DMAX; n++)
            if (g_dpos[0][n] && g_dpos[0][n] != g_dpos[1][n])
                fprintf(fp, "  note: with a leading zero allowed, the first doubled %d-digit block is %0*" PRIu64
                            " at position %s (A287994/A290977 use the no-leading-zero reading)\n",
                        n, n, g_dval[0][n], fmt_u64(g_dpos[0][n], b1, sizeof b1));
    if (g_counts) {
        /* totals, so a later -s run over the following digits can be added
         * to these to give counts for longer prefixes */
        char b2[40];
        fprintf(fp, "  digit counts, positions %s..%s:", fmt_u64(scan_start, b1, sizeof b1), fmt_u64(done_pos, b2, sizeof b2));
        for (int d = 0; d < 10; d++) fprintf(fp, " %d:%" PRIu64, d, g_cnt[d]);
        fputc('\n', fp);
        if (counts_partial)
            for (int e = 1; e < 20; e++)
                if (cnt_have[e]) {
                    fprintf(fp, "  digit counts, positions %s..10^%d:", fmt_u64(scan_start, b1, sizeof b1), e);
                    for (int d = 0; d < 10; d++) fprintf(fp, " %d:%" PRIu64, d, cnt_at[e][d]);
                    fputc('\n', fp);
                }
    }
}

/*
 * deadline_in - absolute CLOCK_REALTIME time secs from now, for
 * pthread_cond_timedwait.
 */
static void deadline_in(struct timespec *ts, double secs)
{
    struct timespec now;
    clock_gettime(CLOCK_REALTIME, &now);
    long long ns = (long long)now.tv_nsec + (long long)(secs * 1e9);
    ts->tv_sec = now.tv_sec + (time_t)(ns / 1000000000LL);
    ts->tv_nsec = (long)(ns % 1000000000LL);
}

/*
 * main - parse options (defaulting to all sparse conventions), open the
 * digit stream (it must start at position 1, since every check is relative
 * to the start of pi), start the reader and workers, and print each
 * chunk's hits in order with a status line on stderr.
 */
int main(int argc, char **argv)
{
    const char *path = NULL, *out_path = NULL, *rec_path = NULL;
    uint64_t limit = UINT64_MAX, chunk = 16ULL << 20, start_pos = 1;
    double status_secs = 60;
    int only = 0;
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    int nthreads = ncpu >= 8 ? 8 : (int)(ncpu > 0 ? ncpu : 1);

    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-p") && i + 1 < argc)      path = argv[++i];
        else if (!strcmp(argv[i], "-n") && i + 1 < argc) {
            if (parse_count(argv[++i], &limit) != 0) die("bad digit count '%s'", argv[i]);
        }
        else if (!strcmp(argv[i], "-s") && i + 1 < argc) {
            if (parse_count(argv[++i], &start_pos) != 0 || start_pos < 1 || start_pos >= POS_LIMIT)
                die("bad start position '%s'", argv[i]);
        }
        else if (!strcmp(argv[i], "-o") && i + 1 < argc) out_path = argv[++i];
        else if (!strcmp(argv[i], "-t") && i + 1 < argc) {
            nthreads = atoi(argv[++i]);
            if (nthreads < 1 || nthreads > 256) die("-t must be 1..256");
        }
        else if (!strcmp(argv[i], "-c") && i + 1 < argc) {
            if (parse_mem_size(argv[++i], &chunk) != 0 || chunk < 1024 || chunk > (1ULL << 32))
                die("bad chunk size '%s' (1K..4G digits)", argv[i]);
        }
        else if (!strcmp(argv[i], "-I") && i + 1 < argc) {
            status_secs = atof(argv[++i]);
            if (status_secs <= 0) die("bad -I");
        }
        else if (!strcmp(argv[i], "--slow")) g_slow = 1;
        else if (!strcmp(argv[i], "-1")) { only = 1; add_offset(0, 0); }
        else if (!strcmp(argv[i], "-0")) { only = 1; add_offset(-1, 0); }
        else if (!strcmp(argv[i], "-3")) { only = 1; add_offset(1, 0); }
        else if (!strcmp(argv[i], "-d") && i + 1 < argc) { only = 1; parse_offsets(argv[++i], 0); }
        else if (!strcmp(argv[i], "-r") && i + 1 < argc) { only = 1; parse_offsets(argv[++i], 1); }
        else if (!strcmp(argv[i], "-x") && i + 1 < argc) { only = 1; parse_u64_list(argv[++i], "multiplier", add_mult); }
        else if (!strcmp(argv[i], "-m") && i + 1 < argc) { only = 1; parse_u64_list(argv[++i], "modulus", add_mod); }
        else if (!strcmp(argv[i], "--pithy")) { only = 1; opt_pithy = 1; }
        else if (!strcmp(argv[i], "--runs")) { only = 1; g_runs = 1; }
        else if (!strcmp(argv[i], "--prefix")) { only = 1; g_prefix = 1; }
        else if (!strcmp(argv[i], "--counts")) { only = 1; g_counts = 1; }
        else if (!strcmp(argv[i], "--doubles")) { only = 1; g_doubles = 1; }
        else if (!strcmp(argv[i], "--missing")) { only = 1; g_missing = 1; }
        else if (!strcmp(argv[i], "--records")) { only = 1; g_runs = g_prefix = g_counts = g_doubles = g_missing = 1; }
        else if (!strcmp(argv[i], "-R") && i + 1 < argc) rec_path = argv[++i];
        else if (!strcmp(argv[i], "-h")) usage(argv[0]);
        else if (!strcmp(argv[i], "-V")) { print_version("piself"); return 0; }
        else if (argv[i][0] != '-' && !path) path = argv[i];
        else usage(argv[0]);
    }
    if (!path) usage(argv[0]);
    printf("piself v%s\n", PI_TOOLS_VERSION);
    if (!only) {                       /* default: check everything known */
        for (int64_t d = -1; d <= 5; d++) add_offset(d, 0);
        add_offset(0, 1);
        add_offset(1, 1);
        add_mult(2);
        add_mult(3);
        opt_pithy = 1;
        g_runs = g_prefix = g_counts = g_doubles = g_missing = 1;
    }
    build_checks();
    build_groups();

    if (out_path) {
        hits_fp = fopen(out_path, "w");
        if (!hits_fp) die("cannot open output file '%s': %s", out_path, strerror(errno));
    }
    if (rec_path) {
        rec_fp = fopen(rec_path, "w");
        if (!rec_fp) die("cannot open records file '%s': %s", rec_path, strerror(errno));
    }
    if (g_prefix) prefix_init();

    install_signals();

    pireader_open(&rd, path, SELF_L, (size_t)chunk, limit);
    /* last position the scan can reach (0 = unknown), for percent done */
    uint64_t end_pos = 0;
    if (rd.digits_est) end_pos = rd.first_pos - 1 + (limit < rd.digits_est ? limit : rd.digits_est);
    else if (limit != UINT64_MAX) end_pos = rd.first_pos - 1 + limit;
    /* every check uses absolute positions, so the scan may start anywhere:
     * at -s, or at the first block of a ycd set that lacks block 0 */
    if (start_pos > rd.first_pos) {
        if (pistream_seek(&rd.ps, start_pos) != 0)
            die("this source cannot be seeked (text with non-digit bytes); -s needs a ycd set or a digits-only text file");
        uint64_t skipped = start_pos - rd.first_pos;
        rd.base = rd.next_pos = start_pos;
        if (rd.limit != UINT64_MAX) rd.limit = rd.limit > skipped ? rd.limit - skipped : 0;
    }
    const char *tb = getenv("PISELF_TEST_BASE");
    if (tb && *tb) {
        char *end;
        errno = 0;
        unsigned long long v = strtoull(tb, &end, 10);
        if (*end || errno || v < 1 || v >= POS_LIMIT) die("bad PISELF_TEST_BASE '%s'", tb);
        if (rd.next_pos != 1) die("PISELF_TEST_BASE needs a source starting at position 1 and no -s");
        g_shift = (uint64_t)v - 1;
        if (end_pos) end_pos += g_shift;
        char b[40];
        printf("TEST MODE (PISELF_TEST_BASE): the source's first digit is taken as position %s\n", fmt_u64(v, b, sizeof b));
    }

    char b1[40], b2[40], b3[40], d1[32], d2[32], convs[1024] = "";
    for (int c = 0; c < nck; c++) {
        if (ck[c].kind == K_PITHY) continue;
        if (*convs) strcat(convs, ", ");
        strcat(convs, ck[c].label);
    }
    if (opt_pithy) { if (*convs) strcat(convs, ", "); strcat(convs, "pithy"); }
    if (g_runs) { if (*convs) strcat(convs, ", "); strcat(convs, "runs"); }
    if (g_prefix) { if (*convs) strcat(convs, ", "); strcat(convs, "prefixes"); }
    if (g_counts) { if (*convs) strcat(convs, ", "); strcat(convs, "digit counts"); }
    if (g_doubles) { if (*convs) strcat(convs, ", "); strcat(convs, "doubled blocks"); }
    if (g_missing && (rd.next_pos > 1 || g_shift)) {
        g_missing = 0;
        printf("  (missing numbers need the scan to start at position 1: --missing dropped)\n");
    }
    if (g_missing) { missing_init(); if (*convs) strcat(convs, ", "); strcat(convs, "missing numbers"); }
    printf("Scanning %s for self-locating numbers (%s; up to %s digits)\n",
           path, convs, limit == UINT64_MAX ? "all" : fmt_u64(limit, b1, sizeof b1));
    printf("  %d worker thread%s, %s-digit chunks%s\n", nthreads, nthreads == 1 ? "" : "s",
           fmt_u64(chunk, b1, sizeof b1), g_slow ? ", --slow: every candidate tested directly" : "");
    const uint64_t scan_start = g_shift + rd.next_pos;      /* first position tested */
    counts_partial = scan_start > 1 && !g_shift;
    if (scan_start > 1 && !g_shift)
        printf("  starting at position %s; windows before it are not tested\n", fmt_u64(scan_start, b1, sizeof b1));
    fflush(stdout);

    nslots = 2 * nthreads + 2;
    slots = calloc((size_t)nslots, sizeof *slots);
    if (!slots) die("out of memory");
    for (int i = 0; i < nslots; i++) {
        slots[i].buf = malloc((size_t)chunk + SELF_L + YCD_DIGITS_PER_WORD + 64);
        if (!slots[i].buf) die("cannot allocate chunk ring (%d x %s digits)", nslots, fmt_u64(chunk, b1, sizeof b1));
    }

    uint8_t *rd_own = rd.buf;           /* pireader's buffer: the reader thread fills slot buffers */
    double t0 = now_sec(), t_last = t0;
    pthread_t rth, *wth = calloc((size_t)nthreads, sizeof *wth);
    if (!wth) die("out of memory");
    if (pthread_create(&rth, NULL, reader_main, NULL)) die("pthread_create(reader) failed");
    for (int i = 0; i < nthreads; i++)
        if (pthread_create(&wth[i], NULL, worker_main, NULL)) die("pthread_create(worker) failed");

    /* print finished chunks in order; status line on stderr */
    const int tty = isatty(2);
    const double interval = tty ? 1.0 : status_secs;
    uint64_t flushed = 0, done_pos = scan_start - 1, last_done = done_pos;
    uint64_t total = end_pos >= scan_start ? end_pos - scan_start + 1 : 0;
    int status_shown = 0;
    for (;;) {
        pthread_mutex_lock(&ring_mtx);
        int have, fin;
        for (;;) {
            have = flushed < chunks_published && slots[flushed % (uint64_t)nslots].state == 3;
            fin = producing_done && flushed >= chunks_published;
            if (have || fin) break;
            struct timespec ts;
            deadline_in(&ts, 0.25);
            if (pthread_cond_timedwait(&ring_done, &ring_mtx, &ts) == ETIMEDOUT) break;
        }
        pthread_mutex_unlock(&ring_mtx);
        if (have) {
            slot_t *s = &slots[flushed % (uint64_t)nslots];
            if (s->hits.n) {
                if (status_shown) { fputs("\r\033[K", stderr); status_shown = 0; }
                for (size_t j = 0; j < s->hits.n; j++) print_hit(&s->hits.v[j]);
                nhits += s->hits.n;
                fflush(stdout);
                if (hits_fp) fflush(hits_fp);       /* an interrupted run keeps everything found so far */
            }
            if (g_runs || g_prefix || g_counts || g_doubles || g_missing) {
                merge_records(s);
                if (rec_dirty) {
                    if (status_shown) { fputs("\r\033[K", stderr); status_shown = 0; }
                    announce_terms();
                    rec_dirty = 0;
                    fflush(stdout);
                    if (rec_fp) fflush(rec_fp);
                }
            }
            done_pos = s->first + s->npos - 1;
            pthread_mutex_lock(&ring_mtx);
            s->state = 0;
            flushed++;
            pthread_cond_broadcast(&ring_can_fill);
            pthread_mutex_unlock(&ring_mtx);
        } else if (fin) {
            break;
        }
        double t = now_sec();
        if (t - t_last >= interval) {
            double dt = t - t_last, rate = (double)(done_pos - last_done) / dt;
            uint64_t scanned = done_pos + 1 - scan_start;
            double pct = total ? 100.0 * (double)scanned / (double)total : 0;
            double eta = (rate > 0 && total > scanned) ? (double)(total - scanned) / rate : -1;
            fprintf(stderr, "%s[%s] pos %s", tty ? "\r\033[K" : "", fmt_duration(t - t0, d1, sizeof d1),
                    fmt_u64(done_pos, b1, sizeof b1));
            if (total) fprintf(stderr, " (%.1f%% done)", pct);
            fprintf(stderr, "  %.0f M digits/s  %s hit%s", rate / 1e6, fmt_u64(nhits, b2, sizeof b2), nhits == 1 ? "" : "s");
            if (eta >= 0) fprintf(stderr, "  ETA %s", fmt_duration(eta, d2, sizeof d2));
            fputs(tty ? "" : "\n", stderr);
            fflush(stderr);
            status_shown = tty;
            t_last = t;
            last_done = done_pos;
        }
    }
    pthread_join(rth, NULL);
    for (int i = 0; i < nthreads; i++) pthread_join(wth[i], NULL);
    if (status_shown) fputs("\r\033[K", stderr);

    double dt = now_sec() - t0;
    uint64_t scanned = done_pos + 1 - scan_start;
    printf("%s: scanned %s digits in %s (%s digits/s), %s hit%s\n",
           g_stop ? "Interrupted" : "Done",
           fmt_u64(scanned, b1, sizeof b1), fmt_duration(dt, d1, sizeof d1),
           fmt_u64(dt > 0 ? (uint64_t)((double)scanned / dt) : 0, b2, sizeof b2),
           fmt_u64(nhits, b3, sizeof b3), nhits == 1 ? "" : "s");
    if (g_stop && !g_shift)
        printf("Every window up to position %s was tested; continue with -s %" PRIu64 " (and a new -o file)\n",
               fmt_u64(done_pos, b1, sizeof b1), done_pos + 1);

    if (g_runs || g_prefix || g_counts || g_doubles || g_missing) {
        if (g_missing) miss_upto = done_pos;   /* every window ending by here has been marked */
        if (pend_ok && !pend_poison) {          /* the last run may continue past the scan: "at least" only */
            open_ok = 1; open_d = pend_d; open_start = pend_start; open_len = pend_len;
        }
        announce_terms();
        print_summary(stdout, done_pos, scan_start);
        if (rec_fp) { print_summary(rec_fp, done_pos, scan_start); fclose(rec_fp); }
    }
    if (hits_fp) fclose(hits_fp);
    rd.buf = rd_own;
    pireader_close(&rd);
    for (int i = 0; i < nslots; i++) { free(slots[i].buf); free(slots[i].hits.v); }
    free(slots);
    free(wth);
    return 0;
}
