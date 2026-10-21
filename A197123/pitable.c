/*
 * pitable.c - scans of pi that keep a table of everything seen so far:
 * which string turns up last, and which string first reaches n
 * appearances.  The answers depend on the order the digits arrive in, so
 * they do not fit piself's independent per-chunk checks.
 *
 *   --last-prime N   A076106: of all N-digit primes, the last to appear in
 *                    the digits after the point; A076130: where it starts.
 *   --last-string N  A032510: the last N-digit string to appear in
 *                    3.14159... (the 3 counts); A036903: where its first
 *                    occurrence ends, in digits after the point; A080597 =
 *                    A036903 + 1.
 *   --nth K          the first K-digit string to appear n times (the 3
 *                    counts, leading zeros allowed), n = 1, 2, ...: A096567
 *                    (K=1), A276992 (2), A276993 (3), A276686 (4), A277171
 *                    (5), A291599 (6), A291600 (10); written as a b-file.
 *
 * --last-*: phase 1 marks every window starting in the first P1 digits in a
 * bitmap; the order does not matter there, so any worker takes any chunk
 * and sets bits atomically.  The ~2*10^5 candidates still unmarked are the
 * only ones that can be last (the primes among them are picked out by
 * Miller-Rabin).  Phase 2 reads on from P1 for the first occurrence of
 * each, merging the chunks in order, until every one has appeared; the
 * latest of those first occurrences is the answer.
 *
 * --nth: up to K = 6 one thread counts every window in order.  From K = 7
 * the windows go in batches of about 4*10^9: workers sort each chunk's
 * windows into 10,000 buckets by their first four digits, then each bucket
 * of the batch is counted, in order, in its own slice of the table, which
 * is small enough to stay in cache.  A count that passes the highest count
 * reached before the batch is a record; the earliest record for each
 * count, over all buckets, is that term.
 *
 * Usage:  pitable -p SOURCE (--last-prime N | --last-string N | --nth K) [options]
 */
#include "pi_common.h"
#include <math.h>

#define WIN     16                  /* chunk overlap: windows up to 16 digits */
#define MAXW    64                  /* worker threads */
#define PB      32                  /* prefetch batch */
#define K0      200000.0            /* phase 1 runs until about this many candidates are left */
#define NG      10000               /* --nth batches: buckets by the first four digits */
#define MAXCH   1024                /* chunks per batch (10 bits of a key) */

enum { M_NONE, M_LAST_PRIME, M_LAST_STRING, M_NTH };

static int g_mode = M_NONE, g_n, nthreads, g_simple, g_pool;
static uint64_t g_chunk = 16ULL << 20, g_limit = UINT64_MAX, g_p1 = UINT64_MAX, g_levels = 10000, g_batch;
static const char *g_src, *g_out, *g_bfile;
static double g_status_secs = 60;
static FILE *out_fp;

/*
 * usage - print the help to stderr and exit(1).
 */
static void usage(const char *argv0)
{
    fprintf(stderr,
        "pitable v" PI_TOOLS_VERSION " - scans of pi that keep a table of everything seen so far\n"
        "Usage: %s -p SOURCE MODE [options]\n"
        "\n"
        "Modes:\n"
        "  --last-prime N   the last N-digit prime to appear (N = 1..12): A076106, A076130\n"
        "  --last-string N  the last N-digit string to appear (N = 1..12): A032510,\n"
        "                   A036903, A080597\n"
        "  --nth K          the first K-digit string to appear n times (K = 1..10):\n"
        "                   A096567, A276992, A276993, A276686, A277171, A291599 (K = 1..6),\n"
        "                   A291600 (K = 10); stops once --levels terms are settled\n"
        "\n"
        "Options:\n"
        "  -p SOURCE    pi digits: text from \"3.\" or a ycd set that includes block 0\n"
        "  -n N         read at most the first N digits (500M, 1B, all) [all]\n"
        "  -t N         worker threads [min(16, CPUs)]\n"
        "  -c SIZE      digits per chunk [16M]\n"
        "  -P N         --last-*: end of phase 1 [chosen to leave ~2*10^5 candidates]\n"
        "  --levels N   --nth: terms to settle [10000]\n"
        "  --batch N    --nth, K >= 7: windows per batch [min(4G, RAM/128)]\n"
        "  --pool N     --nth, K >= 7: threads counting the batches [-t]\n"
        "  --simple     --nth: count in one thread, in order (a check on the batches)\n"
        "  -b FILE      --nth: write the terms as an OEIS b-file\n"
        "  -o FILE      write TERM lines (TERM Axxxxxx n value)\n"
        "  -I SECS      status interval when stderr is not a terminal [60]\n"
        "  -V           print version and exit\n"
        "  -h           this help\n"
        "\n"
        "Memory: --last-prime 12 30 GB; --last-string N 10^N bits (125 GB for N = 12);\n"
        "--nth 10 20 GB of counts plus 16 bytes per batch window (64 GB at 4G).\n", argv0);
    exit(1);
}

/* ------------------------------------------------------------------ */
/* Chunk ring (as in piself): reader -> workers -> main, in order      */
/* ------------------------------------------------------------------ */
typedef struct {
    uint8_t *buf;
    size_t ndigits, npos;           /* digits in buf; windows at first..first+npos-1 */
    uint64_t base, first, seq;      /* position of buf[0]; first window; chunk number */
    int tail, state;                /* state 0 free, 1 published, 2 taken, 3 done */
    uint32_t *fidx;                 /* phase 2: candidates first seen in this chunk */
    uint64_t *fpos;
    size_t nf, fcap;
} slot_t;

static slot_t *slots;
static int nslots;
static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t cv_fill = PTHREAD_COND_INITIALIZER, cv_take = PTHREAD_COND_INITIALIZER,
                      cv_done = PTHREAD_COND_INITIALIZER;
static uint64_t published, claimed, flushed, pass_from;
static int producing_done, described;
static volatile int stop_reading;
static pireader rd;
static void (*process_fn)(slot_t *s, int w);
static void (*merge_fn)(slot_t *s);
static int (*poll_fn)(void);
static void (*status_fn)(char *buf, size_t n);  /* progress of the search itself, for the status line */
static int open_ended;              /* the pass stops when the search is done: no ETA to the end of the source */

/*
 * reader_main - decode chunks straight into free slots (first carrying the
 * WIN-1 digit overlap to the offsets pireader_fill expects) and publish
 * them in order; windows before pass_from are dropped.
 */
static void *reader_main(void *arg)
{
    (void)arg;
    uint64_t seq = 0, next_pos = pass_from;
    while (!g_stop && !stop_reading) {
        slot_t *s = &slots[seq % (uint64_t)nslots];
        pthread_mutex_lock(&mtx);
        while (s->state != 0) pthread_cond_wait(&cv_fill, &mtx);
        pthread_mutex_unlock(&mtx);
        if (stop_reading) break;
        if (rd.started && rd.buf != s->buf) {
            size_t keep = rd.ndigits < WIN - 1 ? rd.ndigits : WIN - 1;
            memcpy(s->buf + rd.ndigits - keep, rd.buf + rd.ndigits - keep, keep);
        }
        rd.buf = s->buf;
        size_t nwin = pireader_fill(&rd);
        int tail = nwin == 0;
        size_t avail = rd.ndigits, npos = tail ? avail : nwin;
        if (npos == 0) break;
        uint64_t first = rd.base;
        if (first > next_pos) die("internal error: chunk at %" PRIu64 " leaves a gap after %" PRIu64, first, next_pos);
        if (first < next_pos) {
            uint64_t skip = next_pos - first;
            if (skip >= npos) { if (tail) break; continue; }
            first += skip;
            npos -= (size_t)skip;
        }
        s->ndigits = avail; s->base = rd.base; s->first = first; s->npos = npos; s->tail = tail;
        next_pos = first + npos;
        pthread_mutex_lock(&mtx);
        s->seq = seq;
        s->state = 1;
        published = ++seq;
        pthread_cond_broadcast(&cv_take);
        pthread_mutex_unlock(&mtx);
        if (tail) break;
    }
    pthread_mutex_lock(&mtx);
    producing_done = 1;
    pthread_cond_broadcast(&cv_take);
    pthread_cond_broadcast(&cv_done);
    pthread_mutex_unlock(&mtx);
    return NULL;
}

/*
 * worker_main - claim chunks in order (after the wait, so no two workers
 * take one), process each, mark it done for the in-order merge.
 */
static void *worker_main(void *arg)
{
    int w = (int)(intptr_t)arg;
    for (;;) {
        pthread_mutex_lock(&mtx);
        while (claimed >= published && !producing_done) pthread_cond_wait(&cv_take, &mtx);
        if (claimed >= published) { pthread_mutex_unlock(&mtx); break; }
        slot_t *s = &slots[claimed++ % (uint64_t)nslots];
        s->state = 2;
        pthread_mutex_unlock(&mtx);
        process_fn(s, w);
        pthread_mutex_lock(&mtx);
        s->state = 3;
        pthread_cond_broadcast(&cv_done);
        pthread_mutex_unlock(&mtx);
    }
    return NULL;
}

/*
 * run_pass - one scan of the windows starting at positions start.. (at
 * most limit digits from the start of the source) with the current
 * process/merge/poll functions and nw workers.  Returns the last position
 * covered: the last window of the last chunk merged, or the last digit
 * when the source or the limit ran out.
 */
static uint64_t run_pass(uint64_t start, uint64_t limit, int nw, const char *what)
{
    pireader_open(&rd, g_src, WIN, (size_t)g_chunk, limit);
    if (rd.first_pos != 1) die("pitable needs a source starting at position 1 (text from \"3.\", or a ycd set with block 0)");
    if (!described) {
        char d[256];
        pistream_describe(&rd.ps, d, sizeof d);
        printf("  source: %s\n", d);
        described = 1;
    }
    pass_from = 1;
    if (start > 1) {
        if (pistream_seek(&rd.ps, start) == 0) {
            if (rd.limit != UINT64_MAX) rd.limit = rd.limit > start - 1 ? rd.limit - (start - 1) : 0;
            rd.base = rd.next_pos = start;
        } else warn("this text has non-digit bytes, so it cannot be seeked: reading from the start");
        pass_from = start;
    }
    uint8_t *rd_own = rd.buf;
    published = claimed = flushed = 0;
    producing_done = 0;
    stop_reading = 0;
    for (int i = 0; i < nslots; i++) slots[i].state = 0;
    uint64_t end = 0;
    if (rd.digits_est) end = limit < rd.digits_est ? limit : rd.digits_est;
    else if (limit != UINT64_MAX) end = limit;
    pthread_t rth, wth[MAXW];
    if (pthread_create(&rth, NULL, reader_main, NULL)) die("pthread_create failed");
    for (int w = 0; w < nw; w++)
        if (pthread_create(&wth[w], NULL, worker_main, (void *)(intptr_t)w)) die("pthread_create failed");
    const int tty = isatty(2);
    double t0 = now_sec(), t_last = t0;
    uint64_t done_pos = start - 1, last_done = done_pos;
    int shown = 0;
    for (;;) {
        int have = 0, fin = 0;
        pthread_mutex_lock(&mtx);
        for (;;) {
            have = flushed < published && slots[flushed % (uint64_t)nslots].state == 3;
            fin = producing_done && flushed >= published;
            if (have || fin) break;
            struct timespec ts;
            clock_gettime(CLOCK_REALTIME, &ts);
            ts.tv_nsec += 250000000L;
            if (ts.tv_nsec >= 1000000000L) { ts.tv_sec++; ts.tv_nsec -= 1000000000L; }
            if (pthread_cond_timedwait(&cv_done, &mtx, &ts) == ETIMEDOUT) break;
        }
        pthread_mutex_unlock(&mtx);
        if (have) {
            slot_t *s = &slots[flushed % (uint64_t)nslots];
            if (merge_fn) merge_fn(s);
            done_pos = s->first + s->npos - 1;
            pthread_mutex_lock(&mtx);
            s->state = 0;
            flushed++;
            pthread_cond_broadcast(&cv_fill);
            pthread_mutex_unlock(&mtx);
        } else if (fin) break;
        if (!stop_reading && poll_fn && poll_fn()) {
            pthread_mutex_lock(&mtx);
            stop_reading = 1;
            pthread_cond_broadcast(&cv_fill);
            pthread_mutex_unlock(&mtx);
        }
        double t = now_sec();
        if (t - t_last >= (tty ? 1.0 : g_status_secs)) {
            char b1[40], d1[32], d2[32];
            double rate = (double)(done_pos - last_done) / (t - t_last);
            char extra[96] = "";
            if (status_fn) status_fn(extra, sizeof extra);
            fprintf(stderr, "%s[%s] %s: position %s", tty ? "\r\033[K" : "", fmt_duration(t - t0, d1, sizeof d1), what,
                    fmt_u64(done_pos, b1, sizeof b1));
            if (!open_ended && end > done_pos && rate > 0)
                fprintf(stderr, " (%.1f%%)  %.0f M digits/s  ETA %s",
                        100.0 * (double)(done_pos + 1 - start) / (double)(end + 1 - start), rate / 1e6,
                        fmt_duration((double)(end - done_pos) / rate, d2, sizeof d2));
            else fprintf(stderr, "  %.0f M digits/s", rate / 1e6);
            if (extra[0]) fprintf(stderr, "  %s", extra);
            fputs(tty ? "" : "\n", stderr);
            fflush(stderr);
            shown = tty;
            t_last = t;
            last_done = done_pos;
        }
    }
    pthread_join(rth, NULL);
    for (int w = 0; w < nw; w++) pthread_join(wth[w], NULL);
    if (shown) fputs("\r\033[K", stderr);
    rd.buf = rd_own;
    pireader_close(&rd);
    char b1[40], b2[40], b3[40], d1[32];
    double dt = now_sec() - t0;
    printf("  %s: positions %s..%s in %s (%s digits/s)%s\n", what, fmt_u64(start, b1, sizeof b1),
           fmt_u64(done_pos, b2, sizeof b2), fmt_duration(dt, d1, sizeof d1),
           fmt_u64(dt > 0 ? (uint64_t)((double)(done_pos + 1 - start) / dt) : 0, b3, sizeof b3),
           g_stop ? " - interrupted" : "");
    fflush(stdout);
    return done_pos;
}

/*
 * term - report one sequence term on stdout and in the -o file.
 */
static void term(const char *id, int n, uint64_t v)
{
    char b[40];
    printf("TERM (%s): a(%d) = %s\n", id, n, fmt_u64(v, b, sizeof b));
    if (out_fp) { fprintf(out_fp, "TERM %s %d %" PRIu64 "\n", id, n, v); fflush(out_fp); }
}

/* the value of the n digits at b */
static inline uint64_t wval(const uint8_t *b, int n)
{
    uint64_t v = 0;
    for (int j = 0; j < n; j++) v = v * 10 + b[j];
    return v;
}

/* ------------------------------------------------------------------ */
/* --last-prime / --last-string                                        */
/* ------------------------------------------------------------------ */
static uint64_t c_lo, c_hi;         /* the candidates are values in [c_lo, c_hi) */
static int c_prime, c_wheel;        /* primes only; bitmap indexed by the 30-wheel */
static uint64_t *seen, seen_bits, w_q0;
static uint64_t p1_end;             /* phase 1 marks the windows starting at 1..p1_end */
static const int8_t W30[30] = { -1, 0, -1, -1, -1, -1, -1, 1, -1, -1, -1, 2, -1, 3, -1,
                                -1, -1, 4, -1, 5, -1, -1, -1, 6, -1, -1, -1, -1, -1, 7 };
static const uint8_t R30[8] = { 1, 7, 11, 13, 17, 19, 23, 29 };
static const uint64_t PRIMES_BELOW_POW10[13] = { 0, 4, 25, 168, 1229, 9592, 78498, 664579, 5761455, 50847534,
                                                 455052511, 4118054813ULL, 37607912018ULL };
#define PRIME_END 0x28A             /* bit d set: a prime of 2+ digits can end in d */
static uint64_t *S, *S_first;       /* candidates left after phase 1 (ascending); first occurrence of each */
static size_t S_n, S_found;
static uint64_t *S_filter;
static int sf_shift;
static uint64_t **chunk_seen;       /* per worker: candidates already recorded in the current chunk */

/* bitmap index of window value v, or -1 if v cannot be a candidate */
static inline int64_t cand_index(uint64_t v)
{
    if (!c_wheel) return (int64_t)(v - c_lo);
    uint64_t q = v / 30;
    int r = W30[v - q * 30];
    return r < 0 ? -1 : (int64_t)((q - w_q0) * 8 + (uint64_t)r);
}

static inline void mark_bits(const uint64_t *wi, const uint64_t *wb, int nb)
{
    for (int j = 0; j < nb; j++)
        if (!(__atomic_load_n(&seen[wi[j]], __ATOMIC_RELAXED) & wb[j]))
            __atomic_fetch_or(&seen[wi[j]], wb[j], __ATOMIC_RELAXED);
}

/*
 * p1_chunk - phase 1: set the bit of every candidate-shaped window in this
 * chunk that starts at or before p1_end.  Bits are tested before the
 * atomic set; the words are prefetched a batch at a time.
 */
static void p1_chunk(slot_t *s, int w)
{
    (void)w;
    const int N = g_n;
    if (s->first > p1_end) return;
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    if (!c_prime && s->first == 1 && room + 1 >= (size_t)N) {      /* the window starting at the 3 */
        uint64_t v = 3 * POW10[N - 1] + wval(b, N - 1);
        __atomic_fetch_or(&seen[v >> 6], 1ULL << (v & 63), __ATOMIC_RELAXED);
    }
    if (room < (size_t)N) return;
    size_t lim = s->npos;
    if (lim > room - (size_t)N + 1) lim = room - (size_t)N + 1;
    if (lim > p1_end - s->first + 1) lim = (size_t)(p1_end - s->first + 1);
    const uint64_t top = POW10[N - 1];
    uint64_t wi[PB], wb[PB], v = wval(b, N);
    int nb = 0;
    for (size_t i = 0; i < lim; i++) {
        if (i) v = (v - (uint64_t)b[i - 1] * top) * 10 + b[i + (size_t)N - 1];
        int64_t k;
        if (c_prime) {
            if (b[i] == 0) continue;                                 /* fewer than N digits */
            if (c_wheel && !((PRIME_END >> b[i + (size_t)N - 1]) & 1)) continue;
            if ((k = cand_index(v)) < 0) continue;
        } else k = (int64_t)v;
        wi[nb] = (uint64_t)k >> 6;
        wb[nb] = 1ULL << ((uint64_t)k & 63);
        __builtin_prefetch(&seen[wi[nb]], 1, 0);
        if (++nb == PB) { mark_bits(wi, wb, nb); nb = 0; }
    }
    mark_bits(wi, wb, nb);
}

static inline uint64_t mulmod(uint64_t a, uint64_t b, uint64_t m) { return (uint64_t)((unsigned __int128)a * b % m); }

/*
 * is_prime - Miller-Rabin with the first 12 primes as bases, which is
 * exact far beyond 10^12.
 */
static int is_prime(uint64_t n)
{
    static const uint64_t P[12] = { 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) if (n % P[i] == 0) return n == P[i];
    if (n < 41 * 41) return 1;
    uint64_t d = n - 1;
    int r = 0;
    while (!(d & 1)) { d >>= 1; r++; }
    for (int i = 0; i < 12; i++) {
        uint64_t x = 1, a = P[i], e = d;
        while (e) { if (e & 1) x = mulmod(x, a, n); a = mulmod(a, a, n); e >>= 1; }
        if (x == 1 || x == n - 1) continue;
        int j = 1;
        for (; j < r; j++) { x = mulmod(x, x, n); if (x == n - 1) break; }
        if (j >= r) return 0;
    }
    return 1;
}

typedef struct { uint64_t *v; size_t n, cap; } u64vec;

static void vpush(u64vec *a, uint64_t x)
{
    if (a->n == a->cap) {
        a->cap = a->cap ? 2 * a->cap : 1024;
        if (!(a->v = realloc(a->v, a->cap * sizeof *a->v))) die("out of memory");
    }
    a->v[a->n++] = x;
}

/*
 * make_candidates - the candidates no window of phase 1 matched, ascending
 * (for --last-prime, the primes among the unmarked wheel values).
 */
static void make_candidates(void)
{
    u64vec all = { 0 };
    const uint64_t words = (seen_bits + 63) / 64;
    uint64_t unseen = 0;
    for (uint64_t x = 0; x < words; x++) unseen += (uint64_t)__builtin_popcountll(~seen[x]);
    if (unseen > (1ULL << 30)) {
        char b1[40], b2[40];
        die("%s values were not seen by position %s: phase 1 ended too early, raise -P",
            fmt_u64(unseen, b1, sizeof b1), fmt_u64(p1_end, b2, sizeof b2));
    }
    for (uint64_t x = 0; x < words; x++) {
        uint64_t m = ~seen[x];
        if (x == words - 1 && (seen_bits & 63)) m &= (1ULL << (seen_bits & 63)) - 1;
        while (m) {
            uint64_t k = x * 64 + (uint64_t)__builtin_ctzll(m);
            m &= m - 1;
            uint64_t v = c_wheel ? (w_q0 + k / 8) * 30 + R30[k % 8] : c_lo + k;
            if (v < c_lo || v >= c_hi || (c_prime && !is_prime(v))) continue;
            vpush(&all, v);
        }
    }
    S = all.v;
    S_n = all.n;
}

static inline uint64_t sf_key(uint64_t v) { return mix64(v + 0x9E3779B97F4A7C15ULL) >> sf_shift; }

/* index of v in S, or -1 */
static inline int64_t s_find(uint64_t v)
{
    uint64_t k = sf_key(v);
    if (!((S_filter[k >> 6] >> (k & 63)) & 1)) return -1;
    size_t lo = 0, hi = S_n;
    while (lo < hi) {
        size_t mid = (lo + hi) / 2;
        if (S[mid] < v) lo = mid + 1; else hi = mid;
    }
    return lo < S_n && S[lo] == v ? (int64_t)lo : -1;
}

static void f_push(slot_t *s, uint32_t idx, uint64_t pos)
{
    if (s->nf == s->fcap) {
        s->fcap = s->fcap ? 2 * s->fcap : 256;
        s->fidx = realloc(s->fidx, s->fcap * sizeof *s->fidx);
        s->fpos = realloc(s->fpos, s->fcap * sizeof *s->fpos);
        if (!s->fidx || !s->fpos) die("out of memory");
    }
    s->fidx[s->nf] = idx;
    s->fpos[s->nf++] = pos;
}

/*
 * p2_chunk - phase 2: the first occurrence in this chunk of each remaining
 * candidate, in position order (the window at the 3 is position 0).
 */
static void p2_chunk(slot_t *s, int w)
{
    const int N = g_n;
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    uint64_t *cs = chunk_seen[w];
    s->nf = 0;
    if (!c_prime && s->first == 1 && room + 1 >= (size_t)N) {
        int64_t k = s_find(3 * POW10[N - 1] + wval(b, N - 1));
        if (k >= 0) { cs[k >> 6] |= 1ULL << (k & 63); f_push(s, (uint32_t)k, 0); }
    }
    if (room >= (size_t)N) {
        size_t lim = s->npos;
        if (lim > room - (size_t)N + 1) lim = room - (size_t)N + 1;
        const uint64_t top = POW10[N - 1];
        uint64_t v = wval(b, N);
        for (size_t i = 0; i < lim; i++) {
            if (i) v = (v - (uint64_t)b[i - 1] * top) * 10 + b[i + (size_t)N - 1];
            if (c_prime && (b[i] == 0 || (c_wheel && !((PRIME_END >> b[i + (size_t)N - 1]) & 1)))) continue;
            int64_t k = s_find(v);
            if (k < 0 || ((cs[k >> 6] >> (k & 63)) & 1)) continue;
            cs[k >> 6] |= 1ULL << (k & 63);
            f_push(s, (uint32_t)k, s->first + i);
        }
    }
    for (size_t j = 0; j < s->nf; j++) cs[s->fidx[j] >> 6] = 0;
}

static void p2_merge(slot_t *s)
{
    for (size_t j = 0; j < s->nf; j++)
        if (S_first[s->fidx[j]] == UINT64_MAX) { S_first[s->fidx[j]] = s->fpos[j]; S_found++; }
}

static int p2_poll(void) { return S_found >= S_n; }

static void p2_status(char *buf, size_t n)
{
    char b1[40], b2[40];
    snprintf(buf, n, "%s of %s candidates left", fmt_u64(S_n - S_found, b1, sizeof b1), fmt_u64(S_n, b2, sizeof b2));
}

/*
 * run_last - --last-prime / --last-string N.
 */
static void run_last(void)
{
    const int N = g_n;
    char b1[40], b2[40], b3[40];
    c_prime = g_mode == M_LAST_PRIME;
    c_lo = c_prime ? POW10[N - 1] : 0;
    c_hi = POW10[N];
    c_wheel = c_prime && N >= 2;
    if (c_wheel) { w_q0 = c_lo / 30; seen_bits = (c_hi / 30 - w_q0 + 1) * 8; }
    else seen_bits = c_hi - c_lo;
    const uint64_t items = c_prime ? PRIMES_BELOW_POW10[N] - PRIMES_BELOW_POW10[N - 1] : c_hi;
    if (g_p1 != UINT64_MAX) p1_end = g_p1;
    else p1_end = (double)items > K0 ? (uint64_t)((double)c_hi * log((double)items / K0)) : 0;
    printf("pitable: the last %d-digit %s to appear (%s of them); phase 1 to position %s\n", N,
           c_prime ? "prime" : "string", fmt_u64(items, b1, sizeof b1), fmt_u64(p1_end, b2, sizeof b2));
    const uint64_t bytes = (seen_bits + 63) / 64 * 8;
    check_fits_in_ram(bytes, "the phase-1 bitmap");
    seen = alloc_huge(bytes, 0, "the phase-1 bitmap");
    if (p1_end) {
        process_fn = p1_chunk; merge_fn = NULL; poll_fn = NULL; status_fn = NULL; open_ended = 0;
        const uint64_t need = p1_end + (uint64_t)N - 1;
        uint64_t got = run_pass(1, g_limit < need ? g_limit : need, nthreads, "phase 1");
        if (g_stop) return;
        if (got < need)
            die("the digits end at position %s, before phase 1 does (%s); use a smaller -P",
                fmt_u64(got, b1, sizeof b1), fmt_u64(need, b2, sizeof b2));
    }
    double t0 = now_sec();
    make_candidates();
    munmap(seen, bytes);
    seen = NULL;
    printf("  %s candidate%s not seen by position %s (%.1fs)\n", fmt_u64(S_n, b1, sizeof b1), S_n == 1 ? "" : "s",
           fmt_u64(p1_end, b2, sizeof b2), now_sec() - t0);
    if (S_n == 0) die("every candidate appeared by position %s, so the last one is not known: use a smaller -P",
                      fmt_u64(p1_end, b1, sizeof b1));
    if (S_n > (1u << 28)) die("%zu candidates left: phase 1 ended too early, raise -P", S_n);
    int fb = 16;
    while (fb < 30 && (1ULL << fb) < 64 * (uint64_t)S_n) fb++;
    sf_shift = 64 - fb;
    S_filter = calloc((1ULL << fb) / 64, 8);
    S_first = malloc(S_n * sizeof *S_first);
    chunk_seen = malloc((size_t)nthreads * sizeof *chunk_seen);
    if (!S_filter || !S_first || !chunk_seen) die("out of memory");
    for (size_t i = 0; i < S_n; i++) {
        uint64_t k = sf_key(S[i]);
        S_filter[k >> 6] |= 1ULL << (k & 63);
        S_first[i] = UINT64_MAX;
    }
    for (int w = 0; w < nthreads; w++)
        if (!(chunk_seen[w] = calloc((S_n + 63) / 64, 8))) die("out of memory");
    S_found = 0;
    process_fn = p2_chunk; merge_fn = p2_merge; poll_fn = p2_poll; status_fn = p2_status; open_ended = 1;
    uint64_t done = run_pass(p1_end + 1, g_limit, nthreads, "phase 2");
    size_t last = SIZE_MAX;
    for (size_t i = 0; i < S_n; i++)
        if (S_first[i] != UINT64_MAX && (last == SIZE_MAX || S_first[i] > S_first[last])) last = i;
    if (S_found < S_n) {
        printf("  %s of the %s candidates have not appeared by position %s", fmt_u64(S_n - S_found, b1, sizeof b1),
               fmt_u64(S_n, b2, sizeof b2), fmt_u64(done, b3, sizeof b3));
        if (last != SIZE_MAX) printf("; the latest so far is %s at %s", fmt_u64(S[last], b1, sizeof b1),
                                     fmt_u64(S_first[last], b2, sizeof b2));
        printf("\n");
        if (S_n - S_found <= 20) {
            printf("  not yet seen:");
            for (size_t i = 0; i < S_n; i++) if (S_first[i] == UINT64_MAX) printf(" %0*" PRIu64, N, S[i]);
            printf("\n");
        }
    } else if (c_prime) {
        printf("  the last %d-digit prime to appear is %s, starting at digit %s after the point\n", N,
               fmt_u64(S[last], b1, sizeof b1), fmt_u64(S_first[last], b2, sizeof b2));
        term("A076106", N, S[last]);
        term("A076130", N, S_first[last]);
    } else {
        printf("  the last %d-digit string to appear is %0*" PRIu64 ", ending at digit %s after the point\n", N, N,
               S[last], fmt_u64(S_first[last] + (uint64_t)N - 1, b1, sizeof b1));
        term("A032510", N, S[last]);
        term("A036903", N, S_first[last] + (uint64_t)N - 1);
        term("A080597", N, S_first[last] + (uint64_t)N);
    }
    for (int w = 0; w < nthreads; w++) free(chunk_seen[w]);
    free(chunk_seen); free(S_filter); free(S_first); free(S);
}

/* ------------------------------------------------------------------ */
/* --nth K                                                             */
/* ------------------------------------------------------------------ */
static uint64_t *lpos, *lval;       /* term n: where its n-th appearance starts (the 3 is position 1), the string */
static uint64_t gmax;               /* the highest count settled so far */
static int cw;                      /* bytes per count */
static void *tab;                   /* the count of every K-digit string */
static volatile int nth_enough;

/* one thread, in order: add an appearance of v at position q */
static inline void count1(uint64_t v, uint64_t q)
{
    uint64_t c;
    if (cw == 8) c = ++((uint64_t *)tab)[v];
    else if (cw == 4) c = ++((uint32_t *)tab)[v];
    else {
        uint16_t *t = (uint16_t *)tab + v;
        if (*t == UINT16_MAX) die("a count passed 65535: use a smaller -n");
        c = ++*t;
    }
    if (c > gmax) {
        if (c <= g_levels) { lpos[c] = q; lval[c] = v; }
        gmax = c;
        if (c >= g_levels) nth_enough = 1;
    }
}

/*
 * nth1_chunk - the single-thread counter: every window of the chunk in
 * order (prefetching the counts a batch ahead when the table is large).
 */
static void nth1_chunk(slot_t *s, int w)
{
    (void)w;
    const int K = g_n;
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    if (s->first == 1 && room + 1 >= (size_t)K) count1(3 * POW10[K - 1] + wval(b, K - 1), 1);
    if (room < (size_t)K) return;
    size_t lim = s->npos;
    if (lim > room - (size_t)K + 1) lim = room - (size_t)K + 1;
    const uint64_t top = POW10[K - 1];
    uint64_t v = wval(b, K), qv[PB], qq[PB];
    int nb = 0;
    for (size_t i = 0; i < lim; i++) {
        if (i) v = (v - (uint64_t)b[i - 1] * top) * 10 + b[i + (size_t)K - 1];
        if (K < 7) { count1(v, s->first + i + 1); continue; }
        __builtin_prefetch((const char *)tab + v * (uint64_t)cw, 1, 0);
        qv[nb] = v;
        qq[nb] = s->first + i + 1;
        if (++nb == PB) { for (int j = 0; j < nb; j++) count1(qv[j], qq[j]); nb = 0; }
    }
    for (int j = 0; j < nb; j++) count1(qv[j], qq[j]);
}

static int nth1_poll(void) { return nth_enough; }

/* ---- K >= 7: batches ---- */
static uint64_t bch;                /* chunks per batch */
static uint64_t acap;               /* keys per chunk region */
static uint64_t capb;               /* keys per bucket in a region's fixed layout (0: always exact) */
static uint64_t *arena[2], *aoff[2], *aend[2], *aqb[2]; /* keys; bucket g of chunk j at [aoff, aend)[g*bch+j]; position of offset 0 [j] */
static int npool;
typedef struct { uint64_t tmax, *tpos, *tval; } nthw_t;
static nthw_t tw[MAXW];
static pthread_mutex_t bmtx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t bcv = PTHREAD_COND_INITIALIZER;
static uint64_t b_launched, b_done, b_nch, b_merged, b_next;
static int b_arena, b_quit, b_active, b_verbose;
static double b_t_launch, b_t_count, b_t_wait;  /* PITABLE_VERBOSE: when the batch went out; time counting; launcher's wait */

/*
 * nth_scatter - any worker: sort this chunk's windows into its region of
 * the batch's arena, in buckets by their first four digits, keeping the
 * order within each.  Key: the other K-4 digits << 32 | offset in chunk.
 * Each bucket first gets a fixed share of the region (its mean plus 8
 * standard deviations), which saves a counting pass; if one fills up, as
 * only non-random digits do, the chunk is laid out again exactly.
 */
static void nth_scatter(slot_t *s, int w)
{
    (void)w;
    const int K = g_n;
    const uint64_t k = s->seq / bch, j = s->seq % bch;
    pthread_mutex_lock(&bmtx);
    while (b_done + 1 < k) pthread_cond_wait(&bcv, &bmtx);         /* the arena's previous batch is counted */
    pthread_mutex_unlock(&bmtx);
    const int a = (int)(k & 1);
    uint64_t *key = arena[a] + j * acap, *off = aoff[a] + j, *end = aend[a] + j;
    const size_t i0 = (size_t)(s->first - s->base);
    const uint8_t *b = s->buf + i0;
    const size_t room = s->ndigits - i0;
    size_t lim = room >= (size_t)K ? room - (size_t)K + 1 : 0;
    if (lim > s->npos) lim = s->npos;
    const uint64_t sh = s->first == 1;           /* in the first chunk, offset 0 is the window at the 3 */
    const int has3 = sh && room + 1 >= (size_t)K;
    const int g3 = has3 ? 3000 + b[0] * 100 + b[1] * 10 + b[2] : 0;
    const uint64_t low3 = has3 ? wval(b + 3, K - 4) : 0, top = POW10[K - 5];
    aqb[a][j] = s->first + 1 - sh;
    uint32_t h[NG];
    memset(h, 0, sizeof h);
    if (capb) {
        size_t i = 0;
        if (has3) { h[g3] = 1; key[(uint64_t)g3 * capb] = low3 << 32; }
        uint64_t low = lim ? wval(b + 3, K - 4) : 0;
        for (; i < lim; i++) {
            low = (low - b[i + 3] * top) * 10 + b[i + (size_t)K - 1];
            const uint32_t g = b[i] * 1000 + b[i + 1] * 100 + b[i + 2] * 10 + b[i + 3];
            const uint32_t p = h[g]++;
            if (p >= capb) break;
            key[(uint64_t)g * capb + p] = low << 32 | (i + sh);
        }
        if (i == lim) {
            for (uint64_t g = 0; g < NG; g++) { off[g * bch] = g * capb; end[g * bch] = g * capb + h[g]; }
            return;
        }
        memset(h, 0, sizeof h);
    }
    if (has3) h[g3]++;
    for (size_t i = 0; i < lim; i++) h[b[i] * 1000 + b[i + 1] * 100 + b[i + 2] * 10 + b[i + 3]]++;
    uint64_t t = 0;
    for (uint64_t g = 0; g < NG; g++) { uint32_t c = h[g]; off[g * bch] = t; h[g] = (uint32_t)t; t += c; end[g * bch] = t; }
    if (has3) key[h[g3]++] = low3 << 32;
    if (lim) {
        uint64_t low = wval(b + 3, K - 4);
        for (size_t i = 0; i < lim; i++) {
            low = (low - b[i + 3] * top) * 10 + b[i + (size_t)K - 1];
            key[h[b[i] * 1000 + b[i + 1] * 100 + b[i + 2] * 10 + b[i + 3]]++] = low << 32 | (i + sh);
        }
    }
}

/*
 * nth_bucket_k - count bucket g of the batch: its keys from every chunk,
 * in order, through its slice of the table, noting every count that
 * passes the level settled before the batch.  A count of 65535 stops the
 * run before a 2-byte count can wrap: it always passes that level first.
 */
static inline __attribute__((always_inline)) void nth_bucket_k(uint64_t g, nthw_t *T, const uint64_t FD, const int wide)
{
    const int a = b_arena;
    const uint64_t nch = b_nch, gm = gmax, *o0 = aoff[a] + g * bch, *o1 = aend[a] + g * bch;
    uint64_t tot = 0;
    for (uint64_t j = 0; j < nch; j++) tot += o1[j] - o0[j];
    if (!tot) return;
    const uint64_t base = g * FD, sbytes = FD * (wide ? 4 : 2);
    char *sl = (char *)tab + base * (wide ? 4 : 2);
    if (tot * 128 >= sbytes)                                         /* worth streaming the slice in */
        for (uint64_t x = 0; x < sbytes; x += 64) __builtin_prefetch(sl + x, 1, 2);
    for (uint64_t j = 0; j < nch; j++) {
        const uint64_t *key = arena[a] + j * acap, qb = aqb[a][j];
        for (uint64_t x = o0[j]; x < o1[j]; x++) {
            const uint64_t e = key[x], r = e >> 32;
            const uint64_t c = wide ? ++((uint32_t *)sl)[r] : ++((uint16_t *)sl)[r];
            if (c > gm) {
                if (!wide && c == UINT16_MAX) die("a count reached 65535: use a smaller -n");
                const uint64_t q = qb + (e & 0xFFFFFFFFULL);
                if (c > T->tmax) T->tmax = c;
                if (c <= g_levels && q < T->tpos[c]) { T->tpos[c] = q; T->tval[c] = base + r; }
            }
        }
    }
}

static void nth_bucket(uint64_t g, nthw_t *T)
{
    switch (g_n) {
    case 7:  nth_bucket_k(g, T, 1000, 1); break;
    case 8:  nth_bucket_k(g, T, 10000, 1); break;
    case 9:  nth_bucket_k(g, T, 100000, 1); break;
    default: nth_bucket_k(g, T, 1000000, 0); break;
    }
}

/*
 * nth_batch_done - with the batch counted: each level past the old maximum
 * goes to the earliest record for it, over all threads.  Called with bmtx.
 */
static void nth_batch_done(void)
{
    uint64_t nm = gmax;
    for (int w = 0; w < npool; w++) if (tw[w].tmax > nm) nm = tw[w].tmax;
    for (uint64_t c = gmax + 1; c <= nm && c <= g_levels; c++) {
        uint64_t best = UINT64_MAX, val = 0;
        for (int w = 0; w < npool; w++) if (tw[w].tpos[c] < best) { best = tw[w].tpos[c]; val = tw[w].tval[c]; }
        lpos[c] = best;
        lval[c] = val;
        for (int w = 0; w < npool; w++) tw[w].tpos[c] = UINT64_MAX;
    }
    gmax = nm;
    if (gmax >= g_levels) nth_enough = 1;
}

/*
 * pool_main - count each launched batch, claiming buckets from a shared
 * counter; the last thread to finish settles the batch's levels.
 */
static void *pool_main(void *arg)
{
    nthw_t *T = &tw[(intptr_t)arg];
    uint64_t seen_b = 0;
    for (;;) {
        pthread_mutex_lock(&bmtx);
        while (b_launched == seen_b && !b_quit) pthread_cond_wait(&bcv, &bmtx);
        if (b_launched == seen_b) { pthread_mutex_unlock(&bmtx); break; }
        seen_b = b_launched;
        pthread_mutex_unlock(&bmtx);
        uint64_t g;
        while ((g = __atomic_fetch_add(&b_next, 1, __ATOMIC_RELAXED)) < NG) nth_bucket(g, T);
        pthread_mutex_lock(&bmtx);
        if (--b_active == 0) {
            nth_batch_done();
            b_t_count += now_sec() - b_t_launch;
            if (b_verbose)
                fprintf(stderr, "  batch %" PRIu64 ": %" PRIu64 " chunks counted in %.2fs; levels to %" PRIu64 "\n",
                        b_done, b_nch, now_sec() - b_t_launch, gmax);
            b_done++;
            pthread_cond_broadcast(&bcv);
        }
        pthread_mutex_unlock(&bmtx);
    }
    return NULL;
}

/* main thread: hand a batch of nch chunks to the pool once it is free */
static void nth_launch(uint64_t nch)
{
    pthread_mutex_lock(&bmtx);
    uint64_t k = b_launched;
    double t0 = now_sec();
    while (b_done < k) pthread_cond_wait(&bcv, &bmtx);
    b_t_wait += now_sec() - t0;
    b_t_launch = now_sec();
    b_arena = (int)(k & 1);
    b_nch = nch;
    __atomic_store_n(&b_next, 0, __ATOMIC_RELAXED);
    b_active = npool;
    b_launched = k + 1;
    pthread_cond_broadcast(&bcv);
    pthread_mutex_unlock(&bmtx);
}

static void nth_merge(slot_t *s) { (void)s; if (++b_merged % bch == 0) nth_launch(bch); }

static int nth_poll(void) { return nth_enough; }

static void nth_status(char *buf, size_t n)
{
    char b1[40], b2[40];
    uint64_t c = __atomic_load_n(&gmax, __ATOMIC_RELAXED);
    snprintf(buf, n, "terms %s of %s", fmt_u64(c < g_levels ? c : g_levels, b1, sizeof b1), fmt_u64(g_levels, b2, sizeof b2));
}

static const char *nth_id(int K)
{
    switch (K) {
    case 1: return "A096567"; case 2: return "A276992"; case 3: return "A276993"; case 4: return "A276686";
    case 5: return "A277171"; case 6: return "A291599"; case 10: return "A291600";
    }
    return NULL;
}

/*
 * run_nth - --nth K.
 */
static void run_nth(void)
{
    const int K = g_n;
    char b1[40], b2[40];
    const int blocked = K >= 7 && !g_simple;
    cw = K <= 4 ? 8 : K <= 9 ? 4 : 2;
    b_verbose = getenv("PITABLE_VERBOSE") != NULL;
    lpos = calloc(g_levels + 1, sizeof *lpos);
    lval = calloc(g_levels + 1, sizeof *lval);
    if (!lpos || !lval) die("out of memory");
    const uint64_t tbytes = POW10[K] * (uint64_t)cw;
    uint64_t total = tbytes;
    if (blocked) {
        bch = g_batch / g_chunk;
        if (bch < 1) bch = 1;
        if (bch > MAXCH) bch = MAXCH;
        const double mean = (double)(g_chunk + 1) / NG;               /* keys per bucket per chunk */
        capb = mean >= 64 && !getenv("PITABLE_EXACT") ? (uint64_t)(mean + 8 * sqrt(mean)) + 8 : 0;
        acap = capb ? NG * capb : g_chunk + 1;
        npool = g_pool ? g_pool : nthreads;
        total += 2 * bch * (acap + 2 * NG) * 8;
    }
    check_fits_in_ram(total, "the counts and batch buffers");
    tab = alloc_huge(tbytes, 0, "the counts");
    printf("pitable: the first %d-digit string to appear n times, n = 1..%s; %s of counts", K,
           fmt_u64(g_levels, b1, sizeof b1), fmt_bytes((double)tbytes, b2, sizeof b2));
    pthread_t pth[MAXW];
    if (blocked) {
        for (int i = 0; i < 2; i++) {
            arena[i] = alloc_huge(bch * acap * 8, 0, "the batch keys");
            aoff[i] = calloc(NG * bch, 8);
            aend[i] = calloc(NG * bch, 8);
            aqb[i] = calloc(bch, 8);
            if (!aoff[i] || !aend[i] || !aqb[i]) die("out of memory");
        }
        for (int w = 0; w < npool; w++) {
            tw[w].tpos = malloc((g_levels + 1) * sizeof *tw[w].tpos);
            tw[w].tval = calloc(g_levels + 1, sizeof *tw[w].tval);
            if (!tw[w].tpos || !tw[w].tval) die("out of memory");
            for (uint64_t c = 0; c <= g_levels; c++) tw[w].tpos[c] = UINT64_MAX;
            if (pthread_create(&pth[w], NULL, pool_main, (void *)(intptr_t)w)) die("pthread_create failed");
        }
        printf(", batches of %s windows (%s of keys); %d threads sorting, %d counting\n",
               fmt_u64(bch * g_chunk, b1, sizeof b1), fmt_bytes((double)(2 * bch * acap * 8), b2, sizeof b2),
               nthreads, npool);
        process_fn = nth_scatter; merge_fn = nth_merge; poll_fn = nth_poll; status_fn = nth_status;
        run_pass(1, g_limit, nthreads, "count");
        if (b_merged % bch) nth_launch(b_merged % bch);
        pthread_mutex_lock(&bmtx);
        while (b_done < b_launched) pthread_cond_wait(&bcv, &bmtx);
        b_quit = 1;
        pthread_cond_broadcast(&bcv);
        pthread_mutex_unlock(&bmtx);
        for (int w = 0; w < npool; w++) pthread_join(pth[w], NULL);
        printf("  %" PRIu64 " batches; counting them took %.1fs in all, and reading waited %.1fs for it\n",
               b_launched, b_t_count, b_t_wait);
    } else {
        printf("; one thread\n");
        process_fn = nth1_chunk; merge_fn = NULL; poll_fn = nth1_poll; status_fn = nth_status;
        run_pass(1, g_limit, 1, "count");
    }
    const uint64_t L = gmax < g_levels ? gmax : g_levels;
    const char *id = nth_id(K);
    FILE *bf = NULL;
    if (g_bfile && !(bf = fopen(g_bfile, "w"))) die("cannot open b-file '%s': %s", g_bfile, strerror(errno));
    printf("  %s terms%s\n", fmt_u64(L, b1, sizeof b1), id ? "" : " (no OEIS sequence for this K)");
    for (uint64_t n = 1; n <= L; n++) {
        if (bf) fprintf(bf, "%" PRIu64 " %" PRIu64 "\n", n, lval[n]);
        if (out_fp && id) fprintf(out_fp, "TERM %s %" PRIu64 " %" PRIu64 "\n", id, n, lval[n]);
        if (n <= 20 || n == L)
            printf("    a(%" PRIu64 ") = %0*" PRIu64 "   (appearance %" PRIu64 " starts at digit %s of 3.14159...)\n",
                   n, K, lval[n], n, fmt_u64(lpos[n], b1, sizeof b1));
        else if (n == 21) printf("    ...\n");
    }
    if (bf) { fclose(bf); printf("  b-file: %s\n", g_bfile); }
    if (out_fp) fflush(out_fp);
}

/* ------------------------------------------------------------------ */
int main(int argc, char **argv)
{
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    nthreads = ncpu >= 16 ? 16 : (int)(ncpu > 0 ? ncpu : 1);
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        int more = i + 1 < argc;
        if (!strcmp(a, "-p") && more) g_src = argv[++i];
        else if (!strcmp(a, "--last-prime") && more) { g_mode = M_LAST_PRIME; g_n = atoi(argv[++i]); }
        else if (!strcmp(a, "--last-string") && more) { g_mode = M_LAST_STRING; g_n = atoi(argv[++i]); }
        else if (!strcmp(a, "--nth") && more) { g_mode = M_NTH; g_n = atoi(argv[++i]); }
        else if (!strcmp(a, "-n") && more) { if (parse_count(argv[++i], &g_limit)) die("bad -n"); }
        else if (!strcmp(a, "-P") && more) { if (parse_count(argv[++i], &g_p1)) die("bad -P"); }
        else if (!strcmp(a, "-t") && more) { nthreads = atoi(argv[++i]); if (nthreads < 1 || nthreads > MAXW) die("-t must be 1..%d", MAXW); }
        else if (!strcmp(a, "-c") && more) { if (parse_mem_size(argv[++i], &g_chunk) || g_chunk < 4096) die("bad -c"); }
        else if (!strcmp(a, "--levels") && more) { if (parse_count(argv[++i], &g_levels) || !g_levels || g_levels > (1ULL << 32)) die("bad --levels"); }
        else if (!strcmp(a, "--batch") && more) { if (parse_count(argv[++i], &g_batch) || !g_batch) die("bad --batch"); }
        else if (!strcmp(a, "--simple")) g_simple = 1;
        else if (!strcmp(a, "--pool") && more) { g_pool = atoi(argv[++i]); if (g_pool < 1 || g_pool > MAXW) die("--pool must be 1..%d", MAXW); }
        else if (!strcmp(a, "-b") && more) g_bfile = argv[++i];
        else if (!strcmp(a, "-o") && more) g_out = argv[++i];
        else if (!strcmp(a, "-I") && more) g_status_secs = atof(argv[++i]);
        else if (!strcmp(a, "-V")) { print_version("pitable"); return 0; }
        else usage(argv[0]);
    }
    if (!g_src || g_mode == M_NONE) usage(argv[0]);
    if (g_mode == M_NTH ? g_n < 1 || g_n > 10 : g_n < 1 || g_n > 12) die("length out of range (--nth 1..10, --last-* 1..12)");
    if (g_chunk > (1ULL << 31)) die("-c must be at most 2G");
    if (!g_batch) {
        uint64_t phys = phys_mem_bytes();
        g_batch = phys ? phys / 128 : 1ULL << 30;
        if (g_batch > 4000000000ULL) g_batch = 4000000000ULL;
    }
    printf("pitable v%s\n", PI_TOOLS_VERSION);
    if (g_out && !(out_fp = fopen(g_out, "w"))) die("cannot open '%s': %s", g_out, strerror(errno));
    install_signals();
    const int ring_workers = g_mode == M_NTH && (g_n < 7 || g_simple) ? 1 : nthreads;
    nslots = 2 * ring_workers + 2;
    slots = calloc((size_t)nslots, sizeof *slots);
    if (!slots) die("out of memory");
    for (int i = 0; i < nslots; i++)
        if (!(slots[i].buf = malloc((size_t)g_chunk + WIN + YCD_DIGITS_PER_WORD + 64))) die("out of memory for chunks");
    double t0 = now_sec();
    if (g_mode == M_NTH) run_nth(); else run_last();
    char d1[32];
    printf("%s in %s\n", g_stop ? "Interrupted" : "Done", fmt_duration(now_sec() - t0, d1, sizeof d1));
    if (out_fp) fclose(out_fp);
    return 0;
}
