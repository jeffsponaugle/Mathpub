/*
 * gwprp.c - Fermat PRP tests of pentanacci numbers P(n) with gwnum
 *           (OEIS A248757; companion to a248757.c, x86-64 only).
 *
 * For each candidate n (normally the survivor list written by
 * `a248757 -S`), build P(n) exactly with GMP (Fiduccia's method, see
 * a248757.c) and run a base-3 Fermat test 3^(N-1) == 1 (mod N) with
 * George Woltman's gwnum library (Prime95 30.19), which for a general odd
 * modulus uses Montgomery-McLaughlin-Gallot-Woltman reduction: a pair of
 * cyclic/negacyclic floating-point FFTs, several times faster than GMP's
 * mpz_powm at 10^5..10^6 digits.
 *
 *   - left-to-right binary powering; a set exponent bit costs nothing
 *     extra (GWMUL_MULBYCONST folds the *3 into the squaring);
 *   - roundoff checking on every squaring (gwerror_checking) and the first
 *     ~log2(bits)+12 squarings done "carefully" (gwset_carefully_count);
 *     if the max roundoff error ever exceeds 0.45, or gwnum flags an
 *     error, the test is restarted on the next larger FFT length;
 *   - the final value is converted back, reduced mod N with GMP, and its
 *     low 64 bits (RES64) are logged, so any test can be double-checked
 *     (same n -> same RES64, also against the GMP code in a248757.c);
 *   - a probable prime is re-tested with base 5 on a larger FFT before it
 *     is reported as a HIT.
 *
 * One single-threaded test per worker thread (by far the best throughput:
 * gwnum's threaded FFTs scale poorly at these sizes). With -a the workers
 * are pinned one per physical core (SMT siblings last).
 *
 * USAGE
 *   gwprp -f survivors [-s N1] [-e N2] [-t threads] [-a] [-c ckpt] [-l log]
 *   gwprp -n n [-b base] [-x larger]      one test, verbose (bench/check)
 *
 *   stdout: "HIT: n" lines, in increasing n (only after every smaller
 *           candidate has finished);
 *   -l log: one line per finished test, in completion order:
 *           n result RES64 seconds fftlen maxerr
 *   -c ckpt: "frontier F" (every candidate < F is done) + "hit n" lines;
 *           restarting with the same -c skips what is done.
 *
 * Build (on the x86 box, gwnum built with `make -f make64` in its dir):
 *   make gwprp GWDIR=~/src/p95dl/src/gwnum
 */
#define _GNU_SOURCE
#include <errno.h>
#include <inttypes.h>
#include <math.h>
#include <pthread.h>
#include <sched.h>
#include <stdatomic.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

#include <gmp.h>
#include "gwnum.h"

static double now_sec(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void die(const char *msg)
{
    fprintf(stderr, "gwprp: %s\n", msg);
    exit(1);
}

/* N <- P(n), P = A001591, via P(n) = [x^4] (x^n mod x^5-x^4-x^3-x^2-x-1).
 * (Same code as a248757.c.) */
static void pent_mpz(mpz_t N, uint64_t n)
{
    mpz_t r[5], d[9], t;
    for (int i = 0; i < 5; i++)
        mpz_init(r[i]);
    for (int i = 0; i < 9; i++)
        mpz_init(d[i]);
    mpz_init(t);
    mpz_set_ui(r[0], 1);
    if (n) {
        mpz_set_ui(r[0], 0);
        mpz_set_ui(r[1], 1);
        for (int b = 62 - __builtin_clzll(n); b >= 0; b--) {
            for (int k = 0; k < 9; k++)
                mpz_set_ui(d[k], 0);
            for (int i = 0; i < 5; i++) {
                mpz_mul(t, r[i], r[i]);
                mpz_add(d[2 * i], d[2 * i], t);
                for (int j = i + 1; j < 5; j++) {
                    mpz_mul(t, r[i], r[j]);
                    mpz_addmul_ui(d[i + j], t, 2);
                }
            }
            for (int k = 8; k >= 5; k--)
                for (int i = 1; i <= 5; i++)
                    mpz_add(d[k - i], d[k - i], d[k]);
            for (int i = 0; i < 5; i++)
                mpz_swap(r[i], d[i]);
            if ((n >> b) & 1) {
                mpz_swap(t, r[4]);
                mpz_swap(r[4], r[3]);
                mpz_swap(r[3], r[2]);
                mpz_swap(r[2], r[1]);
                mpz_swap(r[1], r[0]);
                mpz_set_ui(r[0], 0);
                for (int i = 0; i < 5; i++)
                    mpz_add(r[i], r[i], t);
            }
        }
    }
    mpz_set(N, r[4]);
    for (int i = 0; i < 5; i++)
        mpz_clear(r[i]);
    for (int i = 0; i < 9; i++)
        mpz_clear(d[i]);
    mpz_clear(t);
}

/* ------------------------------------------------------------------ */

typedef struct {
    int prp;            /* 1 probable prime, 0 composite, -1 failed */
    uint64_t res64;     /* low 64 bits of base^(N-1) mod N */
    double secs;
    double maxerr;
    unsigned long fftlen;
    int retries;        /* restarts on a larger FFT */
    char fftdesc[256];
} result_t;

/* live progress of one worker, for the status line */
typedef struct {
    _Atomic uint64_t n;
    _Atomic uint64_t bit;   /* squarings done */
    _Atomic uint64_t bits;  /* squarings total */
} progress_t;

static pthread_mutex_t setup_lock = PTHREAD_MUTEX_INITIALIZER;

/* One Fermat test of N in base `base` on the `larger`-th larger FFT.
 * Returns 0 on success (R filled), -1 on a gwnum error/roundoff problem. */
static int fermat_once(const mpz_t N, int base, int larger, result_t *R,
                       progress_t *P)
{
    gwhandle gw;
    gwinit(&gw);
    gwset_num_threads(&gw, 1);
    gwset_larger_fftlen_count(&gw, larger);
    gwset_maxmulbyconst(&gw, base);
    pthread_mutex_lock(&setup_lock);
    int err = gwsetup_general_mod_64(&gw, (const uint64_t *)mpz_limbs_read(N),
                                     mpz_size(N));
    pthread_mutex_unlock(&setup_lock);
    if (err) {
        char buf[200];
        gwerror_text(&gw, err, buf, sizeof buf);
        fprintf(stderr, "gwprp: gwsetup failed: %s\n", buf);
        gwdone(&gw);
        return -1;
    }
    gwfft_description(&gw, R->fftdesc);
    R->fftlen = gwfftlen(&gw);
    gwerror_checking(&gw, 1);
    gwset_carefully_count(&gw, -1);
    gwsetmulbyconst(&gw, base);

    mpz_t e;
    mpz_init(e);
    mpz_sub_ui(e, N, 1);
    long top = (long)mpz_sizeinbase(e, 2) - 1;
    if (P) {
        atomic_store(&P->bits, (uint64_t)top);
        atomic_store(&P->bit, 0);
    }
    gwnum x = gwalloc(&gw);
    if (!x)
        die("gwalloc failed");
    dbltogw(&gw, (double)base, x);
    gw_clear_maxerr(&gw);
    double maxerr = 0;
    int bad = 0;
    for (long i = top - 1; i >= 0; i--) {
        int opt = mpz_tstbit(e, i) ? GWMUL_MULBYCONST : 0;
        if (i > 0)
            opt |= GWMUL_STARTNEXTFFT;
        gwsquare2(&gw, x, x, opt);
        if ((i & 255) == 0 || i < 64) {
            double m = gw_get_maxerr(&gw);
            if (m > maxerr)
                maxerr = m;
            if (gw_test_for_error(&gw) || maxerr > 0.45) {
                bad = 1;
                break;
            }
            if (P)
                atomic_store(&P->bit, (uint64_t)(top - i));
        }
    }
    R->maxerr = maxerr;
    if (!bad) {
        giant g = allocgiant((int)(((unsigned long)gw.bit_length >> 5) + 64));
        if (!g)
            die("allocgiant failed");
        if (gwtogiant(&gw, x, g)) {
            bad = 1;
        } else {
            mpz_t r;
            mpz_init(r);
            int words = g->sign < 0 ? -g->sign : g->sign;
            mpz_import(r, (size_t)words, -1, sizeof(uint32_t), 0, 0, g->n);
            if (g->sign < 0)
                mpz_neg(r, r);
            mpz_mod(r, r, N);
            R->prp = mpz_cmp_ui(r, 1) == 0;
            R->res64 = mpz_size(r) ? (uint64_t)mpz_getlimbn(r, 0) : 0;
            mpz_clear(r);
        }
        free(g);
    }
    gwfree(&gw, x);
    gwdone(&gw);
    mpz_clear(e);
    return bad ? -1 : 0;
}

/* Fermat test with automatic FFT-size escalation on roundoff trouble. */
static void fermat(const mpz_t N, int base, int larger, result_t *R,
                   progress_t *P)
{
    double t0 = now_sec();
    memset(R, 0, sizeof *R);
    R->prp = -1;
    for (int k = 0; k < 4; k++) {
        if (fermat_once(N, base, larger + k, R, P) == 0) {
            R->retries = k;
            break;
        }
        fprintf(stderr, "gwprp: roundoff/error (maxerr %.4f) on %s,"
                        " retrying on a larger FFT\n", R->maxerr, R->fftdesc);
        R->prp = -1;
    }
    R->secs = now_sec() - t0;
}

/* ------------------------------------------------------------------ */
/* Batch driver.                                                        */

typedef struct {
    uint64_t *n;
    size_t count;
    _Atomic size_t next;
    _Atomic int *state;      /* 0 pending, 1 running, 2 done */
    result_t *res;
    int *confirm;            /* for PRPs: 1 if the base-5 recheck agreed */
    progress_t *prog;        /* per worker */
    int nthreads;
    int *cpus;               /* pin list (NULL = no pinning) */
    int ncpus;
    FILE *log;
    pthread_mutex_t loglock;
} batch_t;

typedef struct {
    batch_t *B;
    int id;
} wargs_t;

static void *worker(void *arg)
{
    wargs_t *W = arg;
    batch_t *B = W->B;
    if (B->cpus) {
        cpu_set_t set;
        CPU_ZERO(&set);
        CPU_SET(B->cpus[W->id % B->ncpus], &set);
        pthread_setaffinity_np(pthread_self(), sizeof set, &set);
    }
    progress_t *P = &B->prog[W->id];
    mpz_t N;
    mpz_init(N);
    for (;;) {
        size_t i = atomic_fetch_add(&B->next, 1);
        if (i >= B->count)
            break;
        atomic_store(&B->state[i], 1);
        atomic_store(&P->n, B->n[i]);
        pent_mpz(N, B->n[i]);
        fermat(N, 3, 0, &B->res[i], P);
        if (B->res[i].prp == 1) {
            result_t R5;
            fermat(N, 5, 1, &R5, P);
            B->confirm[i] = R5.prp == 1;
        }
        pthread_mutex_lock(&B->loglock);
        if (B->log) {
            const result_t *R = &B->res[i];
            fprintf(B->log, "%" PRIu64 " %s %016" PRIx64 " %.1f %lu %.4f%s\n",
                    B->n[i],
                    R->prp == 1 ? (B->confirm[i] ? "PRP" : "PRP-UNCONFIRMED")
                    : R->prp == 0 ? "composite" : "ERROR",
                    R->res64, R->secs, R->fftlen, R->maxerr,
                    R->retries ? " retried" : "");
            fflush(B->log);
        }
        pthread_mutex_unlock(&B->loglock);
        atomic_store(&B->state[i], 2);
        atomic_store(&P->n, 0);
    }
    mpz_clear(N);
    return NULL;
}

/* One logical CPU per physical core (ordered by CPU number), then the
 * remaining SMT siblings. */
static int *cpu_list(int *count)
{
    long ncpu = sysconf(_SC_NPROCESSORS_ONLN);
    int *list = malloc(ncpu * sizeof *list), c = 0;
    char *seen = calloc(ncpu * 4 + 4096, 1);
    int *second = malloc(ncpu * sizeof *second), s = 0;
    for (long cpu = 0; cpu < ncpu; cpu++) {
        char path[256];
        int core = -1, pkg = -1;
        FILE *f;
        snprintf(path, sizeof path,
                 "/sys/devices/system/cpu/cpu%ld/topology/core_id", cpu);
        if ((f = fopen(path, "r"))) {
            if (fscanf(f, "%d", &core) != 1)
                core = -1;
            fclose(f);
        }
        snprintf(path, sizeof path,
                 "/sys/devices/system/cpu/cpu%ld/topology/physical_package_id",
                 cpu);
        if ((f = fopen(path, "r"))) {
            if (fscanf(f, "%d", &pkg) != 1)
                pkg = -1;
            fclose(f);
        }
        long key = (core < 0 || pkg < 0) ? -1 : (long)pkg * 1024 + core;
        if (key >= 0 && key < ncpu * 4 + 4096 && !seen[key]) {
            seen[key] = 1;
            list[c++] = (int)cpu;
        } else {
            second[s++] = (int)cpu;
        }
    }
    for (int i = 0; i < s; i++)
        list[c++] = second[i];
    free(seen);
    free(second);
    *count = c;
    return list;
}

static uint64_t *read_list(const char *path, uint64_t lo, uint64_t hi,
                           size_t *count)
{
    FILE *f = fopen(path, "r");
    if (!f) {
        perror(path);
        exit(1);
    }
    size_t cap = 1024, c = 0;
    uint64_t *v = malloc(cap * sizeof *v);
    char line[256];
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        uint64_t n = strtoull(line, NULL, 10);
        if (n < lo || n >= hi)
            continue;
        if (c && n <= v[c - 1])
            die("candidate list is not strictly increasing");
        if (c == cap)
            v = realloc(v, (cap *= 2) * sizeof *v);
        v[c++] = n;
    }
    fclose(f);
    *count = c;
    return v;
}

static uint64_t ckpt_load(const char *path, uint64_t *hits, int *nhits)
{
    FILE *f = fopen(path, "r");
    *nhits = 0;
    if (!f)
        return 0;
    char line[256];
    uint64_t fr = 0, v;
    while (fgets(line, sizeof line, f)) {
        if (sscanf(line, "frontier %" SCNu64, &v) == 1)
            fr = v;
        else if (sscanf(line, "hit %" SCNu64, &v) == 1 && *nhits < 256)
            hits[(*nhits)++] = v;
    }
    fclose(f);
    return fr;
}

static void ckpt_save(const char *path, uint64_t frontier,
                      const uint64_t *hits, int nhits)
{
    char tmp[4096];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *f = fopen(tmp, "w");
    if (!f) {
        perror(tmp);
        return;
    }
    fprintf(f, "frontier %" PRIu64 "\n", frontier);
    for (int i = 0; i < nhits; i++)
        fprintf(f, "hit %" PRIu64 "\n", hits[i]);
    if (fflush(f) || fsync(fileno(f)) || fclose(f)) {
        perror(tmp);
        return;
    }
    if (rename(tmp, path))
        perror(path);
}

static void usage(void)
{
    fprintf(stderr,
            "usage: gwprp -f survivors [-s N1] [-e N2] [-t threads] [-a]"
            " [-c ckpt] [-l log]\n"
            "       gwprp -n n [-b base] [-x larger_fft_count]\n");
    exit(2);
}

static uint64_t parse_u64(const char *s)
{
    if (strpbrk(s, "eE."))
        return (uint64_t)(strtold(s, NULL) + 0.5L);
    return strtoull(s, NULL, 10);
}

int main(int argc, char **argv)
{
    const char *file = NULL, *ckpt = NULL, *logpath = NULL;
    uint64_t N1 = 0, N2 = UINT64_MAX, one = 0;
    int threads = (int)sysconf(_SC_NPROCESSORS_ONLN), pin = 0, base = 3,
        larger = 0, opt;
    while ((opt = getopt(argc, argv, "f:s:e:t:ac:l:n:b:x:")) != -1) {
        switch (opt) {
        case 'f': file = optarg; break;
        case 's': N1 = parse_u64(optarg); break;
        case 'e': N2 = parse_u64(optarg); break;
        case 't': threads = atoi(optarg); break;
        case 'a': pin = 1; break;
        case 'c': ckpt = optarg; break;
        case 'l': logpath = optarg; break;
        case 'n': one = parse_u64(optarg); break;
        case 'b': base = atoi(optarg); break;
        case 'x': larger = atoi(optarg); break;
        default: usage();
        }
    }
    if (one) {
        mpz_t N;
        mpz_init(N);
        double t0 = now_sec();
        pent_mpz(N, one);
        double tg = now_sec() - t0;
        result_t R;
        fermat(N, base, larger, &R, NULL);
        printf("P(%" PRIu64 "): %zu bits, base %d: %s RES64=%016" PRIx64
               " %.2fs (build %.2fs) maxerr %.4f retries %d\n  %s\n",
               one, mpz_sizeinbase(N, 2), base,
               R.prp == 1 ? "PRP" : R.prp == 0 ? "composite" : "ERROR",
               R.res64, R.secs, tg, R.maxerr, R.retries, R.fftdesc);
        mpz_clear(N);
        return R.prp < 0;
    }
    if (!file)
        usage();
    if (threads < 1)
        threads = 1;

    size_t count;
    uint64_t *cand = read_list(file, N1, N2, &count);
    uint64_t hits[256];
    int nhits = 0;
    uint64_t fr = ckpt ? ckpt_load(ckpt, hits, &nhits) : 0;
    size_t skip = 0;
    while (skip < count && cand[skip] < fr)
        skip++;
    if (skip)
        fprintf(stderr, "resuming: %zu candidates below %" PRIu64 " done\n",
                skip, fr);
    for (int i = 0; i < nhits; i++)
        fprintf(stderr, "previous hit: %" PRIu64 "\n", hits[i]);

    batch_t B;
    memset(&B, 0, sizeof B);
    B.n = cand + skip;
    B.count = count - skip;
    B.state = calloc(B.count + 1, sizeof *B.state);
    B.res = calloc(B.count + 1, sizeof *B.res);
    B.confirm = calloc(B.count + 1, sizeof *B.confirm);
    B.prog = calloc(threads, sizeof *B.prog);
    B.nthreads = threads;
    pthread_mutex_init(&B.loglock, NULL);
    if (pin)
        B.cpus = cpu_list(&B.ncpus);
    if (logpath && !(B.log = fopen(logpath, "a"))) {
        perror(logpath);
        exit(1);
    }
    fprintf(stderr, "gwprp: %zu candidates in [%" PRIu64 ", %" PRIu64
                    "], %d threads%s\n",
            B.count, B.count ? B.n[0] : 0, B.count ? B.n[B.count - 1] : 0,
            threads, pin ? ", pinned one per core" : "");

    pthread_t *tid = malloc(threads * sizeof *tid);
    wargs_t *wa = malloc(threads * sizeof *wa);
    for (int i = 0; i < threads; i++) {
        wa[i].B = &B;
        wa[i].id = i;
        pthread_create(&tid[i], NULL, worker, &wa[i]);
    }

    size_t front = 0;
    double t0 = now_sec(), tlast = 0, tsave = t0, cpu = 0;
    int tty = isatty(2);
    while (front < B.count) {
        while (front < B.count && atomic_load(&B.state[front]) == 2) {
            const result_t *R = &B.res[front];
            cpu += R->secs;
            if (R->prp == 1) {
                printf("HIT: %" PRIu64 "%s\n", B.n[front],
                       B.confirm[front] ? "" : " (base-5 recheck FAILED)");
                fflush(stdout);
                if (nhits < 256)
                    hits[nhits++] = B.n[front];
            } else if (R->prp < 0) {
                printf("ERROR: %" PRIu64 " (test failed, rerun it)\n",
                       B.n[front]);
                fflush(stdout);
            }
            front++;
        }
        if (front >= B.count)
            break;
        usleep(250000);
        double t = now_sec();
        if (ckpt && t - tsave >= 60) {
            ckpt_save(ckpt, B.n[front], hits, nhits);
            tsave = t;
        }
        if (t - tlast >= (tty ? 1.0 : 600.0)) {
            tlast = t;
            /* the lead (lowest n in progress) and its completion */
            uint64_t ln = 0, lb = 0, lt = 1;
            int running = 0;
            for (int w = 0; w < threads; w++) {
                uint64_t n = atomic_load(&B.prog[w].n);
                if (!n)
                    continue;
                running++;
                if (!ln || n < ln) {
                    ln = n;
                    lb = atomic_load(&B.prog[w].bit);
                    lt = atomic_load(&B.prog[w].bits);
                }
            }
            fprintf(stderr,
                    "%s[%.0fs] frontier n=%" PRIu64 ", %zu/%zu done, %d running"
                    " (lead n=%" PRIu64 " %.0f%%), %d hits, %.0f cpu-s%s",
                    tty ? "\r" : "", t - t0, B.n[front], front, B.count,
                    running, ln, lt ? 100.0 * lb / lt : 0.0, nhits, cpu,
                    tty ? "   " : "\n");
        }
    }
    for (int i = 0; i < threads; i++)
        pthread_join(tid[i], NULL);
    if (ckpt)
        ckpt_save(ckpt, B.count ? B.n[B.count - 1] + 1 : fr, hits, nhits);
    fprintf(stderr, "%sgwprp: %zu tests, %d hits total, %.0fs wall, %.0f cpu-s\n",
            tty ? "\r" : "", B.count, nhits, now_sec() - t0, cpu);
    if (B.log)
        fclose(B.log);
    return 0;
}
