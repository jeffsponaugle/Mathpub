/*
 * A398436: a(n) = smallest composite c > a(n-1) such that (a(1)*...*a(n-1)) + c is prime.
 * (a(1)=4 since the empty product is 1 and 1+4=5.)
 *
 * Key fact: P + c prime forces gcd(c, P) = 1, so every prime factor of c is "unused"
 * (divides no earlier term).  If q0 is the smallest unused prime, any candidate with
 * Omega(c) >= 3 is >= q0^3, so a(n) < q0^3 PROVES a(n) is a semiprime.  We log
 * log_{q0}(a(n)) for every term; it must stay below 3.
 *
 * Per step:
 *   1. Take a block [lo, lo+W) of c values above the previous term.
 *   2. Segmented factor sieve of c (primes <= sqrt(hi)) -> Omega(c) and "has a used prime
 *      factor".  Candidates = composite c with no used prime factor.
 *   3. Sieve P + c by all primes p <= B using P mod p (maintained incrementally).
 *   4. Fermat base-3 test of P + c over surviving candidates in increasing order, in
 *      parallel; a pass is confirmed with BPSW (mpz_probab_prime_p, reps=25).
 *
 * Distributed mode (optional): a coordinator can farm PRP tests out to ONE remote worker,
 * which only holds P and answers "is P+c prime?".  Either
 *    coordinator -remote "<cmd that runs a worker on stdio>" -rt <slots>
 * or (worker may come and go, e.g. a laptop that sleeps)
 *    coordinator -listen <port>            (binds 127.0.0.1 only; reach it via ssh)
 *    worker      -worker -via "ssh host nc 127.0.0.1 <port>"
 * If the worker vanishes or stalls, in-flight tests are redone locally.
 *
 * Build: cc -O3 -I/opt/homebrew/include a398436.c -L/opt/homebrew/lib -lgmp -lpthread -lm -o a398436
 * Usage: ./a398436 [-n maxterms] [-B sievebound] [-t threads] [-r resume_bfile] [-o out_prefix]
 *                  [-remote cmd -rt slots | -listen port] [-rminbits bits]
 *        ./a398436 -worker [-t threads] [-via cmd]
 */
#include <gmp.h>
#include <pthread.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <stdarg.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdatomic.h>
#include <unistd.h>
#include <signal.h>
#include <errno.h>
#include <sys/time.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <netinet/in.h>
#include <netinet/tcp.h>
#include <arpa/inet.h>

typedef uint64_t u64; typedef uint32_t u32; typedef uint8_t u8;

static int NT = 0;
static u64 BMAX = 1ULL << 31;
static u32 *primes; static size_t nprimes;
static u32 *pmod;                 /* P mod primes[i] */
static mpz_t P;
static u64 last = 0;
static int nterms = 0;
static u64 *terms; static size_t termcap;
static FILE *fb = NULL, *flog = NULL;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void stamp(FILE *f) { time_t t = time(NULL); char b[32]; strftime(b, sizeof b, "%m-%d %H:%M:%S", localtime(&t)); fprintf(f, "[%s] ", b); }

/* ---------- used-prime hash set ---------- */
static u64 *hs; static size_t hcap, hcount;
static inline u64 hmix(u64 x) { x ^= x >> 33; x *= 0xff51afd7ed558ccdULL; x ^= x >> 33; x *= 0xc4ceb9fe1a85ec53ULL; x ^= x >> 33; return x; }
static int hs_has(u64 p) { size_t m = hcap - 1, i = hmix(p) & m; while (hs[i]) { if (hs[i] == p) return 1; i = (i + 1) & m; } return 0; }
static void hs_add(u64 p);
static void hs_grow(void) { size_t oc = hcap; u64 *o = hs; hcap = oc ? oc * 2 : 4096; hs = calloc(hcap, 8); hcount = 0; for (size_t i = 0; i < oc; i++) if (o[i]) hs_add(o[i]); free(o); }
static void hs_add(u64 p) { if ((hcount + 1) * 2 > hcap) hs_grow(); size_t m = hcap - 1, i = hmix(p) & m; while (hs[i]) { if (hs[i] == p) return; i = (i + 1) & m; } hs[i] = p; hcount++; }

/* ---------- parallel-for helper ---------- */
typedef void (*pfn)(int tid, void *arg);
typedef struct { pfn f; int tid; void *arg; } targ;
static void *trun(void *a) { targ *t = a; t->f(t->tid, t->arg); return NULL; }
static void pfor(pfn f, void *arg) {
    pthread_t th[256]; targ ta[256];
    for (int i = 0; i < NT; i++) { ta[i] = (targ){f, i, arg}; pthread_create(&th[i], NULL, trun, &ta[i]); }
    for (int i = 0; i < NT; i++) pthread_join(th[i], NULL);
}

/* ---------- prime generation (segmented sieve) ---------- */
static void gen_primes(u64 B) {
    u64 sq = (u64)sqrt((double)B) + 2;
    u8 *s = calloc(sq + 1, 1); u32 *bp = malloc(sizeof(u32) * (sq + 1)); size_t nbp = 0;
    for (u64 i = 2; i <= sq; i++) if (!s[i]) { bp[nbp++] = (u32)i; for (u64 j = i * i; j <= sq; j += i) s[j] = 1; }
    free(s);
    size_t cap = (size_t)(1.26 * B / log((double)B)) + 1000;
    primes = malloc(sizeof(u32) * cap); nprimes = 0;
    const u64 SEG = 1 << 20; u8 *seg = malloc(SEG);
    for (u64 lo = 2; lo <= B; lo += SEG) {
        u64 hi = lo + SEG; if (hi > B + 1) hi = B + 1;
        memset(seg, 0, hi - lo);
        for (size_t k = 0; k < nbp; k++) {
            u64 p = bp[k]; if (p * p >= hi) break;
            u64 st = ((lo + p - 1) / p) * p; if (st < p * p) st = p * p;
            for (u64 j = st; j < hi; j += p) seg[j - lo] = 1;
        }
        for (u64 j = lo; j < hi; j++) if (!seg[j - lo]) primes[nprimes++] = (u32)j;
    }
    free(seg); free(bp);
}

/* ---------- P mod p maintenance ---------- */
static u64 pm_mult;
static void pmod_worker(int tid, void *arg) {
    (void)arg;
    size_t a = nprimes * tid / NT, b = nprimes * (tid + 1) / NT;
    u64 m = pm_mult;
    for (size_t i = a; i < b; i++) { u64 p = primes[i]; pmod[i] = (u32)(((u64)pmod[i] * (m % p)) % p); }
}

/* ---------- factor by trial division (terms are small) ---------- */
static int factor_u64(u64 n, u64 *f) {
    int k = 0;
    for (size_t i = 0; i < nprimes; i++) {
        u64 p = primes[i]; if (p * p > n) break;
        while (n % p == 0) { f[k++] = p; n /= p; }
    }
    if (n > 1) f[k++] = n;
    return k;
}

static void apply_term(u64 t) {
    if ((size_t)nterms >= termcap) { termcap = termcap ? termcap * 2 : 4096; terms = realloc(terms, termcap * sizeof(u64)); }
    terms[nterms++] = t;
    mpz_mul_ui(P, P, t);
    pm_mult = t; pfor(pmod_worker, NULL);
    u64 f[64]; int k = factor_u64(t, f);
    for (int i = 0; i < k; i++) hs_add(f[i]);
    last = t;
}

/* ---------- block state ---------- */
static u64 Wmax = 1ULL << 24;
static u64 blo, bW;
static u64 *rem; static u8 *om, *usedf, *psv;
static u32 *sv; static size_t nsv;
static size_t nsmall; static u8 *usedsmall;
static size_t npc;          /* number of primes used for the P+c sieve */

static void factor_worker(int tid, void *arg) {
    (void)arg;
    u64 j0 = bW * tid / NT, j1 = bW * (tid + 1) / NT;
    for (u64 j = j0; j < j1; j++) { rem[j] = blo + j; om[j] = 0; usedf[j] = 0; psv[j] = 0; }
    u64 c0 = blo + j0;
    for (size_t i = 0; i < nsmall; i++) {
        u64 p = primes[i];
        u64 off = (p - c0 % p) % p;
        if (usedsmall[i]) { for (u64 j = j0 + off; j < j1; j += p) usedf[j] = 1; }
        else {
            for (u64 j = j0 + off; j < j1; j += p) {
                u64 r = rem[j]; u8 o = om[j];
                do { r /= p; o++; } while (r % p == 0);
                rem[j] = r; om[j] = o;
            }
        }
    }
    for (u64 j = j0; j < j1; j++) {
        if (usedf[j]) continue;
        if (rem[j] > 1) { om[j]++; if (om[j] >= 2 && hs_has(rem[j])) usedf[j] = 1; }
    }
}
static void psieve_worker(int tid, void *arg) {
    (void)arg;
    size_t a = npc * tid / NT, b = npc * (tid + 1) / NT;
    u64 lo = blo, W = bW;
    for (size_t i = a; i < b; i++) {
        u64 p = primes[i]; u64 pm = pmod[i];
        u64 r = pm ? p - pm : 0;          /* c == -P (mod p)  =>  p | P + c */
        u64 lm = lo % p;
        u64 off = (r >= lm) ? r - lm : r + p - lm;
        for (u64 j = off; j < W; j += p) psv[j] = 1;
    }
}

/* ---------- PRP test of P + c ---------- */
static _Atomic double ema_test = 1.0;     /* running estimate of one local test, seconds */
/* Fermat base 3 (a failure PROVES P+c composite).  Passes are confirmed by BPSW in verifier(). */
static int test_c(mpz_t N, mpz_t e, mpz_t b, mpz_t r, const mpz_t Pp, u64 c) {
    mpz_add_ui(N, Pp, c);
    if (mpz_sizeinbase(N, 2) < 64) return mpz_probab_prime_p(N, 30) > 0;
    mpz_set_ui(b, 3); mpz_sub_ui(e, N, 1); mpz_powm(r, b, e, N);
    return mpz_cmp_ui(r, 1) == 0;
}

/* ---------- background verifier: BPSW-confirm each chosen term, then publish it ---------- */
typedef struct vrec { int n; u64 term; mpz_t Pprev; char *bline, *logline, *outline; struct vrec *next; } vrec;
static vrec *vq_head, *vq_tail; static int vq_done;
static pthread_mutex_t vmx = PTHREAD_MUTEX_INITIALIZER; static pthread_cond_t vcv = PTHREAD_COND_INITIALIZER;
static void *verifier(void *a) {
    (void)a;
    mpz_t N; mpz_init(N);
    for (;;) {
        pthread_mutex_lock(&vmx);
        while (!vq_head && !vq_done) pthread_cond_wait(&vcv, &vmx);
        vrec *v = vq_head;
        if (!v) { pthread_mutex_unlock(&vmx); break; }
        vq_head = v->next; if (!vq_head) vq_tail = NULL;
        pthread_mutex_unlock(&vmx);
        mpz_add_ui(N, v->Pprev, v->term);
        if (!mpz_probab_prime_p(N, 25)) {   /* BPSW + 1 random-base MR */
            stamp(stderr);
            fprintf(stderr, "FATAL: P(%d)+%llu passed Fermat base 3 but FAILED BPSW (a Fermat pseudoprime!).\n"
                            "b-file is correct up to n=%d.  Investigate before resuming.\n", v->n - 1, (unsigned long long)v->term, v->n - 1);
            fflush(stderr); _exit(3);
        }
        fputs(v->bline, fb); fflush(fb);
        fputs(v->logline, flog); fflush(flog);
        fputs(v->outline, stdout); fflush(stdout);
        mpz_clear(v->Pprev); free(v->bline); free(v->logline); free(v->outline); free(v);
    }
    return NULL;
}
static void vq_push(vrec *v) {
    pthread_mutex_lock(&vmx);
    v->next = NULL; if (vq_tail) vq_tail->next = v; else vq_head = v; vq_tail = v;
    pthread_cond_signal(&vcv); pthread_mutex_unlock(&vmx);
}
static u64 P_hash(const mpz_t Pp) { return mpz_fdiv_ui(Pp, 0x1fffffffffffffffUL); }  /* P mod 2^61-1 */

/* =====================  remote worker link (coordinator side)  ===================== */
static int RT = 0;                       /* remote slots currently usable */
static size_t rminbits = 8000;           /* only use the remote once P is this big */
static FILE *rin, *rout;                 /* to / from remote */
static int rfd_shut = -1;                /* socket to shutdown() when declaring the remote dead */
static pid_t rpid = -1;                  /* spawned remote command, killed on failure */
static atomic_int remote_dead = 1;
static int rgen = 0;                     /* connection generation */
static pthread_mutex_t rmx = PTHREAD_MUTEX_INITIALIZER, wmx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t rcv = PTHREAD_COND_INITIALIZER;
static int slot_state[256], slot_res[256];
static int hash_reply = -1, remote_threads = 0;
static atomic_long ntest_local, ntest_remote;
static atomic_int pending_fd = -1;       /* listen mode: accepted but not yet synced */

static void remote_kill_locked(const char *why) {   /* rmx held */
    if (atomic_load(&remote_dead)) return;
    atomic_store(&remote_dead, 1);
    if (rfd_shut >= 0) shutdown(rfd_shut, SHUT_RDWR);
    if (rpid > 0) kill(rpid, SIGTERM);
    pthread_cond_broadcast(&rcv);
    stamp(stderr); fprintf(stderr, "*** remote worker dropped (%s); continuing locally\n", why);
}
static void remote_kill(const char *why) { pthread_mutex_lock(&rmx); remote_kill_locked(why); pthread_mutex_unlock(&rmx); }

static void remote_send(const char *fmt, ...) __attribute__((format(printf, 1, 2)));
static void remote_send(const char *fmt, ...) {
    if (atomic_load(&remote_dead)) return;
    va_list ap; va_start(ap, fmt);
    pthread_mutex_lock(&wmx);
    int ok = vfprintf(rin, fmt, ap) >= 0 && fflush(rin) == 0;
    pthread_mutex_unlock(&wmx);
    va_end(ap);
    if (!ok) remote_kill("write failed");
}
typedef struct { FILE *f; int gen; } rdarg;
static void *remote_reader(void *a) {
    rdarg *ra = a; FILE *f = ra->f; int gen = ra->gen; free(ra);
    char line[256];
    while (fgets(line, sizeof line, f)) {
        int slot, res; unsigned long long h;
        pthread_mutex_lock(&rmx);
        if (gen == rgen) {
            if (sscanf(line, "R %d %d", &slot, &res) == 2 && slot >= 0 && slot < 256) { slot_res[slot] = res; slot_state[slot] = 2; }
            else if (sscanf(line, "H %llu", &h) == 1) hash_reply = (int)h;
            else if (sscanf(line, "W %d", &res) == 1) remote_threads = res;
            else fprintf(stderr, "remote: %s", line);
            pthread_cond_broadcast(&rcv);
        }
        pthread_mutex_unlock(&rmx);
    }
    pthread_mutex_lock(&rmx);
    if (gen == rgen) remote_kill_locked("connection closed");
    pthread_mutex_unlock(&rmx);
    return NULL;
}
/* wait (rmx held) on rcv with a deadline; returns 0 on timeout */
static int timed_wait_locked(double deadline_mono) {
    double left = deadline_mono - now();
    if (left <= 0) return 0;
    struct timeval tv; gettimeofday(&tv, NULL);
    double abs = tv.tv_sec + 1e-6 * tv.tv_usec + left;
    struct timespec ts = { (time_t)abs, (long)((abs - floor(abs)) * 1e9) };
    pthread_cond_timedwait(&rcv, &rmx, &ts);
    return 1;
}
static void remote_attach(int fd_from, int fd_to, int sockfd, pid_t pid) {
    pthread_mutex_lock(&rmx);
    rgen++;
    rin = fdopen(fd_to, "w"); rout = fdopen(fd_from, "r");
    rfd_shut = sockfd; rpid = pid;
    for (int i = 0; i < 256; i++) slot_state[i] = 0;
    hash_reply = -1;
    atomic_store(&remote_dead, 0);
    rdarg *ra = malloc(sizeof *ra); ra->f = rout; ra->gen = rgen;
    pthread_t th; pthread_create(&th, NULL, remote_reader, ra); pthread_detach(th);
    pthread_mutex_unlock(&rmx);
}
static int remote_spawn(const char *cmd) {
    int in[2], out[2];
    if (pipe(in) || pipe(out)) return -1;
    pid_t pid = fork();
    if (pid < 0) return -1;
    if (pid == 0) { dup2(in[0], 0); dup2(out[1], 1); close(in[1]); close(out[0]); execl("/bin/sh", "sh", "-c", cmd, (char *)NULL); _exit(127); }
    close(in[0]); close(out[1]);
    remote_attach(out[0], in[1], -1, pid);
    return 0;
}
/* sync P to a freshly attached worker and verify; returns 1 if usable */
static int remote_sync(void) {
    for (int i = 0; i < nterms; i++) remote_send("T %llu\n", (unsigned long long)terms[i]);
    remote_send("H %llu\n", (unsigned long long)P_hash(P));
    double dl = now() + 120;
    pthread_mutex_lock(&rmx);
    while ((hash_reply < 0 || remote_threads <= 0) && !atomic_load(&remote_dead) && timed_wait_locked(dl)) {}
    int ok = hash_reply == 1 && remote_threads > 0;
    if (!ok) remote_kill_locked(hash_reply == 0 ? "P hash mismatch" : "no sync reply");
    RT = ok ? (remote_threads > 256 ? 256 : remote_threads) : 0;
    pthread_mutex_unlock(&rmx);
    return ok;
}
static int remote_check(void) {   /* periodic P hash check between steps */
    if (atomic_load(&remote_dead)) return 0;
    pthread_mutex_lock(&rmx); hash_reply = -1; pthread_mutex_unlock(&rmx);
    remote_send("H %llu\n", (unsigned long long)P_hash(P));
    double dl = now() + 120;
    pthread_mutex_lock(&rmx);
    while (hash_reply < 0 && !atomic_load(&remote_dead) && timed_wait_locked(dl)) {}
    int ok = hash_reply == 1;
    if (!ok) remote_kill_locked(hash_reply == 0 ? "P hash mismatch" : "no hash reply");
    pthread_mutex_unlock(&rmx);
    return ok;
}
/* listen mode: accept connections on 127.0.0.1:port; main loop picks them up between steps */
static void *acceptor(void *a) {
    int ls = (int)(intptr_t)a;
    for (;;) {
        int fd = accept(ls, NULL, NULL);
        if (fd < 0) { if (errno == EINTR) continue; sleep(1); continue; }
        int one = 1; setsockopt(fd, IPPROTO_TCP, TCP_NODELAY, &one, sizeof one);
        int old = atomic_exchange(&pending_fd, fd);
        if (old >= 0) close(old);
    }
    return NULL;
}
static int remote_listen(int port) {
    int ls = socket(AF_INET, SOCK_STREAM, 0); int one = 1;
    setsockopt(ls, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
    struct sockaddr_in sa = {0}; sa.sin_family = AF_INET; sa.sin_port = htons((uint16_t)port); sa.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
    if (bind(ls, (struct sockaddr *)&sa, sizeof sa) || listen(ls, 4)) return -1;
    pthread_t th; pthread_create(&th, NULL, acceptor, (void *)(intptr_t)ls); pthread_detach(th);
    return 0;
}
static void remote_poll(void) {   /* called between steps */
    int fd = atomic_load(&pending_fd);
    if (fd < 0) return;
    if (!atomic_load(&remote_dead)) { close(atomic_exchange(&pending_fd, -1)); return; }  /* already have one */
    fd = atomic_exchange(&pending_fd, -1);
    pthread_mutex_lock(&rmx); remote_threads = 0; pthread_mutex_unlock(&rmx);
    remote_attach(fd, dup(fd), fd, -1);
    int ok = remote_sync();
    stamp(stderr); fprintf(stderr, "remote worker connected: %s, %d threads\n", ok ? "P sync ok" : "sync FAILED", RT);
}

/* ---------- parallel PRP over the sorted survivor list ---------- */
static atomic_long nextk, bestk;
static void found(long k) { long cur = atomic_load(&bestk); while (k < cur && !atomic_compare_exchange_weak(&bestk, &cur, k)) {} }
static void prp_worker(int tid, void *arg) {
    (void)tid; (void)arg;
    mpz_t N, e, b, r; mpz_inits(N, e, b, r, NULL);
    for (;;) {
        long k = atomic_fetch_add(&nextk, 1);
        if (k >= (long)nsv || k > atomic_load(&bestk)) break;
        atomic_fetch_add(&ntest_local, 1);
        double t = now();
        if (test_c(N, e, b, r, P, blo + sv[k])) found(k);
        ema_test = 0.95 * ema_test + 0.05 * (now() - t);
    }
    mpz_clears(N, e, b, r, NULL);
}
static void proxy_worker(int slot) {   /* runs on the coordinator; the test executes remotely */
    mpz_t N, e, b, r; mpz_inits(N, e, b, r, NULL);
    for (;;) {
        if (atomic_load(&remote_dead)) break;
        long k = atomic_fetch_add(&nextk, 1);
        if (k >= (long)nsv || k > atomic_load(&bestk)) break;
        u64 c = blo + sv[k];
        int isp = -1;
        pthread_mutex_lock(&rmx); slot_state[slot] = 1; pthread_mutex_unlock(&rmx);
        remote_send("J %d %llu\n", slot, (unsigned long long)c);
        double dl = now() + 120 + 30 * ema_test;      /* a stalled/sleeping worker must not hang us */
        pthread_mutex_lock(&rmx);
        while (slot_state[slot] == 1 && !atomic_load(&remote_dead)) if (!timed_wait_locked(dl)) { remote_kill_locked("result timeout"); break; }
        if (slot_state[slot] == 2) isp = slot_res[slot];
        slot_state[slot] = 0;
        pthread_mutex_unlock(&rmx);
        if (isp < 0) { atomic_fetch_add(&ntest_local, 1); isp = test_c(N, e, b, r, P, c); }   /* redo locally */
        else atomic_fetch_add(&ntest_remote, 1);
        if (isp) found(k);
    }
    mpz_clears(N, e, b, r, NULL);
}
typedef struct { int kind, id; } pth_arg;
static void *prp_thread(void *a) { pth_arg *p = a; if (p->kind) proxy_worker(p->id); else prp_worker(p->id, NULL); return NULL; }
static void run_prp(int use_remote) {
    pthread_t th[512]; pth_arg pa[512]; int n = 0;
    for (int i = 0; i < NT; i++) { pa[n] = (pth_arg){0, i}; pthread_create(&th[n], NULL, prp_thread, &pa[n]); n++; }
    if (use_remote) for (int i = 0; i < RT; i++) { pa[n] = (pth_arg){1, i}; pthread_create(&th[n], NULL, prp_thread, &pa[n]); n++; }
    for (int i = 0; i < n; i++) pthread_join(th[i], NULL);
}

/* =====================  worker mode  ===================== */
typedef struct { int slot; u64 c; } job;
static job jq[4096]; static int jh, jt, jactive;
static pthread_mutex_t jmx = PTHREAD_MUTEX_INITIALIZER, omx = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t jcv = PTHREAD_COND_INITIALIZER, idlecv = PTHREAD_COND_INITIALIZER;
static FILE *wout;
static void *wthread(void *a) {
    (void)a;
    mpz_t N, e, b, r; mpz_inits(N, e, b, r, NULL);
    for (;;) {
        pthread_mutex_lock(&jmx);
        while (jh == jt) pthread_cond_wait(&jcv, &jmx);
        job j = jq[jh++ % 4096]; jactive++;
        pthread_mutex_unlock(&jmx);
        int res = test_c(N, e, b, r, P, j.c);
        pthread_mutex_lock(&omx); fprintf(wout, "R %d %d\n", j.slot, res); fflush(wout); pthread_mutex_unlock(&omx);
        pthread_mutex_lock(&jmx); jactive--; if (jh == jt && !jactive) pthread_cond_broadcast(&idlecv); pthread_mutex_unlock(&jmx);
    }
    return NULL;
}
static void wait_idle(void) { pthread_mutex_lock(&jmx); while (jh != jt || jactive) pthread_cond_wait(&idlecv, &jmx); pthread_mutex_unlock(&jmx); }
static int run_worker(const char *via) {
    FILE *win = stdin; wout = stdout;
    if (via) {   /* talk to the coordinator through a spawned command, e.g. ssh host nc 127.0.0.1 port */
        int in[2], out[2];
        if (pipe(in) || pipe(out)) return 1;
        pid_t pid = fork();
        if (pid == 0) { dup2(in[0], 0); dup2(out[1], 1); close(in[1]); close(out[0]); execl("/bin/sh", "sh", "-c", via, (char *)NULL); _exit(127); }
        close(in[0]); close(out[1]);
        win = fdopen(out[0], "r"); wout = fdopen(in[1], "w");
    }
    mpz_init_set_ui(P, 1);
    for (int i = 0; i < NT; i++) { pthread_t th; pthread_create(&th, NULL, wthread, NULL); pthread_detach(th); }
    fprintf(wout, "W %d\n", NT); fflush(wout);
    stamp(stderr); fprintf(stderr, "worker: %d threads\n", NT);
    char line[256]; long njobs = 0;
    while (fgets(line, sizeof line, win)) {
        unsigned long long a; int slot;
        if (line[0] == 'J' && sscanf(line, "J %d %llu", &slot, &a) == 2) {
            pthread_mutex_lock(&jmx); jq[jt++ % 4096] = (job){slot, a}; pthread_cond_signal(&jcv); pthread_mutex_unlock(&jmx); njobs++;
        } else if (line[0] == 'T' && sscanf(line, "T %llu", &a) == 1) { wait_idle(); mpz_mul_ui(P, P, a); }
        else if (line[0] == 'H' && sscanf(line, "H %llu", &a) == 1) {
            wait_idle();
            pthread_mutex_lock(&omx); fprintf(wout, "H %d\n", P_hash(P) == a ? 1 : 0); fflush(wout); pthread_mutex_unlock(&omx);
        } else if (line[0] == 'Q') break;
    }
    stamp(stderr); fprintf(stderr, "worker: connection ended after %ld jobs\n", njobs);
    return 0;
}

static u64 choose_B(size_t bits) {
    double B = 16.0 * (double)bits * (double)bits;
    if (B < 1e5) B = 1e5;
    if (B > (double)BMAX) B = (double)BMAX;
    return (u64)B;
}

int main(int argc, char **argv) {
    int maxn = 100; const char *resume = NULL; const char *outp = "a398436";
    int worker = 0, listen_port = 0; const char *remote_cmd = NULL, *via = NULL;
    signal(SIGPIPE, SIG_IGN);
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-n")) maxn = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-B")) BMAX = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-t")) NT = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-r")) resume = argv[++i];
        else if (!strcmp(argv[i], "-o")) outp = argv[++i];
        else if (!strcmp(argv[i], "-W")) Wmax = strtoull(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-worker")) worker = 1;
        else if (!strcmp(argv[i], "-via")) via = argv[++i];
        else if (!strcmp(argv[i], "-remote")) remote_cmd = argv[++i];
        else if (!strcmp(argv[i], "-rt")) RT = atoi(argv[++i]);   /* ignored: worker announces its thread count */
        else if (!strcmp(argv[i], "-listen")) listen_port = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-rminbits")) rminbits = strtoull(argv[++i], NULL, 10);
        else { fprintf(stderr, "unknown option %s\n", argv[i]); return 1; }
    }
    if (NT <= 0) NT = (int)sysconf(_SC_NPROCESSORS_ONLN);
    if (NT > 256) NT = 256;
    if (worker) return run_worker(via);
    RT = 0;
    double t0 = now();
    gen_primes(BMAX);
    fprintf(stderr, "primes up to %llu: %zu (%.1fs), threads=%d\n", (unsigned long long)BMAX, nprimes, now() - t0, NT);
    pmod = malloc(sizeof(u32) * nprimes);
    for (size_t i = 0; i < nprimes; i++) pmod[i] = 1;
    mpz_init_set_ui(P, 1);
    hs_grow();

    char fn[512];
    snprintf(fn, sizeof fn, "%s.bfile.txt", outp);
    if (resume) {
        FILE *fr = fopen(resume, "r"); if (!fr) { perror(resume); return 1; }
        char line[256]; int n; unsigned long long t;
        while (fgets(line, sizeof line, fr)) {
            if (line[0] == '#') continue;
            if (sscanf(line, "%d %llu", &n, &t) == 2) {
                if (n != nterms + 1) { fprintf(stderr, "resume: index gap at %d\n", n); return 1; }
                apply_term((u64)t);
            }
        }
        fclose(fr);
        fprintf(stderr, "resumed %d terms, last=%llu, bits(P)=%zu\n", nterms, (unsigned long long)last, mpz_sizeinbase(P, 2));
    }
    int same = resume && !strcmp(resume, fn);
    fb = fopen(fn, same ? "a" : "w");
    if (!same) for (int i = 0; i < nterms; i++) fprintf(fb, "%d %llu\n", i + 1, (unsigned long long)terms[i]);
    fflush(fb);
    snprintf(fn, sizeof fn, "%s.log.tsv", outp);
    int newlog = access(fn, F_OK) != 0;
    flog = fopen(fn, "a");
    if (newlog) fprintf(flog, "n\ta(n)\tfactors\tOmega\tgap\tcand\tcand_Omega3\ttested\ttested_Omega3\tq0_before\tlog_q0_a\tbitsP\tB\tsec\n");
    fflush(flog);

    if (remote_cmd) {
        if (remote_spawn(remote_cmd)) { perror("remote"); return 1; }
        int ok = remote_sync();
        fprintf(stderr, "remote %s: %s, %d threads\n", remote_cmd, ok ? "P sync ok" : "sync FAILED", RT);
    }
    if (listen_port) {
        if (remote_listen(listen_port)) { perror("listen"); return 1; }
        fprintf(stderr, "listening for a worker on 127.0.0.1:%d\n", listen_port);
    }

    rem = malloc(8 * Wmax); om = malloc(Wmax); usedf = malloc(Wmax); psv = malloc(Wmax); sv = malloc(4 * Wmax);
    usedsmall = malloc(200000);
    pthread_t vth; pthread_create(&vth, NULL, verifier, NULL);
    size_t q0i = 0;
    u64 recentgap = 1000;
    u64 nonsemi = 0;
    double maxmargin = 0;

    while (nterms < maxn) {
        double ts = now();
        if (listen_port) remote_poll();
        while (q0i < nprimes && hs_has(primes[q0i])) q0i++;
        u64 q0 = primes[q0i];   /* every Omega>=3 candidate is >= q0^3 */
        u64 lo = last + 1;
        u64 ncand = 0, ncand3 = 0, ntested = 0, ntested3 = 0;
        u64 term = 0; int nblocks = 0;
        size_t bits = mpz_sizeinbase(P, 2);
        u64 Bc = choose_B(bits);
        int do_psieve = bits > 40;
        npc = 0;
        if (do_psieve) { size_t a = 0, b = nprimes; while (a < b) { size_t m = (a + b) / 2; if (primes[m] <= Bc) a = m + 1; else b = m; } npc = a; }
        int used_remote = 0;
        long rem0 = atomic_load(&ntest_remote), loc0 = atomic_load(&ntest_local);
        double tsieve = 0, tprp = 0;
        while (!term) {
            u64 W = 1; while (W < 4 * recentgap) W <<= 1;
            if (W < (1 << 14)) W = 1 << 14;
            if (W > Wmax) W = Wmax;
            blo = lo; bW = W;
            u64 hi = lo + W;
            u64 sq = (u64)sqrtl((long double)(hi - 1)); while ((sq + 1) * (sq + 1) <= hi - 1) sq++; while (sq * sq > hi - 1) sq--;
            nsmall = 0; while (nsmall < nprimes && primes[nsmall] <= sq) nsmall++;
            if (nsmall > 200000) { fprintf(stderr, "block too high\n"); return 1; }
            for (size_t i = 0; i < nsmall; i++) usedsmall[i] = (u8)hs_has(primes[i]);
            double tq = now();
            pfor(factor_worker, NULL);
            if (do_psieve) pfor(psieve_worker, NULL);
            nsv = 0;
            for (u64 j = 0; j < W; j++) if (!usedf[j] && om[j] >= 2 && !psv[j]) sv[nsv++] = (u32)j;
            atomic_store(&nextk, 0); atomic_store(&bestk, (long)nsv);
            int ur = RT > 0 && bits >= rminbits && !atomic_load(&remote_dead);
            used_remote |= ur;
            double tp = now(); tsieve += tp - tq;
            run_prp(ur);
            tprp += now() - tp;
            long bk = atomic_load(&bestk);
            u64 jend = (bk < (long)nsv) ? sv[bk] : W;
            for (u64 j = 0; j < jend; j++) if (!usedf[j] && om[j] >= 2) { ncand++; if (om[j] >= 3) ncand3++; }
            for (long k = 0; k < bk; k++) { ntested++; if (om[sv[k]] >= 3) ntested3++; }
            nblocks++;
            if (bk < (long)nsv) term = lo + sv[bk];
            else lo = hi;
        }
        (void)used_remote;   /* remote answers are only Fermat results; the verifier re-checks the winner locally */
        vrec *vr = calloc(1, sizeof *vr);
        vr->n = nterms + 1; vr->term = term; mpz_init_set(vr->Pprev, P);
        u64 gap = term - last;
        recentgap = (recentgap * 3 + gap) / 4; if (gap > recentgap) recentgap = gap;
        apply_term(term);
        remote_send("T %llu\n", (unsigned long long)term);
        if (!atomic_load(&remote_dead) && nterms % 25 == 0) remote_check();
        u64 f[64]; int k = factor_u64(term, f);
        char fs[512]; fs[0] = 0;
        for (int i = 0; i < k; i++) { char b2[32]; snprintf(b2, sizeof b2, "%s%llu", i ? "*" : "", (unsigned long long)f[i]); strcat(fs, b2); }
        double dt = now() - ts;
        double margin = log((double)term) / log((double)q0);   /* < 3 => a(n) is forced to be a semiprime */
        if (margin > maxmargin) maxmargin = margin;
        if (k != 2) nonsemi++;
        char *buf; size_t bl; FILE *ms;
        ms = open_memstream(&buf, &bl); fprintf(ms, "%d %llu\n", nterms, (unsigned long long)term); fclose(ms); vr->bline = buf;
        ms = open_memstream(&buf, &bl);
        fprintf(ms, "%d\t%llu\t%s\t%d\t%llu\t%llu\t%llu\t%llu\t%llu\t%llu\t%.4f\t%zu\t%llu\t%.3f\n", nterms, (unsigned long long)term, fs, k,
                (unsigned long long)gap, (unsigned long long)ncand, (unsigned long long)ncand3, (unsigned long long)ntested, (unsigned long long)ntested3,
                (unsigned long long)q0, margin, bits, (unsigned long long)(do_psieve ? Bc : 0), dt);
        fclose(ms); vr->logline = buf;
        long rdone = atomic_load(&ntest_remote) - rem0;
        ms = open_memstream(&buf, &bl);
        stamp(ms);
        fprintf(ms, "a(%d) = %llu = %s%s  gap=%llu cand=%llu (O>=3: %llu) tested=%llu q0=%llu log_q0(a)=%.3f bits=%zu %.2fs",
               nterms, (unsigned long long)term, fs, k == 2 ? "" : "  <-- NOT SEMIPRIME", (unsigned long long)gap,
               (unsigned long long)ncand, (unsigned long long)ncand3, (unsigned long long)ntested, (unsigned long long)q0, margin, bits, dt);
        if (nblocks > 1) fprintf(ms, " (%d blocks)", nblocks);
        fprintf(ms, " [sieve %.2fs prp %.2fs, tests local %ld remote %ld]\n", tsieve, tprp, atomic_load(&ntest_local) - loc0, rdone);
        fclose(ms); vr->outline = buf;
        vq_push(vr);
    }
    pthread_mutex_lock(&vmx); vq_done = 1; pthread_cond_signal(&vcv); pthread_mutex_unlock(&vmx);
    pthread_join(vth, NULL);
    remote_send("Q\n");
    fprintf(stderr, "PRP tests: local %ld, remote %ld\n", atomic_load(&ntest_local), atomic_load(&ntest_remote));
    printf("done: %d terms, non-semiprime terms: %llu, max log_q0(a(n)) = %.4f, total %.1fs\n",
           nterms, (unsigned long long)nonsemi, maxmargin, now() - t0);
    return 0;
}
