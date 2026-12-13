/* Timing breakdown for one chunk of passwalk_par near n = N (single thread). */
#define main passwalk_main
#include "passwalk_par.c"
#undef main
static u64 cnt; static void count_prime(void *c, u64 p) { (void)c; (void)p; cnt++; }
int main(int argc, char **argv) {
    N = argc > 1 ? (u64)strtod(argv[1], NULL) : 1000000000000ull;
    LOGW = 21; W = 1ull << LOGW; HMASK = (W << 2) - 1; CH = 1ull << 30; LB = 1ull << 27;
    u64 r = (u64)sqrtl((long double)N + 1) + 2;
    uint8_t *sm = calloc(r + 1, 1); bp = xmalloc(sizeof(u32) * (r / 2 + 16));
    for (u64 i = 2; i <= r; i++) if (!sm[i]) { if (i > 2) bp[nbp++] = (u32)i; for (u64 j = i * i; j <= r; j += i) sm[j] = 1; }
    u64 hi = (N / CH) * CH, lo = hi - CH;               /* the last full chunk */
    ctx_t c = {0};
    c.bits = xmalloc((SEGN / 2 / 64 + 1) * 8);
    c.ring = xmalloc(sizeof(run_t) * W); c.sring = xmalloc(sizeof(slim_t) * W); c.head = calloc(HMASK + 1, sizeof(u64));
    double t = now(); primes_in(lo, hi, c.bits, count_prime, NULL); double ts = now() - t;
    t = now(); c.mode = 0; c.lbn = 0; run_task(&c, lo, lo, hi, (frame_t){0, 0, 0}); double ta = now() - t;
    t = now(); c.mode = 1; run_task(&c, lo, lo, hi, (frame_t){0, 0, 0}); double tb = now() - t;
    double runs = (double)cnt;
    printf("chunk [%.4g, %.4g): %llu primes (runs)\n", (double)lo, (double)hi, (unsigned long long)cnt);
    printf("  sieve only      %6.2f s   (%5.1f ns/run, %.0f M numbers/s)\n", ts, 1e9 * ts / runs, (hi - lo) / ts / 1e6);
    printf("  pass A (all)    %6.2f s   (%5.1f ns/run)  -> walk+hash %5.1f ns/run\n", ta, 1e9 * ta / runs, 1e9 * (ta - ts) / runs);
    printf("  pass B (all)    %6.2f s   (%5.1f ns/run)  -> walk+test %5.1f ns/run (0 candidates)\n", tb, 1e9 * tb / runs, 1e9 * (tb - ts) / runs);
    return 0;
}
