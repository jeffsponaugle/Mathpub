// hullcheck.c -- check a(n) of OEIS A400000 from first principles, using only stored terms.
//
// For each earlier building j the steepest sight line to the right (its "horizon slope") goes to
// the tangent point of the upper convex hull of the buildings j+1..n-1.  Scanning j = n-1 down to
// 1 and maintaining that hull as a stack gives every horizon slope exactly, hence every level
//     level_j(n) = max(0, ceil(a_j + slope_j * (n - j)))
// and v_n(h) = #{j : level_j(n) <= h} for all h at once; a(n) must be the least h with v_n(h) <= h
// (and then v_n(h) = h).  Nothing here shares code or method with the generator.
//
// usage: hullcheck -n N [-c claimed] [-H cap] chunk.zst ...   (chunks in order; names seq_<start>.u8.zst)
// Prints a(n) as recomputed, v around it, and whether it matches the claimed value.

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>

typedef int64_t i64;
typedef __int128 i128;

static void die(const char *m) { fprintf(stderr, "hullcheck: %s\n", m); exit(2); }

typedef struct { const char *path; i64 start; } Chunk;
static uint32_t *vals; static i64 vcap;

// decode chunk k into vals[0..len): 1 byte per term; 255 + uint16 LE; 255 + 0xFFFF + uint32 LE
static i64 load_chunk(const Chunk *c) {
    char cmd[8192];
    snprintf(cmd, sizeof cmd, "zstd -q -dc --long=31 '%s'", c->path);
    FILE *p = popen(cmd, "r"); if (!p) die("cannot run zstd");
    static unsigned char buf[1 << 20];
    i64 len = 0; size_t got, pos = 0, have = 0;
    int state = 0, need = 0, nb = 0; uint32_t acc = 0;
    for (;;) {
        if (pos == have) { got = fread(buf, 1, sizeof buf, p); if (!got) break; have = got; pos = 0; }
        unsigned b = buf[pos++];
        if (len == vcap) { vcap = vcap ? 2 * vcap : 1 << 26; vals = realloc(vals, vcap * sizeof(uint32_t)); if (!vals) die("out of memory"); }
        if (state == 0) { if (b < 255) vals[len++] = b; else { state = 1; need = 2; nb = 0; acc = 0; } }
        else {
            acc |= (uint32_t)b << (8 * nb++);
            if (nb == need) {
                if (state == 1 && acc == 65535) { state = 2; need = 4; nb = 0; acc = 0; }
                else { vals[len++] = acc; state = 0; }
            }
        }
    }
    if (pclose(p) != 0) die("zstd failed");
    if (state) die("truncated escape");
    return len;
}

int main(int argc, char **argv) {
    i64 n = 0, claimed = -1, H = (1LL << 21); int opt;
    while ((opt = getopt(argc, argv, "n:c:H:")) != -1) {
        if (opt == 'n') n = atoll(optarg); else if (opt == 'c') claimed = atoll(optarg); else if (opt == 'H') H = atoll(optarg);
        else die("usage: hullcheck -n N [-c claimed] [-H cap] chunk.zst ...");
    }
    int nc = argc - optind; if (n < 2 || nc < 1) die("usage: hullcheck -n N [-c claimed] [-H cap] chunk.zst ...");
    Chunk *ch = malloc(nc * sizeof(Chunk));
    for (int k = 0; k < nc; k++) {
        ch[k].path = argv[optind + k];
        const char *b = strrchr(ch[k].path, '/'); b = b ? b + 1 : ch[k].path;
        if (sscanf(b, "seq_%lld", (long long *)&ch[k].start) != 1) die("chunk name must be seq_<start>...");
        if (k && ch[k].start <= ch[k - 1].start) die("chunks must be in order");
    }
    if (ch[0].start != 1) die("first chunk must start at 1");
    i64 *hist = calloc(H + 2, sizeof(i64));
    // the hull stack: buildings (x, y), x decreasing toward the top
    i64 *sx = NULL, *sy = NULL, sn = 0, scap = 0, maxa = 0, seen = 0;
    for (int k = nc - 1; k >= 0; k--) {
        if (ch[k].start > n - 1) continue;
        i64 len = load_chunk(&ch[k]);
        i64 hi = ch[k].start + len - 1;                       // last position in this chunk
        if (k < nc - 1 && hi != ch[k + 1].start - 1) die("chunks are not contiguous");
        if (hi < n - 1 && k == nc - 1) die("chunks end before n-1");
        i64 top = hi < n - 1 ? hi : n - 1;
        for (i64 j = top; j >= ch[k].start; j--) {
            i64 a = vals[j - ch[k].start]; if (a > maxa) maxa = a;
            i64 lev;
            if (sn == 0) lev = 0;                              // j = n-1: always visible
            else {
                // drop hull points that are not the tangent from j (ties dropped: same slope)
                while (sn >= 2) {
                    i64 x1 = sx[sn - 1], y1 = sy[sn - 1], x2 = sx[sn - 2], y2 = sy[sn - 2];
                    if ((i128)(y1 - a) * (x2 - j) <= (i128)(y2 - a) * (x1 - j)) sn--; else break;
                }
                i64 dx = sx[sn - 1] - j, dy = sy[sn - 1] - a;  // horizon slope dy/dx
                i128 num = (i128)dy * (n - j);                 // level = a + ceil(dy*(n-j)/dx)
                i128 q = num / dx; if (num % dx > 0) q++;
                i128 L = a + q;
                lev = L < 0 ? 0 : L > H ? H + 1 : (i64)L;
            }
            hist[lev]++; seen++;
            if (sn == scap) { scap = scap ? 2 * scap : 1 << 16; sx = realloc(sx, scap * 8); sy = realloc(sy, scap * 8); }
            sx[sn] = j; sy[sn] = a; sn++;
        }
        fprintf(stderr, "chunk from %lld done (hull %lld, %lld buildings so far)\n", (long long)ch[k].start, (long long)sn, (long long)seen);
    }
    if (seen != n - 1) die("did not see every earlier building");
    i64 c = 0, h;
    for (h = 0; h <= H; h++) { c += hist[h]; if (c <= h) break; }
    if (h > H) { printf("a(%lld) > %lld (v(%lld)=%lld)\n", (long long)n, (long long)H, (long long)H, (long long)c); return 1; }
    i64 vb = c - hist[h];
    printf("recomputed a(%lld) = %lld   v(a)=%lld  v(a-1)=%lld  (max earlier height %lld, final hull size %lld)\n",
           (long long)n, (long long)h, (long long)c, (long long)vb, (long long)maxa, (long long)sn);
    if (claimed >= 0) printf("%s: claimed %lld\n", claimed == h ? "MATCH" : "MISMATCH", (long long)claimed);
    return claimed >= 0 && claimed != h;
}
