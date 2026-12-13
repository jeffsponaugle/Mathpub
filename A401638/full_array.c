// A401638 "Full Array": build layers 1..N and test the Blue/Green/Orange claims.
//
// Layer n holds labels 1..2^n. Label L has word x = L-1 written with n bits;
// columns = multisets of run lengths, ordered by smallest member, sorted within.
// Coloring (Ali Sada): the first cell of each column is Blue; any other cell is Green
// if the cell immediately above it has been the last cell of a column in an earlier
// layer (the seed 1 counts as one), otherwise Orange. Last cells are recorded after
// the layer is colored.
//
// usage: ./full_array N [column-stats-file]
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

enum { BLUE = 0, GREEN = 1, ORANGE = 2, NONE = 3 };
static const char *CN = "BGO-";

typedef struct { uint64_t a, b; } key128;
static uint64_t Z1[70], Z2[70];

static uint64_t splitmix(uint64_t *s) {
    uint64_t z = (*s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}

// Multiset-of-run-lengths hash of the low `bits` bits of x (Zobrist sum, order free).
static key128 runkey(uint64_t x, int bits) {
    key128 k = {0, 0};
    int i = 0;
    while (i < bits) {
        int b = (x >> (bits - 1 - i)) & 1, j = i;
        while (j < bits && (int)((x >> (bits - 1 - j)) & 1) == b) j++;
        k.a += Z1[j - i]; k.b += Z2[j - i];
        i = j;
    }
    return k;
}

// Small open-addressing map key128 -> int.
typedef struct { key128 *k; int *v; uint8_t *used; size_t cap; size_t n; } map_t;
static void map_init(map_t *m, size_t cap) {
    m->cap = cap; m->n = 0;
    m->k = malloc(cap * sizeof(key128)); m->v = malloc(cap * sizeof(int));
    m->used = calloc(cap, 1);
}
static void map_clear(map_t *m) { memset(m->used, 0, m->cap); m->n = 0; }
// returns existing value, or inserts `nv` and returns -1
static int map_get_or_put(map_t *m, key128 k, int nv) {
    size_t h = (k.a ^ (k.b * 31)) & (m->cap - 1);
    while (m->used[h]) {
        if (m->k[h].a == k.a && m->k[h].b == k.b) return m->v[h];
        h = (h + 1) & (m->cap - 1);
    }
    m->used[h] = 1; m->k[h] = k; m->v[h] = nv; m->n++;
    return -1;
}

int main(int argc, char **argv) {
    int N = argc > 1 ? atoi(argv[1]) : 16;
    FILE *dump = argc > 2 ? fopen(argv[2], "w") : NULL; // per-column stats, see dump below
    uint64_t seed = 12345;
    for (int i = 0; i < 70; i++) { Z1[i] = splitmix(&seed); Z2[i] = splitmix(&seed); }

    size_t M = (size_t)1 << N;
    uint8_t *everLast = calloc(M, 1);   // indexed by x = label-1
    uint8_t *prevColor = malloc(M);       // color in previous layer
    uint8_t *bornColor = malloc(M);
    uint8_t *everFirst = calloc(M, 1);
    uint8_t *inA175020 = calloc(M, 1);    // x is smallest positive int with its plain-binary run multiset
    int *firstBlueLayer = malloc(M * sizeof(int));
    uint16_t *col = malloc(M * sizeof(uint16_t));
    uint32_t *order = malloc(M * sizeof(uint32_t));
    uint8_t *color = malloc(M);
    memset(prevColor, NONE, M); memset(bornColor, NONE, M);
    for (size_t i = 0; i < M; i++) firstBlueLayer[i] = -1;
    everLast[0] = 1; // seed label 1 counts as a last cell

    // A175020 membership up to 2^N - 1 (plain binary, no leading zeros)
    {
        map_t pm; map_init(&pm, (size_t)1 << 24);
        for (uint64_t x = 1; x < M; x++) {
            int bl = 64 - __builtin_clzll(x);
            if (map_get_or_put(&pm, runkey(x, bl), 1) < 0) inA175020[x] = 1;
        }
    }

    map_t cm; map_init(&cm, (size_t)1 << 17);
    long trans[4][3]; memset(trans, 0, sizeof trans);   // prevColor -> color, over all layers
    long badEqA175021 = 0, badSq = 0, sqTotal = 0;
    long cumP = 1; // A000070(n-1) = p(0)+...+p(n-1)

    printf(" n   Blue  Green   Orange | A000070(n-1) 2^n-A000070(n) | trans-violations Orange<=>A175021 4^a(8b+7)-nonOrange\n");
    for (int n = 1; n <= N; n++) {
        size_t S = (size_t)1 << n;
        map_clear(&cm);
        int ncol = 0;
        for (uint64_t x = 0; x < S; x++) {
            int c = map_get_or_put(&cm, runkey(x, n), ncol);
            if (c < 0) c = ncol++;
            col[x] = (uint16_t)c;
        }
        // counting sort into columns (x ascending within each column)
        size_t *start = calloc(ncol + 1, sizeof(size_t));
        for (uint64_t x = 0; x < S; x++) start[col[x] + 1]++;
        for (int c = 0; c < ncol; c++) start[c + 1] += start[c];
        size_t *fill = malloc(ncol * sizeof(size_t));
        memcpy(fill, start, ncol * sizeof(size_t));
        for (uint64_t x = 0; x < S; x++) order[fill[col[x]]++] = (uint32_t)x;

        long cnt[3] = {0, 0, 0};
        for (int c = 0; c < ncol; c++) {
            long cc[3] = {0, 0, 0};
            for (size_t i = start[c]; i < start[c + 1]; i++) {
                uint32_t x = order[i];
                int k = (i == start[c]) ? BLUE : (everLast[order[i - 1]] ? GREEN : ORANGE);
                color[x] = k; cnt[k]++; cc[k]++;
            }
            if (dump) {
                // n c minLabel size orange greenRows(0 = first cell, comma-separated)
                fprintf(dump, "%d %d %u %zu %ld ", n, c, order[start[c]] + 1, start[c + 1] - start[c], cc[2]);
                int first = 1;
                for (size_t i = start[c] + 1; i < start[c + 1]; i++)
                    if (color[order[i]] == GREEN) { fprintf(dump, first ? "%zu" : ",%zu", i - start[c]); first = 0; }
                fputc('\n', dump);
            }
        }
        // record last cells after coloring
        for (int c = 0; c < ncol; c++) everLast[order[start[c + 1] - 1]] = 1;

        long viol = 0, eqbad = 0;
        for (uint64_t x = 0; x < S; x++) {
            int k = color[x];
            if (prevColor[x] == NONE) bornColor[x] = k;
            else {
                trans[prevColor[x]][k]++;
                // allowed: B->B, G->G, G->B, O->O
                int p = prevColor[x];
                if (!((p == BLUE && k == BLUE) || (p == GREEN && (k == GREEN || k == BLUE)) || (p == ORANGE && k == ORANGE))) viol++;
            }
            prevColor[x] = k;
            if (k == BLUE && !everFirst[x]) { everFirst[x] = 1; firstBlueLayer[x] = n; }
            // Orange <=> x in A175021 (x>=1 not smallest with its run multiset)
            if (x >= 1 && ((k == ORANGE) != (!inA175020[x]))) eqbad++;
            // labels L = x+1 of form 4^a(8b+7) should be Orange
            uint64_t L = x + 1, t = L;
            while (t % 4 == 0) t /= 4;
            if (t % 8 == 7) { if (n == N) sqTotal++; if (k != ORANGE) badSq++; }
        }
        badEqA175021 += eqbad;
        long pn = ncol; // p(n)
        long A70n = cumP + pn;
        printf("%2d %6ld %6ld %8ld | %12ld %15ld | %6ld %10ld %10ld\n",
               n, cnt[0], cnt[1], cnt[2], cumP, (long)S - A70n, viol, eqbad, badSq);
        fflush(stdout);
        cumP = A70n;
        free(start); free(fill);
    }

    printf("\nColor transitions between consecutive layers (row = previous, col = current):\n      B          G          O\n");
    for (int p = 0; p < 3; p++) printf("%c %10ld %10ld %10ld\n", CN[p], trans[p][0], trans[p][1], trans[p][2]);

    // Green-born labels: did they reach the first row by layer N?
    long gBorn = 0, gFirstRow = 0, oBorn = 0, oFirstRow = 0, bBorn = 0;
    long gNotYet = 0;
    for (size_t x = 0; x < M; x++) {
        if (bornColor[x] == GREEN) { gBorn++; if (everFirst[x]) gFirstRow++; else gNotYet++; }
        if (bornColor[x] == ORANGE) { oBorn++; if (everFirst[x]) oFirstRow++; }
        if (bornColor[x] == BLUE) bBorn++;
    }
    printf("\nborn Blue %ld | born Green %ld (reached first row by n=%d: %ld, not yet: %ld) | born Orange %ld (ever in first row: %ld)\n",
           bBorn, gBorn, N, gFirstRow, gNotYet, oBorn, oFirstRow);
    printf("labels 4^a(8b+7) <= 2^%d: %ld, non-Orange occurrences over all layers: %ld\n", N, sqTotal, badSq);
    if (dump) fclose(dump);
    return 0;
}
