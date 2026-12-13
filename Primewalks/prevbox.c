/*
 * prevbox.c -- where the previous picture's frame falls in the current one.
 * Both pictures are rendered by render.c: square W x W, the walk's bounding box
 * centred, scaled so its longer side spans 94% of W, y up.  The previous frame
 * is taken from PREV.bin (its own samples, exactly as it was rendered), or, with
 * "-", from the current samples with step n <= NPREV.
 * Prints the frame in pixel coordinates of the current picture: x0 y0 x1 y1.
 * Build: gcc -O3 prevbox.c -o prevbox
 * Usage: ./prevbox W CUR.bin PREV.bin|- [NPREV]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

typedef struct { uint64_t n; double x, y; } rec_t;
static void bbox(const char *fn, double nmax, double *b) {
    FILE *f = fopen(fn, "rb"); if (!f) { perror(fn); exit(1); }
    rec_t r; int first = 1;
    while (fread(&r, sizeof r, 1, f) == 1) {
        if ((double)r.n > nmax) continue;
        if (first) { b[0] = b[1] = r.x; b[2] = b[3] = r.y; first = 0; }
        if (r.x < b[0]) b[0] = r.x; if (r.x > b[1]) b[1] = r.x;
        if (r.y < b[2]) b[2] = r.y; if (r.y > b[3]) b[3] = r.y;
    }
    fclose(f);
}
int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s W CUR.bin PREV.bin|- [NPREV]\n", argv[0]); return 1; }
    double W = atof(argv[1]), c[4], p[4];
    bbox(argv[2], INFINITY, c);
    if (argv[3][0] == '-') bbox(argv[2], argc > 4 ? strtod(argv[4], NULL) : INFINITY, p);
    else bbox(argv[3], INFINITY, p);
    double s = W * 0.94 / fmax(c[1] - c[0], c[3] - c[2]);
    double ox = W / 2 - s * (c[0] + c[1]) / 2, oy = W / 2 + s * (c[2] + c[3]) / 2;
    double h = fmax(p[1] - p[0], p[3] - p[2]) / (2 * 0.94);          /* half-side of the previous frame */
    double cx = (p[0] + p[1]) / 2, cy = (p[2] + p[3]) / 2;
    printf("%.2f %.2f %.2f %.2f\n", ox + s * (cx - h), oy - s * (cy + h), ox + s * (cx + h), oy - s * (cy - h));
    return 0;
}
