/*
 * render.c -- draw a sampled prime walk (records u64 step, f64 x, f64 y, in
 * order) as a W x W image: antialiased 1-px lines (Xiaolin Wu), colored by
 * step n/N, later segments on top.  Palette "blue": light blue -> dark navy;
 * "rainbow": Google's Turbo colormap from its blue end (n = 1) to red (n = N).
 * Markers ("markers"): a dark square at the start, a dark dot at the end, and an
 * orange dot at each extra point; "nomarkers" draws the path only.
 * Writes a binary PPM (P6).
 * Build: gcc -O3 -march=native render.c -lm -o render
 * Usage: ./render SAMPLES.bin OUT.ppm W N blue|rainbow markers|nomarkers [mx my ...]
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

typedef struct { uint64_t n; double x, y; } rec_t;
static int W; static unsigned char *img;
static double cr, cg, cb;                      /* current color */

static void blend(int x, int y, double a) {
    if (x < 0 || y < 0 || x >= W || y >= W || a <= 0) return;
    unsigned char *p = img + 3 * ((size_t)y * W + x);
    p[0] = (unsigned char)(p[0] + (cr - p[0]) * a + 0.5);
    p[1] = (unsigned char)(p[1] + (cg - p[1]) * a + 0.5);
    p[2] = (unsigned char)(p[2] + (cb - p[2]) * a + 0.5);
}
static double fpart(double v) { return v - floor(v); }
static void wu_line(double x0, double y0, double x1, double y1) {
    int steep = fabs(y1 - y0) > fabs(x1 - x0);
    double t;
    if (steep) { t = x0; x0 = y0; y0 = t; t = x1; x1 = y1; y1 = t; }
    if (x0 > x1) { t = x0; x0 = x1; x1 = t; t = y0; y0 = y1; y1 = t; }
    double dx = x1 - x0, dy = y1 - y0, g = dx == 0 ? 1 : dy / dx;
    double xe = floor(x0 + 0.5), ye = y0 + g * (xe - x0), xg = 1 - fpart(x0 + 0.5);
    int xa = (int)xe, ya = (int)floor(ye);
    if (steep) { blend(ya, xa, (1 - fpart(ye)) * xg); blend(ya + 1, xa, fpart(ye) * xg); }
    else { blend(xa, ya, (1 - fpart(ye)) * xg); blend(xa, ya + 1, fpart(ye) * xg); }
    double inter = ye + g;
    xe = floor(x1 + 0.5); ye = y1 + g * (xe - x1); xg = fpart(x1 + 0.5);
    int xb = (int)xe, yb = (int)floor(ye);
    if (steep) { blend(yb, xb, (1 - fpart(ye)) * xg); blend(yb + 1, xb, fpart(ye) * xg); }
    else { blend(xb, yb, (1 - fpart(ye)) * xg); blend(xb, yb + 1, fpart(ye) * xg); }
    for (int x = xa + 1; x < xb; x++, inter += g) {
        int y = (int)floor(inter); double f = fpart(inter);
        if (steep) { blend(y, x, 1 - f); blend(y + 1, x, f); }
        else { blend(x, y, 1 - f); blend(x, y + 1, f); }
    }
}
static void disc(double cx, double cy, double r, double R, double G, double B) {
    cr = R; cg = G; cb = B;
    for (int y = (int)(cy - r - 1); y <= (int)(cy + r + 1); y++)
        for (int x = (int)(cx - r - 1); x <= (int)(cx + r + 1); x++) {
            double d = sqrt((x + 0.5 - cx) * (x + 0.5 - cx) + (y + 0.5 - cy) * (y + 0.5 - cy));
            double a = r + 0.5 - d; if (a > 1) a = 1;
            blend(x, y, a);
        }
}
/* light blue -> dark navy (sequential ramp) */
static const double RAMP[5][3] = {{183, 211, 246}, {109, 167, 236}, {42, 120, 214}, {28, 92, 171}, {13, 54, 107}};
static int RAINBOW;
#define T0 0.10                                 /* Turbo range used: blue ... */
#define T1 0.95                                 /* ... red */
static double clamp01(double v) { return v < 0 ? 0 : v > 1 ? 1 : v; }
static void turbo(double t) {                   /* polynomial approximation of Turbo (Mikhailov, Google 2019) */
    cr = 255 * clamp01(0.13572138 + t * (4.61539260 + t * (-42.66032258 + t * (132.13108234 + t * (-152.94239396 + t * 59.28637943)))));
    cg = 255 * clamp01(0.09140261 + t * (2.19418839 + t * (4.84296658 + t * (-14.18503333 + t * (4.27729857 + t * 2.82956604)))));
    cb = 255 * clamp01(0.10667330 + t * (12.64194608 + t * (-60.58204836 + t * (110.36276771 + t * (-89.90310912 + t * 27.34824973)))));
}
static void ramp(double t) {
    if (t < 0) t = 0; if (t > 1) t = 1;
    if (RAINBOW) { turbo(T0 + (T1 - T0) * t); return; }
    double u = t * 4; int i = (int)u; if (i > 3) i = 3; double f = u - i;
    cr = RAMP[i][0] + (RAMP[i + 1][0] - RAMP[i][0]) * f;
    cg = RAMP[i][1] + (RAMP[i + 1][1] - RAMP[i][1]) * f;
    cb = RAMP[i][2] + (RAMP[i + 1][2] - RAMP[i][2]) * f;
}
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: %s SAMPLES OUT.ppm W N blue|rainbow markers|nomarkers [mx my ...]\n", argv[0]); return 1; }
    W = atoi(argv[3]); double N = strtod(argv[4], NULL);
    RAINBOW = argv[5][0] == 'r';
    int markers = argv[6][0] == 'm';
    FILE *f = fopen(argv[1], "rb"); if (!f) { perror(argv[1]); return 1; }
    fseek(f, 0, SEEK_END); long sz = ftell(f); fseek(f, 0, SEEK_SET);
    size_t n = sz / sizeof(rec_t); rec_t *r = malloc(sz);
    if (fread(r, sizeof(rec_t), n, f) != n) { fprintf(stderr, "short read\n"); return 1; }
    fclose(f);
    double x0 = r[0].x, x1 = x0, y0 = r[0].y, y1 = y0;
    for (size_t i = 1; i < n; i++) {
        if (r[i].x < x0) x0 = r[i].x; if (r[i].x > x1) x1 = r[i].x;
        if (r[i].y < y0) y0 = r[i].y; if (r[i].y > y1) y1 = r[i].y;
    }
    double span = fmax(x1 - x0, y1 - y0), s = W * 0.94 / span;
    double ox = W / 2.0 - s * (x0 + x1) / 2, oy = W / 2.0 + s * (y0 + y1) / 2;   /* y up */
#define PX(v) (ox + s * (v))
#define PY(v) (oy - s * (v))
    img = malloc((size_t)W * W * 3);
    for (size_t i = 0; i < (size_t)W * W * 3; i++) img[i] = 255;
    for (size_t i = 1; i < n; i++) {
        ramp((double)r[i].n / N);
        wu_line(PX(r[i - 1].x), PY(r[i - 1].y), PX(r[i].x), PY(r[i].y));
    }
    double m = W / 1000.0;                                     /* marker scale */
    if (markers) {
    disc(PX(0), PY(0), 7 * m, 255, 255, 255);                  /* start: dark square with white edge */
    cr = 82; cg = 81; cb = 78;
    for (int y = (int)(PY(0) - 5 * m); y <= (int)(PY(0) + 5 * m); y++)
        for (int x = (int)(PX(0) - 5 * m); x <= (int)(PX(0) + 5 * m); x++) blend(x, y, 1);
    disc(PX(r[n - 1].x), PY(r[n - 1].y), 8 * m, 255, 255, 255);   /* end: dark dot with white edge */
    disc(PX(r[n - 1].x), PY(r[n - 1].y), 6 * m, 11, 11, 11);
    for (int a = 7; a + 1 < argc; a += 2) {                    /* markers: orange dot with white ring */
        double mx = strtod(argv[a], NULL), my = strtod(argv[a + 1], NULL);
        disc(PX(mx), PY(my), 9 * m, 255, 255, 255);
        disc(PX(mx), PY(my), 7 * m, 235, 104, 52);
    }
    }
    FILE *o = fopen(argv[2], "wb");
    fprintf(o, "P6\n%d %d\n255\n", W, W);
    fwrite(img, 1, (size_t)W * W * 3, o);
    fclose(o);
    printf("%s: %zu points, bbox x [%.6g, %.6g] y [%.6g, %.6g], scale %.6g units/px; px of origin (%.1f, %.1f); end (%.6g, %.6g)\n",
           argv[2], n, x0, x1, y0, y1, 1 / s, PX(0), PY(0), r[n - 1].x, r[n - 1].y);
    return 0;
}
