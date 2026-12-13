// echobound.c -- sharpened echo bound for A400000 from known initial terms.
// If a(n) = G is a record and a(m)*i <= (G-1)*(i-m) for all 1 <= m < i <= L, then a(n+i) = a(i)+1 for i = 1..L.
// Gmin(L) = 1 + max_{1<=m<i<=L} ceil(a(m)*i/(i-m)) is the smallest record height for which this proves echo length L.
#include <stdio.h>
#include <stdlib.h>
typedef long long ll;
int main(int argc, char **argv) {
    static ll a[20001]; ll n, v, N = 0;
    FILE *f = fopen(argv[1], "r");
    while (fscanf(f, "%lld %lld", &n, &v) == 2) if (n >= 1 && n <= 20000) { a[n] = v; if (n > N) N = n; }
    static ll Gmin[20001]; ll run = 1; int bm = 0, bi = 0;
    Gmin[1] = 1;
    for (ll i = 2; i <= N; i++) {
        ll need = 0; int am = 0;
        for (ll m = 1; m < i; m++) { ll q = (a[m] * i + (i - m) - 1) / (i - m); if (q > need) { need = q; am = (int)m; } }
        if (need + 1 > run) { run = need + 1; bm = am; bi = (int)i; printf("L >= %5lld needs G >= %8lld   (binding: m=%d a(m)=%lld at i=%d; Sigrist k(k-1)=%lld)\n", i, run, bm, a[bm], bi, i * (i - 1)); }
        Gmin[i] = run;
    }
    ll Gs[] = {296961, 309063, 202828, 141451, 141203, 127709, 127646, 114443, 114091, 113398};
    for (int k = 0; k < 10; k++) {
        ll G = Gs[k], L = 1; while (L < N && Gmin[L + 1] <= G) L++;
        ll s = 1; while ((s + 1) * s <= G) s++;
        printf("G = %6lld: Sigrist k = %lld, sharpened L = %lld\n", G, s, L);
    }
    return 0;
}
