// brute force: list n <= N with a*sigma(n) = b*n + c, for many (a,b,c) read from stdin
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstdint>
int main(int argc, char** argv) {
    long N = atol(argv[1]);
    std::vector<uint64_t> s(N + 1, 0);
    for (long d = 1; d <= N; d++) for (long m = d; m <= N; m += d) s[m] += d;
    long a, b, c;
    while (scanf("%ld %ld %ld", &a, &b, &c) == 3) {
        printf("%ld %ld %ld:", a, b, c);
        for (long n = 1; n <= N; n++) if ((__int128)a * s[n] == (__int128)b * n + c) printf(" %ld", n);
        printf("\n");
    }
}
