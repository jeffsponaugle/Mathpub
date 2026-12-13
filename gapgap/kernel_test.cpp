// kernel_test.cpp -- checks the SIMD kernels against their scalar definitions.
// Needs no libraries, so it can be built for another architecture (e.g. x86-64 under Rosetta):
//     c++ -O2 -std=c++17 -arch x86_64 -mavx2 kernel_test.cpp -o kernel_test_x86 && ./kernel_test_x86

#include <cstdio>

#include "kernels.h"

int main() {
    const char* bad = kernel_selftest(20261205, 200000);
    if (bad) {
        printf("kernels (%s): FAIL in %s\n", kernel_backend(), bad);
        return 1;
    }
    printf("kernels (%s): ok\n", kernel_backend());
    return 0;
}
