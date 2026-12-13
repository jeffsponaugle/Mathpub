def A140595_list(N):  # a(0..N-1)
    def s(n):  # A396771(n), second-smallest non-divisor of n
        k = c = 0
        while c < 2:
            k += 1
            c += n % k > 0
        return k
    X = N + 2000
    f = [0] + [n + s(n) for n in range(1, X + 1)]
    row, key = [0]*(X + 1), {}
    for m in range(1, N + 8):
        if row[m]: continue
        x = last = m
        while x <= X and not row[x]:
            row[x], last, x = m, x, f[x]
        key[m] = () if m == 1 else key[row[x]] + ((x, -last),)
    return [n for k in range(N//4 + 1) for n in
            sorted(range(max(1, 4*k), 4*k + 4), key=lambda n: key[row[n]])][:N]
print(A140595_list(60))
