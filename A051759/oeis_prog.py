def a(n):  # exhaustive search; about a minute for n = 8
    L = 6*n - 2  # rows, columns and diagonals
    N = 2*(L//5)  # A051756(n) (this bound is attained for n <= 100)
    s = L - 5*N//2  # number of empty lines: 3*N = 8*N - 2*(L - s)
    cells = [(r, c) for r in range(n) for c in range(n)]
    ln = [(r, n+c, 3*n-1+r-c, 4*n-1+r+c) for r, c in cells]
    end = {l: i for i, ls in enumerate(ln) for l in ls}  # last cell of line
    # last[l]: last queen placed on line l; deg[q]: queens q attacks so far;
    # opn[q]: lines on which q is still last and which have cells to come
    last, deg, opn, Q, sols = [-1]*L, [], [], [], set()
    sym = [lambda r, c: (r, c), lambda r, c: (c, n-1-r),
           lambda r, c: (n-1-r, n-1-c), lambda r, c: (n-1-c, r),
           lambda r, c: (r, n-1-c), lambda r, c: (n-1-r, c),
           lambda r, c: (c, r), lambda r, c: (n-1-c, n-1-r)]
    def go(i, empty):
        if i == n*n:
            if len(Q) == N:
                sols.add(min(tuple(sorted(f(*q) for q in Q)) for f in sym))
            return
        ls = ln[i]
        nb = [last[l] for l in ls if last[l] >= 0]
        if len(Q) < N and len(nb) <= 3 and all(deg[p] < 3 for p in nb):
            saved = [last[l] for l in ls]  # put a queen on cell i
            for p in nb:
                deg[p] += 1; opn[p] -= 1
            Q.append(cells[i]); deg.append(len(nb))
            opn.append(sum(end[l] > i for l in ls))
            for l in ls:
                last[l] = len(Q) - 1
            if deg[-1] + opn[-1] >= 3:
                go(i+1, empty)
            for l, v in zip(ls, saved):
                last[l] = v
            Q.pop(); deg.pop(); opn.pop()
            for p in nb:
                deg[p] -= 1; opn[p] += 1
        closing = [l for l in ls if end[l] == i]  # leave cell i empty
        e = empty + sum(last[l] < 0 for l in closing)
        ps = [last[l] for l in closing if last[l] >= 0]
        for p in ps:
            opn[p] -= 1
        if e <= s and all(deg[p] + opn[p] >= 3 for p in ps):
            go(i+1, e)
        for p in ps:
            opn[p] += 1
    go(0, 0)
    return len(sols)
print([a(n) for n in range(2, 9)])
