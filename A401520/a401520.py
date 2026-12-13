from itertools import count
def A401520_row(n):
    # Lexicographically earliest decreasing n-tuple Q of positive integers such that
    # for every subset S of Q there is a multiset M of positive integers whose
    # nonempty sub-multiset sums meet Q exactly in S.
    # Only sums <= max(Q) matter, so enumerate all subset-sum sets truncated to [0,m].
    for m in count(n):
        full, seen, st = (1 << (m+1))-1, {1}, [1]
        while st:
            s = st.pop()
            for x in range(1, m+1):
                t = (s | (s << x)) & full
                if t not in seen: seen.add(t); st.append(t)
        C = list(seen)
        def shattered(Q):
            qb = sum(1 << q for q in Q)
            return len({c & qb for c in C}) == 1 << len(Q)
        def dfs(Q):
            if len(Q) == n: return Q
            for a in range(n-len(Q), Q[-1]):
                if shattered(Q+[a]) and (r := dfs(Q+[a])): return r
        if r := dfs([m]): return r
print([t for n in range(1, 11) for t in A401520_row(n)])
