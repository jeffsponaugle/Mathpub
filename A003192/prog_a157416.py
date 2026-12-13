# The PROG entry for A157416 (everything above the line "if __name__"): the
# search of prog_a003192.py, closing a path into a cycle whenever its last
# square is a knight's move from its first and that move crosses nothing.
#   python3 prog_a157416.py 7      prints a(1)..a(7) with times
def a(n):  # depth-first search over all uncrossed knight cycles
    sq = [(r, c) for r in range(n) for c in range(n)]
    mv = [(i, j) for i in range(n*n) for j in range(i)  # the knight moves
          if {abs(sq[i][0]-sq[j][0]), abs(sq[i][1]-sq[j][1])} == {1, 2}]
    def side(a, b, c):  # sign of the turn a -> b -> c
        (ar, ac), (br, bc), (cr, cc) = sq[a], sq[b], sq[c]
        return (br-ar)*(cc-ac) - (bc-ac)*(cr-ar)
    def cross(u, v):  # do the moves u and v cross?
        (a, b), (c, d) = u, v
        return (side(a, b, c)*side(a, b, d) < 0
                and side(c, d, a)*side(c, d, b) < 0)
    bad = [sum(1 << y for y, v in enumerate(mv) if cross(u, v)) for u in mv]
    nbr, idx = [[] for _ in sq], {}
    for x, (i, j) in enumerate(mv):
        nbr[i].append((j, x)); nbr[j].append((i, x)); idx[i, j] = idx[j, i] = x
    def longest(s, i, seen, banned, k):  # longest cycle that closes the path
        # s -> ... -> i of k moves; seen: squares used, banned: the moves that
        # cross a move made
        x = idx.get((i, s))
        best = k + 1 if k > 2 and x is not None and not banned >> x & 1 else 0
        for j, y in nbr[i]:
            if not (seen >> j | banned >> y) & 1:
                best = max(best, longest(s, j, seen | 1 << j, banned | bad[y],
                                         k + 1))
        return best
    return max([0] + [longest(i, i, 1 << i, 0, 0) for i, (r, c) in
                      enumerate(sq) if r <= c <= (n-1)/2])  # up to symmetry

if __name__ == "__main__":
    import sys, time
    for n in range(1, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 7):
        t = time.time()
        print(n, a(n), "%.1f s" % (time.time() - t), flush=True)
