# The PROG entry for A003192 (everything above the line "if __name__"): a plain
# depth-first search over all uncrossed knight's paths.  Tested against
# a(1)-a(8) (a(8) = 35 took 45 minutes) and against Knuth's m X n table for
# all boards up to 7 X 7.
#   python3 prog_a003192.py 7      prints a(1)..a(7) with times
def a(n):  # depth-first search over all uncrossed paths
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
    nbr = [[] for _ in sq]
    for x, (i, j) in enumerate(mv):
        nbr[i].append((j, x)); nbr[j].append((i, x))
    def longest(i, seen, banned):  # seen: squares used, banned: the moves
        # that cross a move made; returns the most moves that can follow i
        return max((1 + longest(j, seen | 1 << j, banned | bad[x])
                    for j, x in nbr[i] if not (seen >> j | banned >> x) & 1),
                   default=0)
    return max((longest(i, 1 << i, 0) for i, (r, c) in enumerate(sq)
                if r <= c <= (n-1)/2), default=0)  # starts up to symmetry

if __name__ == "__main__":
    import sys, time
    for n in range(1, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 8):
        t = time.time()
        print(n, a(n), "%.1f s" % (time.time() - t), flush=True)
