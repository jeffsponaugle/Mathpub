"""Independent check of the winding sequence: accumulate the angle swept by the
position vector step by step (float atan2), starting at (0, 1) after step 1.
Usage: winding_check.py N"""
import sys, math
N = int(float(sys.argv[1]))
sv = bytearray([1]) * (N + 1); sv[0] = sv[1] = 0
for i in range(2, int(N ** 0.5) + 1):
    if sv[i]: sv[i * i::i] = bytearray(len(range(i * i, N + 1, i)))
D = [(0, 1), (1, 0), (0, -1), (-1, 0)]
x, y, h, th, k, out = 0, 1, 0, 0.0, 1, []
for n in range(2, N + 1):
    if sv[n]: h = (h + 1) % 4
    nx, ny = x + D[h][0] * n, y + D[h][1] * n
    dth = math.atan2(ny, nx) - math.atan2(y, x)          # a straight step not through 0 sweeps < pi
    if dth > math.pi: dth -= 2 * math.pi
    if dth < -math.pi: dth += 2 * math.pi
    th += dth; x, y = nx, ny
    while -th >= 2 * math.pi * k - 1e-9: out.append(n); k += 1
print("first step completing k clockwise turns:", out, " net turns at N:", round(-th / (2 * math.pi), 3))
