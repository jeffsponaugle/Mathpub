# All odd-x slices of sigma(x) = 3x + c, x <= 10^E, one per line "3 c 10^E Q S":
#   v3(x) = b <= 30: Q = 3^b 5^e, S = 30 (x = Q*y, gcd(y, 30) = 1); b > 30: Q = 3^b, S = 6.
# Together they cover every odd x <= 10^E exactly once (as maxale/genq.py, without grouping).
import sys
c, E = int(sys.argv[1]), int(sys.argv[2]); U = 10**E
b = 0
while 3**b <= U:
    if b <= 30:
        e = 0
        while 3**b * 5**e <= U:
            print(f"3 {c} 10^{E} {3**b * 5**e} 30"); e += 1
    else:
        print(f"3 {c} 10^{E} {3**b} 6")
    b += 1
