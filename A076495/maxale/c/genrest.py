# The slices of a(n)'s search that genk3.py leaves out, one per line "k c 10^E Q S":
#   k = 2, all x (Q = 1, S = 1); k = 3, even x (Q = 2^m, S = 2, m >= 1); k = 1 and 4..16, all x.
# With genk3.py (k = 3, odd x) they cover sigma(x) = k*x + c for every x <= 10^E and k = 1..16.
import sys
c, E = int(sys.argv[1]), int(sys.argv[2]); U = 10**E
print(f"2 {c} 10^{E} 1 1")
m = 1
while 2**m <= U:
    print(f"3 {c} 10^{E} {2**m} 2"); m += 1
for k in [1] + list(range(4, 17)):
    print(f"{k} {c} 10^{E} 1 1")
