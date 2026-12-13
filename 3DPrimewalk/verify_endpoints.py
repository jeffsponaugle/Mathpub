"""Independent check of the repeated endpoints found by endpoints.c (cycle R,D): primes in (n, m] by Miller-Rabin, pi(n) from the
primesieve CLI, displacement = sum over k in (n, m] of k * D[pi(k) mod 6] must be 0."""
import subprocess, sys
D = [(0, 1, 0), (1, 0, 0), (0, 0, -1), (0, -1, 0), (-1, 0, 0), (0, 0, 1)]
def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):   # deterministic below 3.3e24
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True
for n, m in [(1771137372, 1771137516), (3955731192, 3955731336), (7520103102, 7520103246)]:
    pi = int(subprocess.run(['primesieve', '1', str(n), '--count', '-q'], capture_output=True, text=True).stdout.split()[0])
    disp = [0, 0, 0]
    primes = []
    for k in range(n + 1, m + 1):
        if is_prime(k): pi += 1; primes.append(k)
        h = D[pi % 6]
        for i in range(3): disp[i] += h[i] * k
    gaps = [b - a for a, b in zip(primes, primes[1:])]
    print(f"P({n}) vs P({m}): displacement {tuple(disp)}; primes in between {len(primes)}, gaps {gaps}")
