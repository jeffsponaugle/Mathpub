"""usage: gen_job.py c U
Prints the sle job lines "k c U Q 2" for k in (2, 3, 4, 1, 5, 6, 7) and Q = 2^m for every 2^m <= U:
the layout of atom1's slices.sh, used by every job file here."""
import sys

c, U = int(sys.argv[1]), int(sys.argv[2])
for k in (2, 3, 4, 1, 5, 6, 7):
    m = 0
    while 2**m <= U:
        print(k, c, U, 2**m, 2)
        m += 1
