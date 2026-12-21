#!/usr/bin/env python3
"""Strict convexity on the common omission face in the E10 witness merge."""
from fractions import Fraction as F

rows = (242, 773, 1130, 404, 1545, 773, 773, 1545, 1130, 242, 404)
omitted = {1, 3, 5}  # Two B sites and one D site.
live = [i for i in range(11) if i not in omitted]
n, a = len(live), F(293, 500)
pivots = []
for s in range(1 << (n-1)):  # Overall sign inversion gives the other half.
    A = [[F(2) if k == l else
          (a if ((rows[v] >> w) & 1) and (((s >> k) ^ (s >> l)) & 1) else F(0))
          for l, w in enumerate(live)] for k, v in enumerate(live)]
    for k in range(n):
        p = A[k][k]
        assert p > 0
        pivots.append(p)
        for i in range(k+1, n):
            for j in range(i, n):
                A[j][i] -= A[j][k]*A[i][k]/p
assert min(pivots) == F(72227754005, 67983300801)
print("128 sign cuts positive; minimum LDL pivot:", min(pivots))
