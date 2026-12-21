#!/usr/bin/env python3
"""Exact sign-cut check for the BBD sector of the eleven-site E10 link."""
from fractions import Fraction as F
from itertools import product

a = F(293, 500)
delta = 2 - 3*a
zero, two = F(0), F(2)
# Core order: A, F, live D, C. The final two coordinates are aggregate B and omitted D.
edges = ((0, 2), (0, 3), (1, 2), (1, 3), (2, 4), (3, 4), (4, 5), (4, 6))
U, V = (0, 1, 5, 6), (2, 3, 5, 6)

def pivot(w, mask):
    M = [[two if i == j else zero for j in range(9)] for i in range(9)]
    M[7][7] = F(1)
    for z, (i, j) in zip(w, edges):
        M[i][j] = M[j][i] = z
    for j, neighbors in ((7, U), (8, V)):
        for i in neighbors:
            M[i][j] = M[j][i] = a if (mask >> i) & 1 else delta
    minimum = two
    for i in range(9):
        p = M[i][i]
        minimum = min(minimum, p)
        if p <= 0:
            return minimum
        for j in range(i+1, 9):
            for k in range(j, 9):
                M[k][j] -= M[k][i]*M[j][i]/p
    return minimum

def dot(u, v):
    return sum(x*y for x, y in zip(u, v))

def clipped_vertices():
    c = (-a/2,)*4 + (F(1),)*4
    for w in product((zero, a), repeat=8):
        if dot(c, w) <= two:
            yield w
    for i in range(8):
        for w in product((zero, a), repeat=7):
            z = (two-dot(c, w[:i]+(zero,)+w[i:]))/c[i]
            if 0 < z < a:
                yield w[:i]+(z,)+w[i:]

bad, minima = [], []
for mask in range(128):
    w = tuple(a if ((mask >> i) ^ (mask >> j)) & 1 else zero for i, j in edges)
    val = pivot(w, mask)
    (bad if val <= 0 else minima).append(mask if val <= 0 else val)
assert bad == [111] and len(minima) == 127
pts = list(clipped_vertices())
assert len(pts) == len(set(pts)) == 301
strict = F(4244453204, 67983300801)
assert min(minima) == min(pivot(w, bad[0]) for w in pts) == strict > 0
print("127 sign cuts and 301 clipped vertices positive; minimum LDL pivot:", strict)
