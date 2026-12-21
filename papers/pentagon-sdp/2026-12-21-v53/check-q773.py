#!/usr/bin/env python3
"""Exact E13 q773 singleton and B-supported comparator certificate."""
from fractions import Fraction as Q
from itertools import product

A, B, C, D, F = (0, 9, 10), (1, 5, 6), (2, 8), (3,), (4, 7)
groups = (A, B, C, D, F)
E = sorted(tuple(sorted((i, j))) for k in range(5)
           for i in groups[k] for j in groups[(k + 1) % 5])
assert len(E) == len(set(E)) == 25
I = [i for i in range(11) if i not in (6, 10)]
anchor = {i: 6 if i in B else 10 for i in I}
SAME = {(0, 1), (1, 9)}
DIFF = {(0, 1), (5, 9)}
assert SAME <= set(E) and DIFF <= set(E)

def form(mask, cells, depth, pattern=None, df=None):
    """Return 1000 times the corner form on sum=0, B-sum=0."""
    M = [[2000 * (i == j) for j in range(11)] for i in range(11)]
    Cmax = set() if pattern is None else {
        tuple(sorted((2, pattern[0]))), tuple(sorted((8, pattern[1])))}
    for i, j in E:
        edge = (i, j)
        crossing = ((mask >> i) ^ (mask >> j)) & 1
        if df is not None and edge in ((3, 4), (3, 7)):
            assert crossing
            w = df[0 if j == 4 else 1]
        elif crossing or edge in Cmax:
            if edge in Cmax:
                assert not crossing
            w = 586
        elif edge in cells:
            w = -depth
        elif i in C or j in C:
            w = 242
        else:
            w = 0
        M[i][j] = M[j][i] = w
    return [[M[i][j] - M[i][anchor[j]] - M[anchor[i]][j]
             + M[anchor[i]][anchor[j]] for j in I] for i in I]

def pivots(M):
    """Strict Sylvester test by symmetric fraction-free elimination."""
    old, best = 1, None
    for j in range(len(M)):
        p = M[j][j]
        if p <= 0:
            return None
        value = Q(p, 1000 * old)
        best = value if best is None else min(value, best)
        for k in range(j + 1, len(M)):
            for l in range(k, len(M)):
                r, rem = divmod(p*M[k][l] - M[k][j]*M[l][j], old)
                assert rem == 0
                M[k][l] = M[l][k] = r
        old = p
    return best

a = Q(293, 500)
assert 2-a > 0 and (2-a)**2 < 2  # a > 2-sqrt(2)
rho = 1 / (2 - 5*a*a/2)
b = 2 - a*a
g = b - rho*a**4
cc = 2 - 3*a - Q(3, 2)*rho*a**4
ac = a*(4-6*a)/2 - a/2*(2*a*a*(1/g-1/b) + 5*rho*a**4/g)
assert 4 > 7*a*a and b > a and g > 0
assert 2*a - 2*a*a >= a*a and 1-a/2 > 0
assert cc == Q(12420525097, 142688750000) > 0
assert a*((2-3*a)-a**3/(2-a*a)) == Q(3656422301,51768875000) > 0
assert ac == Q(833092745017887638909, 22947967382838713250000) > Q(1, 30)

qb = (2-a)/4
delta = 2-3*a
d = 1/a-Q(3, 2)
assert 3*qb > 1 and delta == Q(242, 1000) and d > 0
assert (2*a-1)/qb == Q(344, 707) < Q(490, 1000)
assert (2*a-1-Q(2, 5)*qb)/(a*d/2) == Q(306, 605) < Q(506, 1000)
assert 2-2*a == a+delta and Q(506, 1000) < a

same, diff = ([pivots(form(s, c, 490)) for s in range(1024)]
              for c in (SAME, DIFF))
assert [i for i, x in enumerate(same) if x is None] == [500]
assert all(x is not None for x in diff)
assert min(diff) == Q(485989127313, 2244179201840)
p = []
for depth, df in ((400, (586, 586)), (490, (506, 0)), (490, (0, 506))):
    vals = [pivots(form(500, SAME, depth, c, df))
            for c in product((5, 6), repeat=2)]
    assert all(v is not None for v in vals)
    p.append(min(vals))
assert p == [Q(1030659167371, 11535173408357),
             Q(2668270974662862244, 5141951769908881381),
             Q(2668270974662862244, 5141951769908881381)]

print("singleton CC, AC:", cc, ac)
print("same-B 1023+12 checks (base floor):", min(x for x in same if x is not None))
print("different-B 1024 checks (floor):", min(diff))
print("same-B mask500 patched floors:", *p)
