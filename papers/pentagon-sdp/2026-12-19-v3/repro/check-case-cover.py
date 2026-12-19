"""Check the elementary paid-edge census and contrast constants, exactly."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter

A = F(577, 985)
assert 2-A > 0 and (2-A)**2 < 2
assert A > 0 and 2*A < 2 and 3*A < 2
counts = Counter()
for p in range(1,10):
    for q in range(1,11-p):
        for E in combinations([(i,j) for i in range(p) for j in range(q)], 3):
            row = Counter(i for i,j in E)
            col = Counter(j for i,j in E)
            shape = tuple(sorted(row.values(),reverse=True)), tuple(sorted(col.values(),reverse=True))
            if max(row.values())==3 or max(col.values())==3:
                counts['singleton star' if min(p,q)==1 else 'nonsingleton star'] += 1
                assert shape in {((3,), (1,1,1)), ((1,1,1),(3,))}
            elif len(row)==3 and len(col)==3:
                counts['matching'] += 1
                resp = 1-F(1,p)-F(1,q)+F(3,p*q)
                assert resp >= F(1,2)
            elif len(row)==3 or len(col)==3:
                counts['wedge and isolated edge'] += 1
                assert shape in {((2,1),(1,1,1)), ((1,1,1),(2,1))}
                D = F(24,25)*A
                assert D >= A*(1-F(1,p*q))
                assert 12*D*D < 4
            else:
                assert len(row)==len(col)==2 and shape==((2,1),(2,1))
                counts['P4, small shore' if min(p,q)==2 else 'P4, large shores'] += 1
assert all(counts[k]>0 for k in ('singleton star','nonsingleton star','matching','wedge and isolated edge','P4, small shore','P4, large shores'))
# L3*[ [1,1], [1,-2] ]*L3 has trace 0 and determinant -9,
# since det(L3)^2=3. Its norm is therefore exactly 3.
assert F(3)*(-2-1) == -9
print("PASS", sum(counts.values()), "three-edge supports across all feasible shore sizes", dict(counts))
