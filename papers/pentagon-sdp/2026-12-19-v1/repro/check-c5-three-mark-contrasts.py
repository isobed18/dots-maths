#!/usr/bin/env python3
"""Exact small contrast margins for three marked pairs in fine C5 cones."""
from fractions import Fraction as F
from itertools import product

A=F(577,985)
assert 0<A<1 and (2-A)**2<2

def squared(p,q,k,r):
    beta=1-F(r,p*q)
    dsum=k*beta-(k-r)
    return (r*beta**2+(k-r)*(beta-1)**2+dsum**2/F(q-k))/(1-F(1,p))

for k,want in ((2,F(361,63)),(3,F(441,40))):
    cases=[(squared(p,q,k,r),p,q,r)
           for p,q in product(range(2,9),repeat=2)
           if p+q<=10 and q>k for r in range(k+1)]
    value,p,q,r=max(cases)
    assert value==want and A*A*value<4
    print(k,len(cases),value,p,q,r)
assert A*A*(F(361,63)+F(9,4))<4  # two arms: star plus one NN
assert 12*(F(24,25)*A)**2<4      # wedge and disjoint in one rectangle
assert (3*A)**2<4                 # four-vertex path, two shores >= 3
print('PASS C5 three-mark contrast margins')
