"""Exact margins in Theorem 1. Requires Python 3, no dependencies."""
from fractions import Fraction as Q

a = Q(293, 500)
d = 2 - 3*a
lo, hi = Q(107, 40), Q(260921, 73250)
ell = a*d*d + (lo-a)*a*d
D = (2*a*a+d*d)**2
assert 3*a < 2 and a < lo < 5*a and hi > lo
assert 2-a*hi/2 > 0
# Two positive alternating-path terms; diagonal of the raw Schur block.
assert ell/4 + ell**3/(16*D) - a*a/2 + Q(17,200) == Q(102030446916429182423,15432099076000000000000000) > 0
assert 2-a*a/2-3*a*a/(2-a*hi/2)-Q(3,4) == Q(42060643,39846500000) > 0
assert 2-a*(4-lo/(2+3*a)) == Q(137399,1879000) > 0
# Supersolution for the lift. First line checks both affine pieces at the kink;
# the second checks the slope beyond it. Below the kink the margin decreases.
k = Q(17,150)
Z = 1/(2*(1-k))
gamma, b = d/4, Q(3,5)
spill = 3*gamma*b*b/8
assert k == Q(17,200)/Q(3,4) and Z == Q(75,133)
assert 2*gamma == d/2 and (d/2-spill)*b-a*k > 0 and d/2-spill > 0
# Core coordinates on the support of the correction, and the isolated D row.
assert (1-b/2-a)/2-Z*gamma*b > 0
assert 1-2*a*Z == Q(451,1330) > 0
print("All exact v36 constants passed.")
