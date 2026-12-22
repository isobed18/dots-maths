#!/usr/bin/env python3
"""Exact scalar margins for the A-mark exclusion with Q absent."""
from fractions import Fraction as F
a=F(293,500); D=2-a*a; beta=2-2*a
assert 3*a/2<1 and 9*a*a/4<1
k=3*a/(2-3*a*a)
assert k==F(439500,242453)
L=D-a*k
assert L==F(36025402403,60613250000)>0
slope=1-(a+a*a*k)/L
# beta<1, so the quadratic term -(beta-1)*d^2/L is nonnegative.
assert 0<beta<1
margin=beta*D-a+min(F(0),slope*a*a)
assert margin==F(970076998349116321,2251587650187500000)>0
print("q2049 and A-mark scalar exclusion:",margin)
