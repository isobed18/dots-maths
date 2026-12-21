#!/usr/bin/env python3
"""Exact rational checks for the E32 B-triple plus singleton comparison."""
from fractions import Fraction as F

a = F(293, 500)
floor = F(917, 1000)
synthetic = F(49, 100)
width = 4*a - 2
p0 = 1/a - F(3, 2)
assert (2-a)**2 < 2 and a < F(2, 3)
assert 0 < p0 < F(1, 2)
assert (2-floor)**2 > 2*a

# Two columns from B and one from D: raw principal strict positivity.
b = 3*a*a/(2-a) + a*a/2
c = a*a/(2-a)
det = (2-2*b)*(2-b) - 2*c*c
assert a*a/2 < c
assert b < F(901, 1000) and c < F(243, 1000) and det > 0

# Convex function on [p0,1/2], used for one exterior synthetic bank.
def budget(p):
    return (2*a-1)/p - a + 2*a*p

ends = tuple(map(budget, (p0, F(1, 2))))
assert 2*a-1 > 0 and max(ends) < synthetic
assert width == F(43, 125)
contrast = (2*width**2 + 3*a*a + synthetic**2)/floor
contrast += (F(2, 3)*width**2 + a*a)/2
assert contrast == F(72881933, 39300000) < 2

print(f"principal determinant lower bound: {det}")
print(f"synthetic cap endpoint bounds: {ends[0]}, {ends[1]}")
print(f"B-contrast plus D energy upper bound: {contrast} < 2")
