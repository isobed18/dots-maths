#!/usr/bin/env python3
"""Exact scalar guards for the q1797 Schur and D-contact bounds."""
from fractions import Fraction as Q
a=Q(293,500)
delta=2-3*a
assert (2-a)**2 < 2 and delta>0 and 3*a/2<1
z0=2*((2-a*a)/(a*a)-1)/(3*a)-(2-a*a)/a
d_upper=a*a*(Q(5,2)-1/a)/(2-2*a*a+(delta*delta+a*a*delta)*z0/2)
gap=1/a-Q(3,2)-d_upper
assert z0==Q(19162550801,12576878500)
assert gap==Q(12867989295273904303,872817544341843825798)>0
assert 2*(2*a-1)==Q(344,1000)<Q(689,1000)
margin=a*(4-5*a)/2-a*a/(2-a*a)*(1+(2*a-1)/(1-a/2))
assert margin > Q(1,20)
print('D-contact gap:', gap)
print('Pure-C mixed inverse margin:', margin)
