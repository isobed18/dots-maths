"""Exact scalar donor inequalities for order-free E16 q1796."""
from fractions import Fraction as F
a=F(293,500);d=5*a-2;k0=2-a*a/2
xs=d+a*a/k0;D0=(2-a*xs/2)*k0-a*a
assert 0<d<xs<2-a
assert a*a/k0<2-d-a and D0>0
A=2*a**3/(D0*(2-d-a));T=a/(1-a/2)
assert 0<A<T and T>a
D1=(2-2*a*a)*k0-a*a
assert D1>0
beta=(4*a-5*a*a)/2-2*a**5/D1
Rmax=5*a/2-1
gap=beta-2*(T-a)*Rmax
assert gap>0
print("strict donor margins",D0,D1,A,T,beta,gap)
