"""Exact q50 inverse pairing / appended-core bounds."""
from fractions import Fraction as F
a, ep = F(293,500), F(439,1000)
d, s = 2-3*a, 4*a-2
W=F(267699,62500)
sqrt2=F(283,200)
assert sqrt2*sqrt2>2
# At most 3 bridge rows B_live,F_live,F_live and singleton C,D.
mixed=d*(2-a)-3*d*d/2-a**3/4-(3*(a*(a+s))**2+2*a**4)/(16*ep)
same=F(1,4)-s*s/(2*ep)
assert mixed>0 and same>0
gB=2*a*a+a*a*((4*a)**2+(3*a)**2+(W-7*a)**2)/(2*ep*(4-sqrt2*a-ep))
gF=2*a*a+a*a*((4*a)**2+(W-4*a)**2)/(2*ep*(4-a-ep))
assert 7*a<W<8*a and gB<2 and gF<2
print('q50 inverse pair floors same, mixed',same,mixed)
print('q50 strict exterior self ceilings B,F',gB,gF)
