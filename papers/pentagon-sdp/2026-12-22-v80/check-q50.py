"""Rational checks for the balanced and zero-residual E32 q50 conclusions."""
from fractions import Fraction as F
a, eps, Q0 = F(293,500), F(439,1000), F(1507,500)
d=2-3*a
w=(2+4*a)*(4-Q0)
assert 7*a<w<8*a
cut=7*a*a+(w-7*a)**2
assert (2-eps)**2-cut==F(1896221,15625000000)>0
assert eps-3*d*d-a*a<0 and eps-4*a*a<0
margins=[]
for s in (F(5,6),F(1),F(6,5)):
 v=2*eps*(1+s*s/2)-3*max(a*s-d,a-d*s)**2-a*a*(1+s*s)
 margins.append(v)
assert margins==[F(236789,1500000),F(172,625),F(53371,1562500)]
print('q50 cut gap',(2-eps)**2-cut,'balanced quadratic endpoint margins',margins)
