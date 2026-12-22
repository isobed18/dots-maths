"""A physical point strictly beyond the all-positive ratio shelf."""
from fractions import Fraction as F
from itertools import product
r=tuple(F(i,100) for i in (8,1,2))
a,c,f=r
u=tuple((1+x)/2 for x in r)
assert all(x>0 and (2-x)**2>2 for x in u)
assert max(r)/min(r)==8>F(15,4)
assert 4*f<min(9*a+6*c,6*a+9*c)
assert 3*a<9*c+10*f and 3*c<9*a+10*f
# P=2I. Each calibrated cross column has four entries 1/2, so
# the PSD debit V'ᵀP⁻¹V' has trace 3/2 and the exterior Schur is PD.
trace=3*4*F(1,2)**3
assert trace==F(3,2)<2
# The exact q has eight coordinates equal to 1/2, three equal to 0.
# V calibrated has pressure 1; genuine columns have pressures 1+r_i.
assert all(4*x*F(1,2)==1+y for x,y in zip(u,r))
print('q50 cone-only physical control',r,'ratio',max(r)/min(r),'calibrated debit trace',trace)
