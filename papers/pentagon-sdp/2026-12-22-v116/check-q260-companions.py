"""E16 q260 right-full pair elimination: v110 geometry-only C-C inverse margin."""
from fractions import Fraction as F
a=F(293,500); d=5*a-2
g=2-a*a/2;h=2-2*a*a-a*a/g;L=2*a*a+a*a/g
J=1+L/h; ell=a*a*J/(2*g)
x=d+2*ell
p=2-a*x/2-a**4/(4*g)-a*a/2-(a*x/2)**2/h
assert h>0 and p>1 and a*x/2>=a**3/(2*g) and 2*ell<d
beta=(4*a-5*a*a)/2-a*a*ell*d*J/(2*p)
assert beta>0
print('uniform geometric C/C inverse pairing margin',beta)
