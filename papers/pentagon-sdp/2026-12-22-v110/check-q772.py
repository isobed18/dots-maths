"""Margins for E16 q772 uniform donor and full residual-wall proof."""
from fractions import Fraction as F
a=F(293,500); d=5*a-2
g=2-a*a/2; h=2-2*a*a-a*a/g
L=2*a*a+a*a/g; K=1+L/h; ell=a*a*K/(2*g)
x=d+2*ell; J=a*x/2
p=2-a*x/2-a**4/(4*g)-a*a/2-J*J/h
assert min(g,h,p-1)>0 and J>a**3/(2*g)>0
assert 2-a-x>0 and 2*ell<min(d,2-d-a)
A=4*a*ell/(p*(2-d-a))
T=a/(1-a); R=5*a/2-1; c=T-a
assert a<A<1<T
beta=(4*a-5*a*a)/2-(a*ell)*(a*d*K/2)/p
C=a*(2-a)/2-(2*a-1)*T
D=2-T-R*R/2
assert min(C,D)>0 and beta-(A-a)*R>C
mixed=D-2*c*R+2*C
all_paid=D/(R*R)-c*c/(2*C)
assert min(mixed,all_paid)>0
print('q772 exact constants',C,D,'mixed margin',mixed,'all-paid margin',all_paid)
