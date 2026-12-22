"""Exact scalar donor inequalities for order-free E16 q1797."""
from fractions import Fraction as F
from math import comb
a=F(293,500)
# In ascending powers of g; after choosing positive denominators.
P=((141812,85849,-121302),(35453,-12599,-36625),(641661,-767074,-350792))
def val(c,g):return sum(x*g**k for k,x in enumerate(c))
def den(i,g):return (250000*(2-g)*(g+2),62500*(2-g)*(g+2),500000*(2-g)*(g+3))[i]
# Identity checks: multiplied differences are polynomials of degree at most 2
# after cancellation; verify by exact coefficient evaluation at three points.
for g in (F(0),a/2,a):
 t=1/(2+g);Q=2+2*t;R=2*a+a*t-1;T=2*a/(2-g);c=T-a
 B=2*a-2*a*a-2*a*a*t-g*a*a/(4-g*g)
 funcs=(B,B-c*R,B-2*c*R+R*R/Q)
 for i,f in enumerate(funcs):assert f*den(i,g)==val(P[i],g)
assert 0<a<2
for i,p in enumerate(P):
 # Polynomial on g=a*s, represented in Bernstein basis over s∈[0,1].
 b=tuple(sum(F(p[j])*a**j*F(comb(k,j),comb(2,j))for j in range(k+1))for k in range(3))
 assert min(b)>0
 print(i,"positive Bernstein coefficients",*b)
