"""Exact sections of the cone spanned by certified q50 residual directions."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from functools import reduce
from operator import mul
positive = [tuple(r) for r in product((4,15), repeat=3) if min(r)<max(r)]
boundary = [(1,3,0),(3,1,0),(0,10,3),(0,2,3),(10,0,3),(2,0,3)]
rays=positive+boundary
d={tuple(F(x,sum(r)) for x in r[:2]):r for r in rays}
p=sorted(d)
def det(a,b,c):
 return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])
def chain(pp):
 h=[]
 for x in pp:
  while len(h)>1 and det(h[-2],h[-1],x)<=0:h.pop()
  h.append(x)
 return h[:-1]
H=[d[x] for x in chain(p)+chain(p[::-1])]
def cross(x,y):
 u=tuple(x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3))
 g=reduce(gcd,u)
 return tuple(v//g for v in u)
N=[cross(x,y) for x,y in zip(H,H[1:]+H[:1])]
assert all(sum(a*b for a,b in zip(n,r))>=0 for n,r in product(N,rays))
print(H)
print(N)
