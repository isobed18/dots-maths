"""Exact sections of the cone spanned by certified q50 residual directions."""
from fractions import Fraction as F
from itertools import product
from math import gcd
from functools import reduce
positive = [tuple(r) for r in product((4,15), repeat=3) if min(r)<max(r)]
boundary = [(1,3,0),(3,1,0),(0,10,3),(0,2,3),(10,0,3),(2,0,3)]
def h(extra):
 rays=positive+boundary+extra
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
 return H,N
E=[(2,7,0),(7,2,0),(0,7,11),(7,0,11)]
lower=[(0,4,1),(4,0,1)]
allH,allN=h(E+lower)
lowH,lowN=h([E[0],lower[0]])
highH,highN=h([E[0],E[2],E[3],lower[0]])
assert allH==[(0,7,11),(4,4,15),(7,0,11),(4,0,1),(7,2,0),(2,7,0),(0,4,1)]
orth={(1,0,0),(0,1,0),(0,0,1)}
up={(61,44,-28),(44,61,-28)}
assert set(allN)==orth|up|{(7,-2,8),(-2,7,8)}
lower={(7,-2,8),(-3,9,10)}
assert set(lowN)==orth|lower|{(9,6,-4),(6,9,-4)}
assert set(highN)==orth|lower|up
print('guarded q50 cone: 7 rays, all four non-coordinate facets and both local hulls verified')
