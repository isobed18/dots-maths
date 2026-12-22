"""Exact anisotropic q50 residual shelves, standard library."""
from fractions import Fraction as F
from itertools import product
a,ep,Q0=F(293,500),F(531,1000),F(1507,500)
d=4*a-2
m=4-ep; A=2/(ep*m)
def bank(I):
 return [tuple((a-d*(i==j)) if j in I else F(0) for j in range(5)) for i in(-1,*I)]
B=bank((0,1,2,3)); V=bank((0,1,2,4)); banks=(B,B,V)
def dot(u,v,e):
 return A*sum(x*y for x,y in zip(u[:3],v[:3]))+2/ep*(m*(u[3]*v[3]+u[4]*v[4])-e*(u[3]*v[4]+u[4]*v[3]))/(m*m-e*e)
def minpoly(lo,hi,p,q,r):
 pts=[lo,hi]
 if q>0:
  k=-r/(2*q)
  if lo<k<hi:pts.append(k)
 return min(p+k*(q*k+r) for k in pts)

def positive(k):
 vals=[]
 for i,j,e in product(range(3),range(3),(F(0),a)):
  if i==j:continue
  for u,v in product(banks[i],banks[j]):
   uu,uv,vv=dot(u,u,e),dot(u,v,e),dot(v,v,e)
   vals.append(minpoly(1/k,k,2-uu,1-vv,2*uv))
 assert len(vals)==300
 return min(vals)

def two(lo,E,U,V):
 vals=[]
 for e,r,u,v in product((F(0),a),E,U,V):
  rr,uu,vv=dot(r,r,e),dot(u,u,e),dot(v,v,e)
  ru,rv,uv=dot(r,u,e),dot(r,v,e),dot(u,v,e)
  p=2-rr;assert p>0
  vals.append(minpoly(lo,F(1),p*(2-uu)-ru*ru,p*(2-vv)-rv*rv,2*(p*uv+ru*rv)))
 assert len(vals)==250
 return min(vals)

g=positive(F(15,4))
mixed=two(F(1,3),V,B,B),two(F(3,10),B,V,B),two(F(2,3),B,B,V)
assert g==F(1442417516563,344551626592560)>0
assert min(mixed)>0
print('531-core all-positive min',g,'and mixed mins',mixed)
