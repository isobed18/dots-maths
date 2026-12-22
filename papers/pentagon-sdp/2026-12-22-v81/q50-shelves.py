"""Exact anisotropic q50 residual shelves, standard library."""
from fractions import Fraction as F
from itertools import product
a,ep,Q0=F(293,500),F(439,1000),F(1507,500)
W=(2+4*a)*(4-Q0); d=4*a-2
assert 7*a<W<8*a and (2-ep)**2-(7*a*a+(W-7*a)**2)==F(1896221,15625000000)>0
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
k=F(17,6)
pos=[]
for i,j,e in product(range(3),range(3),(F(0),a)):
 if i==j:continue
 for u,v in product(banks[i],banks[j]):
  uu,uv,vv=dot(u,u,e),dot(u,v,e),dot(v,v,e)
  pos.append(minpoly(1/k,k,2-uu,1-vv,2*uv))
assert len(pos)==300 and min(pos)==F(68095013659,21040015733100)>0
def two(lo,E,U,V):
 mm=[]
 for e,r,u,v in product((F(0),a),E,U,V):
  rr,uu,vv=dot(r,r,e),dot(u,u,e),dot(v,v,e)
  ru,rv,uv=dot(r,u,e),dot(r,v,e),dot(u,v,e)
  p=2-rr;assert p>0
  mm.append(minpoly(lo,F(1),p*(2-uu)-ru*ru,p*(2-vv)-rv*rv,2*(p*uv+ru*rv)))
 assert len(mm)==250
 return min(mm)
mixed=(two(F(3,5),V,B,B),two(F(1,2),B,V,B),two(F(99,100),B,B,V))
assert mixed==(F(826510082693768072,16750257514234869625),F(24489465703,814613743947),F(12500912424860326377,1675025751423486962500))
assert min(mixed)>0
print('q50 all-positive max/min',k,'300 margins, min',min(pos))
print('q50 two-positive, 250 each: F exact, B exact/F smaller, B exact/B smaller:',mixed)
