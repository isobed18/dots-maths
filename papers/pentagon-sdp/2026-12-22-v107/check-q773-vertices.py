"""E16 q773 exact cap-vertex walls. Coordinates B four, D, F."""
from fractions import Fraction as F
from itertools import product
from math import lcm
a=F(293,500); d=5*a-2
def bank(k):
 axes=(0,1,2,3,k);out=[]
 for i,j in [(-1,-1)]+[(i,-1)for i in range(5)]+[(i,j)for i in range(5)for j in range(5)if i!=j]:
  v=[F(0)]*6
  for t in axes:v[t]=a
  if i>=0:v[axes[i]]=F(0)
  if j>=0:v[axes[j]]=2*a-d
  out.append(v)
 assert len({tuple(v)for v in out})==26
 return out
V=bank(4)+bank(5); C=range(26);A=range(26,52)
tests=[([C,C],F(2),F(2),F(2,3)),([A,C],F(2),F(2),F(2,3)),([C,A],F(2),F(2),F(2,3)),([C,C],F(2),F(1),F(1)),([A,C],F(2),F(1),F(1)),([C,A],F(2),F(1),F(1))]
calc=[([C,C,A],F(19,10)),([C,C,C],F(41,40)),([A,C,C],F(41,40)),([C,A,C],F(41,40))]
mins=[None]*10
count=[0]*10
for k,e,w in product(range(5),(F(0),a),(F(0),a)):
 g=2-e*e/2; h=2-k*a*a/2-w*w/g
 assert min(g,h)>0
 v4=[u[4]-e*u[5]/2 for u in V]
 t=[a*sum(u[:k])/2+w*x/g for u,x in zip(V,v4)]
 G=[[sum(V[i][j]*V[l][j] for j in range(4))/2+V[i][5]*V[l][5]/2+v4[i]*v4[l]/g+t[i]*t[l]/h for l in range(52)]for i in range(52)]
 assert all(gij>0 for row in G for gij in row)
 D=lcm(*(x.denominator for row in G for x in row))
 U=[[int(D*x)for x in row]for row in G]
 for ix,((X,Y),L,d0,d2) in enumerate(tests):
  c=0; best=None
  for i,j in product(X,Y):
   for s in (1/L,L):
    n,m=s.numerator,s.denominator
    val=(3*d0*D-3*U[i][i])*m*m+6*U[i][j]*n*m+(3*d2*D-3*U[j][j])*n*n
    assert val>0
    best=F(val,3*D*m*m) if best is None else min(best,F(val,3*D*m*m)); c+=1
  mins[ix]=best if mins[ix] is None else min(mins[ix],best);count[ix]+=c
 for ix,((X,Y,Z),L) in enumerate(calc,6):
  c=0; best=None
  for i,j,l in product(X,Y,Z):
   p=2*D-U[l][l]
   assert p>0
   for s in (1/L,L):
    n,m=s.numerator,s.denominator
    val=p*((2*D-U[i][i])*m*m+2*U[i][j]*n*m+(D-U[j][j])*n*n)-(U[l][j]*n-U[l][i]*m)**2
    assert val>0
    t0=F(val,p*D*m*m)
    best=t0 if best is None else min(best,t0); c+=1
  mins[ix]=best if mins[ix] is None else min(mins[ix],best);count[ix]+=c
for i,(n,v) in enumerate(zip(count,mins)):print('E16 q773 cap wall',i,n,v)
