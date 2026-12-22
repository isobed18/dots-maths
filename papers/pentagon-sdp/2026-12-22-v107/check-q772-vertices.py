"""E16 q772 exact all-three-positive ratio wall up to 19/10."""
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from math import lcm
a=F(293,500); d=5*a-2
S=range(8); C=6;A=7
V=[]
for i,j in [(-1,-1)]+[(i,-1)for i in range(5)]+[(i,j)for i in range(5)for j in range(5)if i!=j]:
 v=[a]*5+[F(0)]*3
 if i>=0:v[i]=F(0)
 if j>=0:v[j]=2*a-d
 V.append(v)
assert len({tuple(v)for v in V})==26
def inverse(P):
 Q=[r+[F(i==j)for j in S]for i,r in enumerate(P)]
 for i in S:
  t=Q[i][i];assert t>0
  Q[i]=[v/t for v in Q[i]]
  for j in S:
   if i==j:continue
   t=Q[j][i];Q[j]=[v-t*w for v,w in zip(Q[j],Q[i])]
 return [r[8:]for r in Q]
Dcount=0;gap=None
for ww in combinations_with_replacement(tuple(product((F(0),a),repeat=2)),4):
 for e,f,g in product((F(0),a),repeat=3):
  P=[[F(2)*(i==j) for j in S]for i in S]
  for i,(v,w) in enumerate(ww):P[i][A]=P[A][i]=v;P[i][C]=P[C][i]=w
  for (i,j),v in [((4,C),e),((4,5),f),((5,A),g)]:P[i][j]=P[j][i]=v
  R=inverse(P)
  im=[[sum(x*y for x,y in zip(r,v))for r in R]for v in V]
  G=[[sum(x*y for x,y in zip(u,v))for v in im]for u in V]
  assert min(min(row)for row in G)>0
  D=lcm(*(x.denominator for row in G for x in row))
  U=[[int(D*x)for x in row]for row in G]
  for n,m in ((10,19),(19,10)):
   z=min((2*D-U[i][i])*m*m+2*U[i][j]*n*m+(D-U[j][j])*n*n for i,j in product(range(26),repeat=2))
   assert z>0
   t=F(z,D*m*m);gap=t if gap is None else min(t,gap)
   Dcount+=26**2
assert Dcount==378560
print('q772 cap wall',Dcount,gap)
