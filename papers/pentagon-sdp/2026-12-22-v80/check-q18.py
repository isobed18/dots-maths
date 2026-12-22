"""Exact E32 q18 opposing-section shelf and an actual physical control."""
from fractions import Fraction as F
from itertools import product

a, q0, beta, eps, w = F(293,500), F(1507,500), F(1,4), F(453,1000), F(409,100)
s=4*a-2
t=(1-3*a/2)/(2+a-3*a*a/2)
Q=3+2*(1-3*a/2)*t
assert Q>q0 and 0<s<a and (2-a)**2<2 and 6*a < w <7*a
C=2*beta-beta*beta*q0
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def centered(I,i):
 return [(a if j in I else 0)-(s if j==i else 0)-beta for j in range(9)]
J,L=(0,1,2,3),(0,1,2,4)
rows=[
 (F(0),eps,w), (F(1,8),F(39,100),F(453,100)),
 (F(1,4),F(67,200),F(121,25)), (F(1,3),F(61,200),F(126,25)),
 (F(1,2),F(129,500),F(261,50)), (F(2,3),F(121,500),F(527,100)),
 (F(3,4),F(237,1000),F(27,5)),
]
for z0,epsilon,budget in rows:
 k=budget//a
 spectral=(2-epsilon)**2-(k*a*a+(budget-k*a)**2)
 assert spectral>0
 bern=[]
 for i,j in product((-1,*J),(-1,*L)):
  u,v=centered(J,i),centered(L,j)
  def Fz(t):return epsilon*(2*(1+t*t)-C*(1-t)**2)-sum((x-t*y)**2 for x,y in zip(u,v))
  lo,mid,hi=(Fz(t) for t in (z0,(1+z0)/2,F(1)))
  bern += [lo,2*mid-(lo+hi)/2,hi]
 assert len(bern)==75 and min(bern)>0
 if not z0:assert min(bern)==F(5999,8000000)
 print('z0',z0,'eps',epsilon,'budget',budget,'spectral square reserve',spectral,'positive Bernstein',len(bern),'minimum',min(bern))

def solve(A,b):
 n=len(A);m=[list(row)+[x] for row,x in zip(A,b)]
 for i in range(n):
  j=next(j for j in range(i,n) if m[j][i])
  m[i],m[j]=m[j],m[i]
  p=m[i][i];m[i]=[x/p for x in m[i]]
  for j in range(n):
   if i!=j and m[j][i]:
    p=m[j][i];m[j]=[x-p*y for x,y in zip(m[j],m[i])]
 return [r[-1] for r in m]
def pd(X):
 m=[list(r) for r in X]
 for i,row in enumerate(m):
  if row[i]<=0:return False
  for j in range(i+1,len(m)):
   for k in range(i+1,len(m)):m[j][k]-=m[j][i]*row[k]/row[i]
 return True
def sub(M,S):return [[M[i][j] for j in S] for i in S]
def make(ef):
 M=[[F(2*(i==j)) for j in range(11)] for i in range(11)]
 A,B,C,D,G=(0,9,10),(1,5,6),2,3,(4,7,8)
 S=[i for i in range(11) if i not in (1,4)]
 def e(i,j,k):
  assert 0<=k and (2-k)**2>2
  M[i][j]=M[j][i]=k
 for i in (*A,C):
  for j in B[1:]:e(i,j,F(49,100))
  e(i,1,F(29,50))
 for i in (*A,D):e(i,4,F(29,50))
 e(C,D,ef)
 for j in G[1:]:e(D,j,ef)
 P=sub(M,S);q=solve(P,[F(1)]*9);assert min(q)>0
 assert pd([[v-eps*(i==j) for j,v in enumerate(row)] for i,row in enumerate(P)])
 W=sum(P[i][j] for i in range(9) for j in range(i))
 actual_square=sum(P[i][j]**2 for i in range(9) for j in range(i))
 assert actual_square < (2-eps)**2
 r=[]
 for j in (1,4):
  pressure=dot(q,[M[i][j] for i in S])
  assert pressure>1
  r.append(pressure-1)
  for i in S:M[i][j]=M[j][i]=M[i][j]/pressure
 assert pd(M)
 print('physical exact q18: W',W,'Q',sum(q),'r',r,'square',actual_square,'strict calibrated M')
 return W
assert F(189,50)<make(F(1,25))<w<make(F(7,100))
