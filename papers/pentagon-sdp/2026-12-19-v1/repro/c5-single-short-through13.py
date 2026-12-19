from fractions import Fraction as F
from itertools import combinations
from math import isqrt
A=F(577,985); N=10**12
assert 0<A<1 and (2-A)**2<2

def solve(H):
 n=len(H);T=[r[:]+[F(1)] for r in H]
 for i in range(n):
  k=next((j for j in range(i,n) if T[j][i]),None)
  if k is None:return None
  T[i],T[k]=T[k],T[i];p=T[i][i];T[i]=[v/p for v in T[i]]
  for j in range(n):
   if j!=i:
    e=T[j][i];T[j]=[x-e*y for x,y in zip(T[j],T[i])]
 return [r[-1] for r in T]

def radius(C,i,j,k):
 d=C[k][k]
 if d<=0:return None
 x,y=C[i][k],C[j][k];u,v=C[i][i]-x*x/d,C[j][j]-y*y/d
 return None if min(u,v)<0 else (x*y/d,u*v)

def ge(x,r,s):return x<=0 or x*x<=r+s or (x*x-r-s)**2<=4*r*s

def complete(m,b,t):
 # Vertex order i,k,j',q,p,v; long cycle i-k-j-q-p-i and v split from j.
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(6)] for i in range(6)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t
 P=radius(C,0,3,4)
 if P is None:return False
 y,r=P;R=F(isqrt(r.numerator*N*N//r.denominator),N);assert R*R<=r
 V=[[C[i][j]-C[i][5]*C[j][5]/d[5] for j in range(4)] for i in range(4)]
 U=radius(V,0,2,1)
 if U is None:return False
 for j in range(-8,9):
  z=y+R*F(j,8);V[0][3]=V[3][0]=z-C[0][5]*C[3][5]/d[5]
  W=radius(V,0,2,3)
  if W is not None and ge(abs(U[0]-W[0]),U[1],W[1]):return True
 return False

def trials(m):
 g=(0,1,2,3,4,2);b=A/2
 M=[[F(2,m[i]) if i==j else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(6)] for i in range(6)]
 M[0][5]=M[5][0]=b
 laws=[]
 for s in range(1,64):
  S=[i for i in range(6) if s>>i&1];x=solve([[M[i][j] for j in S] for i in S])
  if x is None or sum(x)<=0 or min(x)<0:continue
  p=[F(0)]*6
  for i,z in zip(S,x):p[i]=z/sum(x)
  assert sum(p)==1 and min(p)>=0
  slope=2*p[0]*p[5];q=sum(p[i]*M[i][j]*p[j] for i in range(6) for j in range(6))
  laws.append((q,q-slope*b,slope))
 return sorted(laws)[:2]

counts=[]
for n in range(6,14):
 count=0
 for S in combinations(range(1,n-2),3):
  m=(1,)+tuple(y-x for x,y in zip((0,)+S,S+(n-2,)))+(1,)
  assert sum(m)==n
  assert any(complete(m,0,u) and complete(m,A,u+v*A) for _,u,v in trials(m)),m
  count+=1
 counts.append(count)
assert counts==[1,4,10,20,35,56,84,120] and sum(counts)==330
print('PASS one affine capacity trial, two exact PSD endpoints in each of 330 oriented compositions',counts)
