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

def trialcomplete(m,b,c,t):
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
 lo,hi=y-R,min(y+R,c-t)
 if hi<lo:return False
 for j in range(17):
  z=lo+(hi-lo)*F(j,16);V[0][3]=V[3][0]=z-C[0][5]*C[3][5]/d[5]
  W=radius(V,0,2,3)
  if W is not None and ge(abs(U[0]-W[0]),U[1],W[1]):return True
 return False

def complete(m,b,c,t):
 return any(trialcomplete(m,b*F(k,8),c,t) for k in (8,4,6,2,0,7,5,3,1))
def trials(m,B,D):
 g=(0,1,2,3,4,2);b,c=B,D
 M=[[F(2,m[i]) if i==j else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(6)] for i in range(6)]
 M[0][5]=M[5][0]=b
 M[0][3]=M[3][0]=c
 laws=[]
 for s in range(1,64):
  S=[i for i in range(6) if s>>i&1];x=solve([[M[i][j] for j in S] for i in S])
  if x is None or sum(x)<=0 or min(x)<0:continue
  p=[F(0)]*6
  for i,z in zip(S,x):p[i]=z/sum(x)
  assert sum(p)==1 and min(p)>=0
  slope=2*p[0]*p[5];slope2=2*p[0]*p[3];q=sum(p[i]*M[i][j]*p[j] for i in range(6) for j in range(6))
  laws.append((q,q-slope*b-slope2*c,slope,slope2))
 return sorted(set(laws))[:4]

class I:
 def __init__(self,a,b=None):
  if isinstance(a,I):self.a,self.b=a.a,a.b
  else:self.a,self.b=F(a),F(a if b is None else b)
 def __add__(self,z):
  z=I(z);return I(self.a+z.a,self.b+z.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,z):return self+-I(z)
 def __rsub__(self,z):return I(z)+-self
 def __mul__(self,z):
  z=I(z);a=[self.a*z.a,self.a*z.b,self.b*z.a,self.b*z.b];return I(min(a),max(a))
 __rmul__=__mul__
 def __truediv__(self,z):
  z=I(z);assert (0<z.a or 0>z.b);return self*I(1/z.b,1/z.a)
 def __rtruediv__(self,z):return I(z)/self
 def abs_hi(self):return max(abs(self.a),abs(self.b))
 def sq(self):
  a=self.a*self.a;b=self.b*self.b
  return I(0 if self.a<=0<=self.b else min(a,b),max(a,b))
def varcomplete(m,b0,b1,c0,c1):
 b,c=I(b0,b1),I(c0,c1)
 p=m[4]
 def tau(y):return 1/(F(p,2)+1/(1+y/2))
 t=I(tau(c0),tau(c1))
 d=[F(2,x)-t for x in m]
 if min(q.a for q in d)<=0:return False
 C=[[d[i] if i==j else I(0) for j in range(6)] for i in range(6)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t;C[0][3]=C[3][0]=c-t
 V=[[C[i][j]-C[i][5]*C[j][5]/d[5] for j in range(4)] for i in range(4)]
 def rr(i,j,k):
  d=V[k][k]
  if d.a<=0:return None
  x,y=V[i][k],V[j][k];u,v=V[i][i]-x.sq()/d,V[j][j]-y.sq()/d
  return None if min(u.a,v.a)<0 else (x*y/d,u*v)
 U,W=rr(0,2,1),rr(0,2,3)
 return U is not None and W is not None and ge((U[0]-W[0]).abs_hi(),U[1].a,W[1].a)

from itertools import product
counts=[];methods=[0,0]
for n in range(6,14):
 count=0
 for a in range(1,n-3):
  for b in range(1,n-3-a):
   c=n-3-a-b
   m=(1,a,b,1,c,1)
   assert sum(m)==n and min(m)>0
   if varcomplete(m,F(0),A,F(0),A):
    methods[0]+=1
   else:
    assert any(all(complete(m,x,y,z+u*x+s*y) for x,y in product((F(0),A),repeat=2)) for _,z,u,s in trials(m,A/2,A/2)),m
    methods[1]+=1
   count+=1
 counts.append(count)
assert counts==[1,3,6,10,15,21,28,36] and methods==[30,90]
print("PASS two charges, common singleton: 120 complete rectangles",counts,methods)
