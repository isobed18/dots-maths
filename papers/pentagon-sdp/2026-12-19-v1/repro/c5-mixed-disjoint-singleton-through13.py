from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,I,solve,radius,ge=(ns[k] for k in ("F","A","N","I","solve","radius","ge"))

def varcomplete13(m,b0,b1,c0,c1):
 b,c=I(b0,b1),I(c0,c1)
 p=m[2]+1
 def tau(y):return 1/(F(p,2)+1/(1+y/2))
 t=I(tau(c0),tau(c1))
 d=[F(2,x)-t for x in m]
 if min(q.a for q in d)<=0:return False
 C=[[d[i] if i==j else I(0) for j in range(6)] for i in range(6)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t;C[1][3]=C[3][1]=c-t
 V=[[C[i][j]-C[i][5]*C[j][5]/d[5] for j in range(4)] for i in range(4)]
 def rr(i,j,k):
  d=V[k][k]
  if d.a<=0:return None
  x,y=V[i][k],V[j][k];u,v=V[i][i]-x.sq()/d,V[j][j]-y.sq()/d
  return None if min(u.a,v.a)<0 else (x*y/d,u*v)
 W=rr(0,3,1)
 if W is None:return False
 z=C[0][4]*C[3][4]/d[4]
 r=(d[0]-C[0][4].sq()/d[4])*(d[3]-C[3][4].sq()/d[4])
 if (d[0]-C[0][4].sq()/d[4]).a<0 or (d[3]-C[3][4].sq()/d[4]).a<0:return False
 return ge((z-W[0]-C[0][5]*C[3][5]/d[5]).abs_hi(),r.a,W[1].a)

def complete13a(m,b,c,t):
 # Vertex order i,k,j',q,p,v; long cycle i-k-j-q-p-i and v split from j.
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(6)] for i in range(6)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t
 P=radius(C,0,3,4)
 if P is None:return False
 V=[[C[i][j]-C[i][5]*C[j][5]/d[5] for j in range(4)] for i in range(4)]
 U=radius(V,1,3,2)
 if U is None:return False
 z,r=U
 R=F(isqrt(r.numerator*N*N//r.denominator),N)
 lo,hi=z-R,min(z+R,c-t-C[1][5]*C[3][5]/d[5])
 Q=[]
 if lo<=hi:Q.extend(lo+(hi-lo)*F(j,16) for j in range(17))
 w=c-t-C[1][5]*C[3][5]/d[5]
 if (w-z)**2<=r:Q.append(w)
 for w in Q:
  V[1][3]=V[3][1]=w
  W=radius(V,0,3,1)
  if W is not None and ge(abs(P[0]-W[0]-C[0][5]*C[3][5]/d[5]),P[1],W[1]):return True
 return False

def complete14a(m,b,c,t):
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(6)] for i in range(6)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t
 V=[[C[i][j]-C[i][5]*C[j][5]/d[5] for j in range(4)] for i in range(4)]
 U=radius(V,1,3,2)
 if U is None:return False
 shift=C[1][5]*C[3][5]/d[5]
 def lower(R):return F(isqrt(R.numerator*N*N//R.denominator),N)
 for cc in (c,c/2,0,3*c/4,c/4):
  C[1][4]=C[4][1]=cc-t
  K=radius(C,1,3,4);P=radius(C,0,1,4)
  if K is None or P is None or (C[0][1]-P[0])**2>P[1]:continue
  a,r=U;b,s=K
  lo=max(a+shift-lower(r),b-lower(s));hi=min(a+shift+lower(r),b+lower(s))
  if hi<lo:continue
  k,p=C[1][1],C[4][4];x=C[1][4];D=k*p-x*x
  if D<=0:continue
  def inn(u,v):
   return (p*u[0]*v[0]+k*u[1]*v[1]-x*(u[0]*v[1]+u[1]*v[0]))/D
  f=(C[0][1],C[0][4]);ru=d[0]-inn(f,f)
  if ru<0:continue
  for j in range(17):
   w=lo+(hi-lo)*F(j,16)
   V[1][3]=V[3][1]=w-shift
   W=radius(V,0,3,1)
   if W is None:continue
   g=(w,C[3][4]);rv=d[3]-inn(g,g)
   if rv>=0 and ge(abs(inn(f,g)-W[0]-C[0][5]*C[3][5]/d[5]),ru*rv,W[1]):return True
 return False

def trials(m,j,b,c):
 g=(0,1,2,3,4,2)
 M=[[F(2,m[i]) if i==k else A if (g[i]-g[k])%5 in (2,3) else F(0) for k in range(6)] for i in range(6)]
 M[0][5]=M[5][0]=b
 M[1][j]=M[j][1]=c
 laws=[]
 for s in range(1,64):
  S=[i for i in range(6) if s>>i&1];x=solve([[M[i][k] for k in S] for i in S])
  if x is None or sum(x)<=0 or min(x)<0:continue
  p=[F(0)]*6
  for i,z in zip(S,x):p[i]=z/sum(x)
  assert sum(p)==1 and min(p)>=0
  slope=2*p[0]*p[5];slope2=2*p[1]*p[j];q=sum(p[i]*M[i][k]*p[k] for i in range(6) for k in range(6))
  laws.append((q,q-slope*b-slope2*c,slope,slope2))
 return sorted(set(laws))[:4]
for j,f in ((3,complete13a),(4,complete14a)):
 counts=[];methods=[0,0]
 for n in range(6,14):
  count=0
  for x in range(1,n-4):
   y=n-4-x
   m=(1,1,x,1,y,1) if j==3 else (1,1,x,y,1,1)
   assert sum(m)==n and min(m)>0
   if j==3 and varcomplete13(m,F(0),A,F(0),A):
    methods[0]+=1
   else:
    assert any(all(any(f(m,b*F(k,8),c,t+u*b+w*c) for k in (8,4,6,2,0,7,5,3,1)) for b,c in product((F(0),A),repeat=2)) for _,t,u,w in trials(m,j,A/2,A/2)),m
    methods[1]+=1
   count+=1
  counts.append(count)
 assert counts==list(range(1,9)) and methods==([24,12] if j==3 else [0,36])
 print(j,"PASS two charged pairs, disjoint singleton endpoints",counts,methods)
