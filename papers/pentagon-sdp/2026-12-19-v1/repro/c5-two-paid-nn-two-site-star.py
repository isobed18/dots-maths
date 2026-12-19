from itertools import product
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,solve,ge=(ns[k] for k in ("F","A","solve","ge"))

def laws(m,b,c):
 j=0
 g=(0,1,3,4,0,2,2)
 M=[[F(2,m[i]) if i==j and m[i] else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(7)] for i in range(7)]
 u,v=5,6
 M[0][u]=M[u][0]=b;M[j][v]=M[v][j]=c
 out=set()
 inds=[i for i in range(7) if m[i]]
 for s in range(1,1<<len(inds)):
  S=[i for j,i in enumerate(inds) if s>>j&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  p=[F(0)]*7
  for i,w in zip(S,z):p[i]=w/sum(z)
  assert min(p)>=0 and sum(p)==1
  t=1/sum(z);a=2*p[0]*p[u];d=2*p[0]*p[v]
  out.add((t,t-a*b-d*c,a,d))
 return sorted(out)[:8]

def endpoint(m,b,c,t):
 W=1;D=1-t
 if D<=0:return False
 def f(X,Y):
  return F(1,2)*(X[0]*Y[0]+X[1]*Y[1])+t/(4*D)*sum(X)*sum(Y)
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 L=[-t,-t];Z=[F(0),F(0)]
 k=d[1]-f(L,L);q=d[2]-f(L,L)
 if min(k,q)<0:return False
 def norm(X):return f(X,X)
 def check(I0,K,P,Iv,kk,pp):
  if Iv<=0:return False
  U=[-t,-t];E=[1,1]
  r=-t-f(I0,U);s=-f(I0,E)
  a=f(E,E)+s*s/Iv;b=f(U,E)+r*s/Iv;c0=d[4]-f(U,U)-r*r/Iv
  allowed=[]
  for X,g in ((K,kk),(P,pp)):
   e0=-t-f(I0,X);G=g-e0*e0/Iv
   if G<0:return False
   s0=-t-f(U,X)-r*e0/Iv
   s1=-f(E,X)-s*e0/Iv
   if G==0:
    if s1:
     x=-s0/s1
     if c0-2*b*x-a*x*x<0:return False
     allowed.append((x,F(0)));continue
    if s0:return False
    aa,bb,cc=a,b,c0
   else:
    aa=a+s1*s1/G;bb=b+s0*s1/G;cc=c0-s0*s0/G
   z=-bb/aa;r2=cc/aa+z*z
   if r2<0:return False
   allowed.append((z,r2))
  (x,r),(y,s)=allowed
  return ge(abs(x-y),r,s)
 P0=[F(0),-t,t,-t/2,t/2,1-t,A-t,A/2-t]
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  I0=[u*b-t,v*c-t];Iv=d[0]-norm(I0)
  if Iv<=0 or (-t-f(I0,L))**2>Iv*k:continue
  for P in product(P0,repeat=2):
   pp=d[3]-norm(P)
   if pp<0 or (-t-f(L,P))**2>q*pp:continue
   if check(I0,L,P,Iv,k,pp):return True
 return False

def box(m,x0,x1,y0,y1):
 return any(all(endpoint(m,x,y,t+u*x+v*y) for x,y in product((x0,x1),(y0,y1))) for _,t,u,v in laws(m,(x0+x1)/2,(y0+y1)/2))

counts=[];split=[]
for n in range(7,14):
 count=0
 for s in range(1,n-5):
  for k in range(1,n-4-s):
   for q in range(1,n-3-s-k):
    p=n-3-s-k-q
    m=(1,k,q,p,s,1,1);assert sum(m)==n and min(m)>0
    if box(m,F(0),A,F(0),A):
     count+=1;continue
    assert m==(1,3,2,3,2,1,1),m
    assert box(m,F(0),A/2,F(0),A) and box(m,A/2,A,F(0),A),m
    split.append(m);count+=2
 counts.append(count)
assert counts==[1,4,10,20,35,56,85] and split==[(1,3,2,3,2,1,1)]
print("PASS N–N star with two-site target:",counts,split)
