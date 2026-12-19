from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,I,solve,ge=(ns[k] for k in ("F","A","N","I","solve","ge"))

def laws(m,b,c,mode):
 j=3 if mode else 1
 g=(0,1,2,3,4,2,1 if mode else 4)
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
  t=1/sum(z);a=2*p[0]*p[u];d=2*p[j]*p[v]
  out.add((t,t-a*b-d*c,a,d))
 return sorted(out)[:8]

def split_target_endpoint(m,b,c,t):
 d=2-t;D=d*d-t*t
 if d<=0 or D<=0:return False
 def f(X,Y):return (d*(X[0]*Y[0]+X[1]*Y[1])+t*(X[0]*Y[1]+X[1]*Y[0]))/D
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  B,C=(u*b,v*c)
  def good(V,U,E,P,K,H):
   z=d-f(V,V);r=-t-f(V,P)
   if z<=0:return False
   g=H-r*r/z
   if g<0:return False
   x0=-t-f(U,V);x1=-f(E,V)
   y0=-t-f(U,P)-r*x0/z;y1=-f(E,P)-r*x1/z
   a=f(E,E)+x1*x1/z;b=f(U,E)+x0*x1/z;c=K-f(U,U)-x0*x0/z
   if g==0:
    if y1==0:return y0==0 and c+b*b/a>=0
    x=-y0/y1
    return c-2*b*x-a*x*x>=0
   aa=a+y1*y1/g;bb=b+y0*y1/g;cc=c-y0*y0/g
   return cc+bb*bb/aa>=0
  R=[F(0),t,-t,t/2,-t/2,2*t,F(m[2]+1,m[3])*t,F(m[4]+1,m[3])*t]
  for P in product(R,repeat=2):
   H=F(2,m[3])-t-f(P,P)
   if H<0:continue
   if good([B-t,-t],[-t,-t],[1,0],P,F(2,m[2])-t,H) and good([-t,C-t],[-t,-t],[0,1],P,F(2,m[4])-t,H):return True
 return False

def adjacent_target_endpoint(m,b,c,t):
 w=[F(m[2],2),F(1,2),F(m[1],2),F(1,2)]
 W=sum(w);D=1-t*W
 if D<=0:return False
 def f(L,R):
  return sum(x*y*z for x,y,z in zip(L,R,w))+t/D*sum(x*z for x,z in zip(L,w))*sum(y*z for y,z in zip(R,w))
 d=2-t;h=F(2,m[4])-t
 if h<=0:return False
 ctr=t*t/h;rad=(d-ctr)
 if rad<0:return False
 def pts(U,E):
  a=f(E,E);b=f(U,E);x=-b/a;v=(d-f(U,U))/a+x*x
  if v<0:return []
  r=F(isqrt(v.numerator*N*N//v.denominator),N)
  P=[]
  for q in (0,F(1),F(-1),F(1,2),F(-1,2),F(1,4),F(-1,4),F(3,4),F(-3,4)):
   y=x+q*r;Z=[u+y*e for u,e in zip(U,E)];g=d-f(Z,Z)
   assert g>=0
   P.append((Z,g))
  return P
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  L=pts([-t,b*u-t,-t,-t],[1,0,0,0])
  R=pts([-t,-t,-t,c*v-t],[0,0,1,0])
  for (X,k),(Y,j) in product(L,R):
   if ge(abs(f(X,Y)-ctr),k*j,rad*rad):return True
 return False

def adjacent_target_contact(m,b0,b1,c0,c1):
 b,c=I(b0,b1),I(c0,c1)
 w=[F(m[2],2),F(1,2),F(m[1],2),F(1,2)]
 t=1/sum(w);d=2-t;h=F(2,m[4])-t
 if h<=0:return False
 ctr=t*t/h;rad=d-ctr
 if rad<0:return False
 def f(L,R):return sum(x*y*z for x,y,z in zip(L,R,w))
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  B,C=u*b,v*c
  X=[(1-B/2)/w[0]-t,B-t,I(-t),I(-t)]
  Y=[I(-t),I(-t),(1-C/2)/w[2]-t,C-t]
  k=d-f(X,X);j=d-f(Y,Y)
  if min(k.a,j.a)>=0 and ge((f(X,Y)-ctr).abs_hi(),k.a*j.a,rad*rad):return True
 return False

for mode in (False,True):
 counts=[];types=[0,0]
 for n in range(7,14):
  ct=0
  for j in range(1,n-5):
   for q in range(j,n-4-j):
    p=n-4-j-q
    m=(1,q,j,1,p,1,1) if mode else (1,1,j,p,q,1,1)
    assert sum(m)==n and min(m)>0
    if mode and adjacent_target_contact(m,F(0),A,F(0),A):
     types[0]+=1
    else:
     f=adjacent_target_endpoint if mode else split_target_endpoint
     assert any(all(f(m,x,y,z+u*x+s*y) for x,y in product((F(0),A),repeat=2)) for _,z,u,s in laws(m,A/2,A/2,mode)),m
     types[1]+=1
    ct+=1
  counts.append(ct)
 assert counts==[1,2,4,6,9,12,16] and types==([40,10] if mode else [0,50])
 print("PASS distinct singleton sources",mode,counts,types)
