from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,solve=(ns[k] for k in ("F","A","N","solve"))

def laws(m,b,c,same):
 g=(0,1,2,3,4,2,2)
 M=[[F(2,m[i]) if i==j and m[i] else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(7)] for i in range(7)]
 u,v=5,5 if same else 6
 M[0][u]=M[u][0]=b;M[4][v]=M[v][4]=c
 out=set()
 inds=[i for i in range(7) if m[i]]
 for s in range(1,1<<len(inds)):
  S=[i for j,i in enumerate(inds) if s>>j&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  p=[F(0)]*7
  for i,w in zip(S,z):p[i]=w/sum(z)
  assert min(p)>=0 and sum(p)==1
  t=1/sum(z);a=2*p[0]*p[u];d=2*p[4]*p[v]
  out.add((t,t-a*b-d*c,a,d))
 return sorted(out)[:8]

def endpoint(m,b,c,t,same):
 T=[j for j in (2,5,6) if m[j]]
 w=[F(m[j],2) for j in T]
 W=sum(w);D=1-t*W
 if D<=0:return False
 def f(L,R):
  return sum(x*y*z for x,y,z in zip(L,R,w))+t/D*sum(x*z for x,z in zip(L,w))*sum(y*z for y,z in zip(R,w))
 L=[-t for j in T]
 k,q=(F(2,m[j])-t-f(L,L) for j in (1,3))
 if min(k,q)<0:return False
 def number(a):return F(isqrt(a.numerator*N*N//a.denominator),N)
 def gs(j,b,K):
  e=[F(int(x!=j)) for x in T]
  if not sum(e):return []
  Z=[b*int(x==j)-t for x in T]
  P=2-t-f(Z,Z);R=-t-f(L,Z);S=f(L,e)
  if K==0:
   if S==0:return []
   y=R/S;Z=[x+y*z for x,z in zip(Z,e)]
   U=2-t-f(Z,Z)
   return [(Z,U)] if U>=0 else []
  aa=f(e,e)+S*S/K
  bb=f(Z,e)-R*S/K
  rr=P-R*R/K+bb*bb/aa
  if rr<0:return []
  center=-bb/aa;rad=number(rr/aa)
  out=[]
  for v in (F(0),F(1),F(-1),F(1,2),F(-1,2),F(1,4),F(-1,4),F(3,4),F(-3,4)):
   y=center+v*rad
   U=[x+y*z for x,z in zip(Z,e)]
   d=2-t-f(U,U)
   assert d>=0
   out.append((U,d))
  return out
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  P=gs(5,b*u,k);Q=gs(5 if same else 6,c*v,q)
  for (X,xx),(Y,yy) in product(P,Q):
   if (-t-f(X,Y))**2<=xx*yy:return True
 return False

for same in (True,False):
 tally=[]
 for n in range(6,14):
  count=0
  for k in range(1,n-3):
   for q in range(k,n-3):
    h=n-2-k-q
    if h<2:continue
    m=(1,k,h-1-int(not same),q,1,1,int(not same))
    assert sum(m)==n
    assert any(all(endpoint(m,x,y,t+u*x+d*y,same) for x,y in product((F(0),A),repeat=2)) for _,t,u,d in laws(m,A/2,A/2,same)),(same,m)
    count+=1
  tally.append(count)
 assert tally==[1,2,4,6,9,12,16,20]
 print("PASS distinct singleton sources, same target class; victims coincide=",same,tally)
