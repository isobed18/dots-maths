from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,I,solve,ge=(ns[k] for k in ("F","A","N","I","solve","ge"))

def laws(m,b,c):
 g=(0,1,2,3,4,2,3)
 M=[[F(2,m[i]) if i==j and m[i] else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(7)] for i in range(7)]
 u,v=5,6
 M[0][u]=M[u][0]=b;M[1][v]=M[v][1]=c
 out=set()
 inds=[i for i in range(7) if m[i]]
 for s in range(1,1<<len(inds)):
  S=[i for j,i in enumerate(inds) if s>>j&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  p=[F(0)]*7
  for i,w in zip(S,z):p[i]=w/sum(z)
  assert min(p)>=0 and sum(p)==1
  t=1/sum(z);a=2*p[0]*p[u];d=2*p[1]*p[v]
  out.add((t,t-a*b-d*c,a,d))
 return sorted(out)[:8]

def endpoint(m,b,c,t):
 J=[2,5];Q=[3,6];T=J+Q
 def fn(K):
  w=[F(m[j],2) for j in K];W=sum(w);D=1-t*W
  if D<=0:return None
  return lambda L,R:sum(x*y*z for x,y,z in zip(L,R,w))+t/D*sum(x*z for x,z in zip(L,w))*sum(y*z for y,z in zip(R,w))
 f,g,h=fn(J),fn(Q),fn(T)
 if None in (f,g,h):return False
 L=[-t,-t];E=[F(1),F(0)];Z=[F(1),F(1)]
 d=2-t
 k=d-f(L,L);h4=F(2,m[4])-t-g(L,L)
 if min(k,h4)<0:return False
 def rg(c0,c1,c2):
  if c2<=0:return None
  center=-c1/c2
  r=c0/c2+center*center
  return (center,r) if r>=0 else None
 def grid(x,r):
  y=F(isqrt(r.numerator*N*N//r.denominator),N)
  return [x+y*F(j,8) for j in (0,-8,8,-4,4,-6,6,-2,2,-1,1,-3,3,-5,5,-7,7)]
 # allowed y interval from clique (i, p, Q), p's own residual variance h4.
 pp=-t-g(L,L);zz=g(Z,L)
 if h4==0:
  if not zz:return False
  y=pp/zz;P=(y,F(0))
  if d-g([y-t]*2,[y-t]*2)<0:return False
 else:
  P=rg(d-g(L,L)-pp*pp/h4,g(L,Z)-pp*zz/h4,g(Z,Z)+zz*zz/h4)
 if P is None:return False
 for ub,vb in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  U=[-t,b*ub-t];R=-t-f(U,L);S=f(E,L);E2=f(E,E);u=d-f(U,U)
  if k==0:
   if not S:return False
   tests=[R/S]
  else:
   G=rg(u-R*R/k,f(U,E)-R*S/k,E2+S*S/k)
   if G is None:continue
   tests=grid(*G)
  for x in tests:
   V=[x-t,b*ub-t];a=d-f(V,V);r=-t-f(V,L)
   if a<0 or r*r>k*a:continue
   # Given c' to w, allowed y=i−w+τ after Schur conditioning on J and source1.
   cw=vb*c-t-f(L,L)
   mu=t+f(V,L)
   if k==0:
    if cw!=0:continue
    C=(mu,a*k)
   else:
    alpha=a-r*r/k;beta=k-cw*cw/k
    if min(alpha,beta)<0:continue
    C=(mu+r*cw/k,alpha*beta)
   T0=V+L;T1=[0,0,1,1]
   B=rg(d-h(T0,T0),h(T0,T1),h(T1,T1))
   if B is None:continue
   if all(ge(abs(x0-y0),r0,s0) for (x0,r0),(y0,s0) in ((P,C),(P,B),(B,C))):return True
 return False

def target_contact(m,b0,b1,c0,c1):
 b,c=I(b0,b1),I(c0,c1)
 j,w=F(m[2],2),F(m[3]+1,2)
 T=j+w+F(1,2);t=1/T;d=2-t
 Jw=[j,F(1,2)];Qw=[w-F(1,2),F(1,2)]
 def fn(v):
  D=1-t*sum(v);assert D>0
  return lambda L,R:sum(a*x*y for a,x,y in zip(v,L,R))+t/D*sum(a*x for a,x in zip(v,L))*sum(a*y for a,y in zip(v,R))
 f,g=fn(Jw),fn(Qw);L=[I(-t),I(-t)];E=[I(1),I(0)];U=[I(1),I(1)]
 ff=f(L,L);k=d-ff;H=F(2,m[4])-t-g(L,L)
 if k.a<=0 or H.a<0:return False
 s=-j/w
 def rg(a,b,c):
  if c.a<=0:return None
  z=-b/c;R=(a+b.sq()/c)/c
  return (z,R) if R.a>=0 else None
 for ub,uc in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  B,C=ub*b,uc*c
  y0=(1-B/2)/w;y1=s
  M0=[I(-t),B-t,y0-t,y0-t];M1=[I(1),I(0),I(y1),I(y1)]
  def F0(X,Y):
   return sum(a*x*y for a,x,y in zip(Jw+Qw,X,Y))
  R1=rg(d-F0(M0,M0),F0(M0,M1),F0(M1,M1))
  if R1 is None:continue
  h0=C-t-ff
  D=k.sq()-h0.sq()
  if D.a<=0:continue
  def FI(X,Y):
   return (k*(X[0]*Y[0]+X[1]*Y[1])-h0*(X[0]*Y[1]+X[1]*Y[0]))/D
  J0=M0[:2];J1=M1[:2]
  Z0=[I(-t)-f(J0,L),y0-t-f(J0,L)];Z1=[-f(J1,L),y1-f(J1,L)]
  R2=rg(d-f(J0,J0)-FI(Z0,Z0), f(J0,J1)+FI(Z0,Z1), f(J1,J1)+FI(Z1,Z1))
  if R2 is None:continue
  Q0=M0[2:];Q1=M1[2:]
  xx=I(-t)-g(Q0,L);yy=g(Q1,L)
  if H.a==0:
   if yy.a<=0<=yy.b:continue
   z=xx/yy
   if (d-g(Q0,Q0)-2*z*g(Q0,Q1)-z.sq()*g(Q1,Q1)).a<0:continue
   R3=(z,I(0))
  else:
   R3=rg(d-g(Q0,Q0)-xx.sq()/H,g(Q0,Q1)-xx*yy/H,g(Q1,Q1)+yy.sq()/H)
  if R3 is None:continue
  if all(ge((a-b).abs_hi(),x.a,y.a) for (a,x),(b,y) in ((R1,R2),(R1,R3),(R2,R3))):return True
 return False

counts=[];types=[0,0]
for n in range(7,14):
 count=0
 for j in range(1,n-5):
  for q in range(1,n-4-j):
   p=n-4-j-q
   m=(1,1,j,q,p,1,1)
   assert sum(m)==n and min(m)>0
   if target_contact(m,F(0),A,F(0),A):
    types[0]+=1
   else:
    assert any(all(endpoint(m,x,y,z+u*x+s*y) for x,y in product((F(0),A),repeat=2)) for _,z,u,s in laws(m,A/2,A/2)),m
    types[1]+=1
   count+=1
 counts.append(count)
assert counts==[1,3,6,10,15,21,28]
print("PASS adjacent singleton sources, adjacent nonsingleton targets:",counts,types)
