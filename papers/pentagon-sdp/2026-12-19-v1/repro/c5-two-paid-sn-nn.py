from itertools import product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,I,solve,radius,ge=(ns[k] for k in ("F","A","N","I","solve","radius","ge"))

def laws(m,b,c,mode):
 j=5 if mode else 2
 g=(0,1,2,3,4,2,4)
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

def complete(m,b,c,t,same):
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(7)] for i in range(7)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3),(6,0),(6,3),(6,4)]:C[i][j]=C[j][i]=-t
 p,q=d[5],d[6]
 for ub,uc in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  C[0][5]=C[5][0]=ub*b-t
  xs=(uc*c-t,) if same else (-t,0,A-t,A/2-t)
  for x in xs:
   D=p*q-x*x
   if D<=0:continue
   a= [0,-t,A-t,-t/2]
   good=list(zip(a,a))+[(0,-t),(0,A-t),(-t,0),(A-t,0),(-t,A-t),(A-t,-t)]
   for z,r in good:
    C[1][6]=C[6][1]=z;C[4][5]=C[5][4]=r
    for u in ((z,0,-t,A-t) if same else (uc*c-t,)):
     C[2][6]=C[6][2]=u
     def inner(i,j):return (q*C[i][5]*C[j][5]+p*C[i][6]*C[j][6]-x*(C[i][5]*C[j][6]+C[i][6]*C[j][5]))/D
     G=[[C[i][j]-inner(i,j) for j in range(5)] for i in range(5)]
     P=radius(G,0,2,1);H=radius(G,0,3,4)
     if P is None or H is None:continue
     h,e=P
     Q=F(isqrt(e.numerator*N*N//e.denominator),N)
     for j in (0,-4,4,-2,2,-1,1,-3,3):
      G[0][2]=G[2][0]=h+F(j,4)*Q
      W=radius(G,0,3,2)
      if W is not None and ge(abs(H[0]-W[0]),H[1],W[1]):return True
 return False

def pure(m,b0,b1,c0,c1,same,flip):
 B,C=I(b0,b1),I(c0,c1)
 J=[2,5];P=[4,6]
 wj=[F(m[j],2) for j in J];wp=[F(m[j],2) for j in P]
 X,Y=sum(wj),sum(wp)
 t=2/(m[3]+2*(Y if flip else X));d=2-t
 def fn(w):
  D=1-t*sum(w)
  if D<=0:return None
  return lambda L,R:sum(a*x*y for a,x,y in zip(w,L,R))+t/D*sum(a*x for a,x in zip(w,L))*sum(a*y for a,y in zip(w,R))
 f,g=fn(wj),fn(wp)
 if f is None or g is None:return False
 L=[I(-t),I(-t)];E=[I(1),I(0)]
 k=F(2,m[1])-t-f(L,L)
 if k.a<0:return False
 j=1 if same else 0
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  b,c=u*B,v*C;U=[I(-t),b-t]
  if not flip:
   P0=[I(1/X-t),I(1/X-t)]
   P1=[I(0),I(0)];P1[j]=c-t;P1[1-j]=(1-wj[j]*c)/wj[1-j]-t
   h0=F(2,m[4])-t-f(P0,P0);h1=d-f(P1,P1);r=-t-f(P0,P1)
   D=h0*h1-r.sq()
   if h0.a<=0 or D.a<=0:continue
   def z(V,W):
    return (h1*V[0]*W[0]+h0*V[1]*W[1]-r*(V[0]*W[1]+V[1]*W[0]))/D
   V=[I(-t)-f(U,P0),I(-t)-f(U,P1)];V1=[-f(E,P0),-f(E,P1)]
   a1=f(E,E)+z(V1,V1);b1=f(U,E)+z(V,V1);c1=d-f(U,U)-z(V,V)
  else:
   T=[[I(1/Y-t),I(1/Y-t)] for _ in J]
   T[j]=[(1-wp[1]*c)/wp[0]-t,c-t]
   m0=d-g(L,L)
   if m0.a<=0:continue
   r=[I(-t)-g(L,V) for V in T]
   a=F(2,m[2])-t-g(T[0],T[0]);b1=d-g(T[1],T[1]);c1=I(-t)-g(T[0],T[1])
   D=a*b1-c1.sq()
   if a.a<=0 or D.a<=0:continue
   def z(V,W):
    return (b1*V[0]*W[0]+a*V[1]*W[1]-c1*(V[0]*W[1]+V[1]*W[0]))/D
   V=[U[j]-g(L,T[j]) for j in range(2)];V1=E
   a1=z(V1,V1);b1x=z(V,V1);c1x=m0-z(V,V)
   b1,c1=b1x,c1x
  if a1.a<=0:continue
  Z=-b1/a1;R=(c1+b1.sq()/a1)/a1
  if R.a<0:continue
  rr=I(-t)-f(U,L);ss=f(E,L)
  if k.a==0:
   x=rr/ss
   if (d-f(U,U)-2*x*f(U,E)-x.sq()*f(E,E)).a<0:continue
   W,S=x,I(0)
  else:
   a2=f(E,E)+ss.sq()/k;b2=f(U,E)-rr*ss/k;c2=d-f(U,U)-rr.sq()/k
   if a2.a<=0:continue
   W=-b2/a2;S=(c2+b2.sq()/a2)/a2
   if S.a<0:continue
  if ge((Z-W).abs_hi(),R.a,S.a):return True
 return False


def variable(m,b0,b1,c0,c1,same,pureK=False):
 b,c=I(b0,b1),I(c0,c1)
 j=1 if same else 0
 wa=[F(m[2],2),F(1,2)]
 E=[(1-b/2)/wa[0] if pureK else I(A),b]
 W=sum(wa)
 D=2-sum(w*x.sq() for w,x in zip(wa,E))
 R=1-sum(w*x for w,x in zip(wa,E))
 if not pureK:
  if D.a<=0 or R.a<0:return False
  z=R/D
  if any((1-x*z).a<0 for x in E):return False
 def fcomp(x):
  e=(A,x);dd=2-sum(w*z*z for w,z in zip(wa,e));rr=1-sum(w*z for w,z in zip(wa,e))
  return 1/(F(m[1],2)+W+rr*rr/dd)
 t=I(F(2,m[1]+m[2]+1)) if pureK else I(fcomp(b0),fcomp(b1))
 DT=1-t*W
 if DT.a<=0:return False
 def dot(X,Y):
  return sum(w*x*y for w,x,y in zip(wa,X,Y))+t/DT*sum(w*x for w,x in zip(wa,X))*sum(w*y for w,y in zip(wa,Y))
 def norm(X):
  return sum(w*x.sq() for w,x in zip(wa,X))+t/DT*sum(w*x for w,x in zip(wa,X)).sq()
 I0=[x-t for x in E];Q0=[-t,-t]
 i=2-t-norm(I0);q=F(2,m[3])-t-norm(Q0)
 if min(i.a,q.a)<0:return False
 def meets(h,g,s,X,Y,R,r):
  D=h*g-s.sq()
  if h.a<=0 or D.a<=0:return False
  for V,z in ((X,R),(Y,r)):
   x,y=V
   if (z-(g*x.sq()+h*y.sq()-2*s*x*y)/D).a<0:return False
  return True
 G=[I(A),I(A/2),b,I(0),t,2*t,I(1/W)]
 for z2 in G:
  P=[z2-t,z2-t];v0=F(2,m[4])-t-norm(P)
  if v0.a<=0:continue
  X0=-t-dot(I0,P);Y0=-t-dot(Q0,P)
  for z3 in G:
   for r in (1,F(1,2),0):
    Z=[I(0),I(0)];Z[j]=r*c-t;Z[1-j]=z3-t
    v1=2-t-norm(Z);s0=-t-dot(P,Z)
    if meets(v0,v1,s0,[X0,-t-dot(I0,Z)],[Y0,-t-dot(Q0,Z)],i,q):return True
 return False

for same in (True,False):
 counts=[];types=[0,0,0,0];splits=[]
 for n in range(7,14):
  ct=0
  for a in range(1,n-5) if same else (1,):
   for p in range(1,n-4-a):
    for k in range(1,n-3-a-p):
     q=n-3-a-p-k
     if q<=0:continue
     m=(1,k,a,q,p,1,1);assert sum(m)==n and min(m)>0
     Q=[(F(0),A,F(0),A,0)]
     while Q:
      B0,B1,C0,C1,h=Q.pop();b=(B0+B1)/2;c=(C0+C1)/2
      if pure(m,B0,B1,C0,C1,same,False):types[0]+=1
      elif pure(m,B0,B1,C0,C1,same,True):types[1]+=1
      elif variable(m,B0,B1,C0,C1,same) or variable(m,B0,B1,C0,C1,same,True):types[2]+=1
      elif any(all(complete(m,x,y,t+u*x+v*y,same) for x,y in product((B0,B1),(C0,C1))) for _,t,u,v in laws(m,b,c,same)):types[3]+=1
      else:
       assert h<5,(m,B0,B1,C0,C1,h)
       splits.append((m,h))
       if h%2:Q.extend(((B0,B1,C0,c,h+1),(B0,B1,c,C1,h+1)))
       else:Q.extend(((B0,b,C0,C1,h+1),(b,B1,C0,C1,h+1)))
       continue
      ct+=1
  counts.append(ct)
 assert counts==([1,4,10,20,35,56,89] if same else [1,3,6,10,15,21,28])
 assert types==([44,40,62,69] if same else [0,30,21,33])
 print("PASS mixed S–N/N–N same victim=",same,counts,types,splits)
