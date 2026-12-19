# Replay both common-source, two-charge non-singleton target charts.
# Defaults to the independently staged 120-box helper in this directory.
from itertools import combinations, product
from math import isqrt
from pathlib import Path
from runpy import run_path
from sys import argv

base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,N,I,solve,radius,ge=(ns[k] for k in ("F","A","N","I","solve","radius","ge"))

def same_endpoint(m,b,c,t):
 # i,k,j',q,p,v,w. j' absent when m2=0; distinguished v,w singleton.
 d=[F(2,x)-t if x else F(0) for x in m]
 if min(d[i] for i in range(7) if m[i])<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(7)] for i in range(7)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3),(6,1),(6,2),(6,3),(5,6)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t
 C[0][6]=C[6][0]=c-t
 p,q,x=d[5],d[6],C[5][6];D=p*q-x*x
 if D<=0:return False
 def inn(i,j):
  return (q*C[i][5]*C[j][5]+p*C[i][6]*C[j][6]-x*(C[i][5]*C[j][6]+C[i][6]*C[j][5]))/D
 P=radius(C,0,3,4)
 if P is None:return False
 y,r=P;R=F(isqrt(r.numerator*N*N//r.denominator),N)
 V=[[C[i][j]-inn(i,j) for j in range(4)] for i in range(4)]
 if not m[2]:
  if min(V[i][i] for i in (0,1,3))<0 or V[0][1]**2>V[0][0]*V[1][1]:return False
  return ge(abs(y-inn(0,3)),r,V[0][0]*V[3][3])
 U=radius(V,0,2,1)
 if U is None:return False
 for j in range(-8,9):
  z=y+R*F(j,8);V[0][3]=V[3][0]=z-inn(0,3)
  W=radius(V,0,2,3)
  if W is not None and ge(abs(U[0]-W[0]),U[1],W[1]):return True
 return False

def split_endpoint(m,b,c,t):
 # i,k,j',q',p,v,w. v in class2, w in class3.
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 C=[[d[i] if i==j else F(0) for j in range(7)] for i in range(7)]
 for i,j in [(0,1),(1,2),(2,3),(3,4),(4,0),(5,1),(5,2),(5,3),(6,2),(6,3),(6,4),(5,6)]:C[i][j]=C[j][i]=-t
 C[0][5]=C[5][0]=b-t
 C[0][6]=C[6][0]=c-t
 p,q,x=d[5],d[6],C[5][6];D=p*q-x*x
 if D<=0:return False
 def L(i,j):
  return (q*C[i][5]*C[j][5]+p*C[i][6]*C[j][6]-x*(C[i][5]*C[j][6]+C[i][6]*C[j][5]))/D
 for s,r in [(-t,-t),(0,0),(-t/2,-t/2),(-t,0),(0,-t),(-t/2,0),(0,-t/2),(t/2,t/2),(t/2,0),(0,t/2)]:
  C[1][6]=C[6][1]=s
  C[4][5]=C[5][4]=r
  V=[[C[i][j]-L(i,j) for j in range(5)] for i in range(5)]
  P=radius(V,0,2,1)
  if P is None:continue
  y,dv=P;R=F(isqrt(dv.numerator*N*N//dv.denominator),N)
  U=radius(V,0,3,4)
  if U is None:continue
  for j in range(-6,7):
   V[0][2]=V[2][0]=y+R*F(j,6)
   W=radius(V,0,3,2)
   if W is not None and ge(abs(U[0]-W[0]),U[1],W[1]):return True
 return False

def trials(m,b,c,same):
 g=(0,1,2,3,4,2,2 if same else 3)
 M=[[F(2,m[i]) if i==j and m[i] else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(7)] for i in range(7)]
 M[0][5]=M[5][0]=b;M[0][6]=M[6][0]=c
 laws=[]
 for s in range(1,128):
  S=[i for i in range(7) if s>>i&1]
  if any(not m[i] for i in S):continue
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or sum(z)<=0 or min(z)<0:continue
  p=[F(0)]*7
  for i,x in zip(S,z):p[i]=x/sum(z)
  assert sum(p)==1 and min(p)>=0
  a=2*p[0]*p[5];e=2*p[0]*p[6];q=1/sum(z)
  laws.append((q,q-a*b-e*c,a,e))
 return sorted(set(laws))[:4]

def complete(m,b,c,t,same):
 f=same_endpoint if same else split_endpoint
 return any(f(m,b*F(h,4),c*F(k,4),t) for h,k in ((4,4),(3,4),(4,3),(3,3),(2,4),(4,2),(2,3),(3,2),(2,2),(1,4),(4,1),(1,2),(2,1),(1,1),(0,4),(4,0),(0,0)))

def same_contact(m,b0,b1,c0,c1):
 B,C=I(b0,b1),I(c0,c1)
 a=[(A,F(m[2],2)),(B,F(1,2)),(C,F(1,2))]
 a=[(I(x),w) for x,w in a if w]
 W=sum(w for x,w in a)
 D=2-sum(w*x.sq() for x,w in a)
 r=1-sum(w*x for x,w in a)
 if D.a<=0 or r.a<0:return False
 p=r/D
 if any((1-x*p).a<0 for x,w in a):return False
 t=1/(F(m[1],2)+W+r.sq()/D)
 DK=1-t*W
 if DK.a<=0:return False
 # Schur out all target pieces j',v,w with a diagonal-minus-rank-one inverse.
 L=[x-t for x,w in a];R=[-t for x,w in a]
 def f(U,V):return sum(w*x*y for x,y,(_,w) in zip(U,V,a))+t/DK*sum(w*x for x,(_,w) in zip(U,a))*sum(w*y for y,(_,w) in zip(V,a))
 u=2-t-f(L,L);v=F(2,m[3])-t-f(R,R);z=f(L,R)
 d=F(2,m[4])-t
 if d.a<=0:return False
 center=t.sq()/d;l=2-t-center;r=F(2,m[3])-t-center
 return min(u.a,v.a,l.a,r.a)>=0 and ge((z-center).abs_hi(),u.a*v.a,l.a*r.a)

def contact(m,b0,b1,c0,c1):
 b,c=I(b0,b1),I(c0,c1)
 a=[(I(A),F(m[3],2)),(c,F(1,2))]
 W=sum(w for x,w in a)
 D=2-sum(w*x.sq() for x,w in a)
 r=1-sum(w*x for x,w in a)
 if D.a<=0 or r.a<0:return False
 m0=r/D
 if any((1-x*m0).a<0 for x,w in a):return False
 t=1/(F(m[4],2)+W+r.sq()/D)
 DK=1-t*W
 if DK.a<=0:return False
 Q=[-t,-t]
 U=[x-t for x,_ in a]
 def f(L,R):return sum(w*x*y for x,y,(_,w) in zip(L,R,a))+t/DK*sum(w*x for x,(_,w) in zip(L,a))*sum(w*y for y,(_,w) in zip(R,a))
 v=2-t-f(Q,Q);j=F(2,m[2])-t-f(Q,Q)
 jv=-t-f(Q,Q)
 i=2-t-f(U,U)
 if min(i.a,v.a,j.a)<=0:return False
 for z,w in [(0,0),(-1,-1),(-F(1,2),-F(1,2)),(-1,0),(0,-1),(-F(1,2),0),(0,-F(1,2)),(F(1,2),F(1,2)),(F(1,2),0),(0,F(1,2))]:
  K=[z*t,w*t]
  k=F(2,m[1])-t-f(K,K)
  if k.a<=0:continue
  jk=-t-f(K,Q);vk=jk
  ik=-t-f(U,K)
  vv=v-vk.sq()/k;jj=j-jk.sq()/k;ii=i-ik.sq()/k
  if min(vv.a,jj.a,ii.a)<0:continue
  if (jv-jk*vk/k).abs_hi()**2>jj.a*vv.a:continue
  for h in (1,F(3,4),F(1,2),F(1,4),0):
   iv=h*b-t-f(U,Q)
   if (iv-ik*vk/k).abs_hi()**2<=ii.a*vv.a:return True
 return False
def constcontact(m,b0,b1,c0,c1,pure=False):
 b,c=I(b0,b1),I(c0,c1)
 W=F(m[2]+m[3]+2,2)
 X=F(m[2]+1,2)
 D=F(2,m[4])-A*A*X
 r=1-A*X
 if not pure and (D<=0 or r<0 or 1-A*r/D<0):return False
 t=F(2,m[3]+1+m[4]) if pure else 1/(W+r*r/D)
 DK=1-t*W
 if DK<=0:return False
 Wj=[F(m[2],2),F(m[3],2),F(1,2),F(1,2)]
 def f(L,R):return sum(w*x*y for x,y,w in zip(L,R,Wj))+t/DK*sum(w*x for x,w in zip(L,Wj))*sum(w*y for y,w in zip(R,Wj))
 a=F(m[4],2) if pure else r/D
 rj=F(0) if pure else Wj[0]*(1-A*a);rq=Wj[1];rv=F(0) if pure else Wj[2]*(1-A*a);rw=Wj[3]
 assert rq>0 and rj>=0 and rv>=0

 def fJ(L,R):
  l=[L[0],L[2]];z=[R[0],R[2]];w=[Wj[0],Wj[2]]
  DJ=1-t*X
  return sum(x*y*v for x,y,v in zip(l,z,w))+t/DJ*sum(x*v for x,v in zip(l,w))*sum(y*v for y,v in zip(z,w))
 K=[I(-t),I(0),I(-t),I(0)]
 kk=F(2,m[1])-t-fJ(K,K)
 if kk.a<=0:return False
 V1=[I(1),I(-rj/rq),I(0),I(0)]
 AA=f(V1,V1)
 CC=fJ(V1,V1)+fJ(V1,K).sq()/kk
 if min(AA.a,CC.a)<=0:return False
 for u,v in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  B,C=u*b,v*c
  lev=(1-rv*B-rw*C)/rq
  V0=[I(-t),lev-t,B-t,C-t]
  X0=f(V0,V1);center1=-X0/AA
  R1=(2-t-f(V0,V0)+X0.sq()/AA)/AA
  S0=I(-t)-fJ(V0,K)
  T=fJ(V1,K)
  Z0=fJ(V0,V1)-S0*T/kk;center2=-Z0/CC
  R2=(2-t-fJ(V0,V0)-S0.sq()/kk+Z0.sq()/CC)/CC
  if min(R1.a,R2.a)>=0 and ge((center1-center2).abs_hi(),R1.a,R2.a):return True

 return False

def anycontact(m,l,h,v,w):
 if contact(m,l,h,v,w) or constcontact(m,l,h,v,w) or constcontact(m,l,h,v,w,True):return True
 z=(m[0],m[4],m[3],m[2],m[1],m[6],m[5])
 return contact(z,v,w,l,h) or constcontact(z,v,w,l,h) or constcontact(z,v,w,l,h,True)


counts=[];types=[0,0];depth=[0,0]
for n in range(6,14):
 count=0
 for S in combinations(range(1,n-2),3):
  a,b,c,e=tuple(j-i for i,j in zip((0,)+S,S+(n-2,)))
  m=(1,a,b-1,c,e,1,1);assert sum(m)==n
  Q=[(F(0),A,F(0),A,0)]
  while Q:
   l,h,v,w,k=Q.pop();B=(l+h)/2;D=(v+w)/2
   if same_contact(m,l,h,v,w):
    count+=1;types[0]+=1;depth[0]=max(depth[0],k);continue
   if any(all(complete(m,x,y,z+u*x+s*y,True) for x,y in product((l,h),(v,w))) for _,z,u,s in trials(m,B,D,True)):
    count+=1;types[1]+=1;depth[1]=max(depth[1],k);continue
   assert k<12,(m,l,h,v,w)
   if k%2:Q.extend(((l,h,v,D,k+1),(l,h,D,w,k+1)))
   else:Q.extend(((l,B,v,w,k+1),(B,h,v,w,k+1)))
 counts.append(count)
assert counts==[1,4,10,22,35,56,84,120] and types==[87,245]
print("PASS same source and same target class:",counts,types,depth)


counts=[];types=[0,0]
for n in range(7,14):
 count=0
 for S in combinations(range(1,n-3),3):
  a,b,c,e=tuple(j-i for i,j in zip((0,)+S,S+(n-3,)))
  if (a,b)>(e,c):continue
  m=(1,a,b,c,e,1,1);assert sum(m)==n
  if anycontact(m,F(0),A,F(0),A):
   types[0]+=1
  else:
   assert any(all(complete(m,x,y,z+u*x+s*y,False) for x,y in product((F(0),A),repeat=2)) for _,z,u,s in trials(m,A/2,A/2,False)),m
   types[1]+=1
  count+=1
 counts.append(count)
assert counts==[1,2,6,10,19,28,44] and types==[98,12]
print("PASS same source and different target classes:",counts,types)
