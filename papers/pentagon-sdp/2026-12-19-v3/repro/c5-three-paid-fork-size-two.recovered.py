# Recovered exact P4 proof. Constant shifts use the lower charged corner.
from itertools import product
from functools import lru_cache
from pathlib import Path
from runpy import run_path
from sys import argv
base=Path(argv[1]) if len(argv)>1 else Path(__file__).with_name("c5-common-singleton-mixed-through13.py")
ns=run_path(str(base))
F,A,I,solve,ge=(ns[k] for k in ("F","A","I","solve","ge"))


@lru_cache(maxsize=32768)
def laws(m,b,c,d):
 g=(0,1,2,3,4,0,2,2);n=len(m)
 M=[[F(2,m[i]) if i==j and m[i] else A if (g[i]-g[j])%5 in (2,3) else F(0) for j in range(n)] for i in range(n)]
 marks=[(0,6,b),(0,7,c),(5,6,d)]
 for i,j,x in marks:M[i][j]=M[j][i]=x
 out=set()
 inds=[i for i in range(n) if m[i]]
 for s in range(1,1<<len(inds)):
  S=[i for j,i in enumerate(inds) if s>>j&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  q=[F(0)]*n
  for i,w in zip(S,z):q[i]=w/sum(z)
  assert sum(q)==1 and min(q)>=0
  t=1/sum(z);sl=[2*q[i]*q[j] for i,j,x in marks]
  out.add((t,t-sum(y*x for (_,_,y),x in zip(marks,sl)),*sl))
 return sorted(out)[:8]

@lru_cache(maxsize=32768)
def endpoint(m,b,c,d,t):
 J=[i for i in (2,6,7) if m[i]]
 w=[F(m[i],2) for i in J]
 W=sum(w);D=1-t*W
 if D<=0:return False
 def f(X,Y):
  return sum(a*b*z for a,b,z in zip(X,Y,w))+t/D*sum(a*z for a,z in zip(X,w))*sum(b*z for b,z in zip(Y,w))
 ds=[F(2,x)-t if x else 0 for x in m]
 if any(ds[i]<=0 for i in range(8) if m[i]):return False
 L=[-t for _ in J];lf=f(L,L)
 k=ds[1]-lf;q=ds[3]-lf
 if min(k,q)<0:return False
 def check(I,K,P,iv,k,p,U,E):
  r=-t-f(I,U);s=-f(I,E)
  a=f(E,E)+s*s/iv;e=f(U,E)+r*s/iv;c0=ds[5]-f(U,U)-r*r/iv
  out=[]
  for X,g in ((K,k),(P,p)):
   h=-t-f(I,X);G=g-h*h/iv
   if G<0:return False
   s0=-t-f(U,X)-r*h/iv;s1=-f(E,X)-s*h/iv
   if G==0:
    if s1:
     z=-s0/s1
     if c0-2*e*z-a*z*z<0:return False
     out.append((z,F(0)));continue
    if s0:return False
    a1,b1,c1=a,e,c0
   else:
    a1=a+s1*s1/G;b1=e+s0*s1/G;c1=c0-s0*s0/G
   z=-b1/a1;rr=c1/a1+z*z
   if rr<0:return False
   out.append((z,rr))
  (x,r),(y,s)=out
  return ge(abs(x-y),r,s)
 P0=[F(0),-t,t,-t/2,t/2,1/W-t,A-t,A/2-t]
 grids=[[x]*len(J) for x in P0]
 grids+=[([z] if m[2] else [])+[x,y] for x,y,z in ((0,-t,0),(-t,0,0),(0,t,0),(t,0,0),(-t,t,0),(t,-t,0),(A-t,-t,A-t),(-t,A-t,A-t))]
 Pgood=[(P,ds[4]-f(P,P)) for P in grids if ds[4]-f(P,P)>=0 and (-t-f(L,P))**2<=q*(ds[4]-f(P,P))]
 for ub,uc in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  U=[F(int(i!=6)) for i in J]
  for x in (P0 if m[2] else (F(0),)):
   X=([x-t] if m[2] else [])+[ub*b-t,uc*c-t]
   iv=ds[0]-f(X,X)
   if iv<=0 or (-t-f(X,L))**2>iv*k:continue
   for P,pp in Pgood:
    for ud in (1,F(1,2),0):
     Z=[ud*d-t if i==6 else -t for i in J]
     if check(X,L,P,iv,k,pp,Z,U):return True
 return False

def alt(m,b0,b1,c0,c1,d0,d1,pure=False):
 b,c,d=I(b0,b1),I(c0,c1),I(d0,d1)
 Wp=F(m[4],2);dq=F(2,m[3]);D=dq-A*A;rr=1-A
 if not pure and (D<=0 or rr<0 or 1-A*rr/D<0):return False
 t=1/(Wp+1) if pure else 1/(Wp+1+rr*rr/D)
 ee=F(1) if pure else A
 J=[i for i in (2,6,7) if m[i]]
 w=[F(m[i],2) for i in J];D=1-t*sum(w)
 if D<=0:return False
 def f(X,Y):
  return sum(a*x*y for a,x,y in zip(w,X,Y))+t/D*sum(a*x for a,x in zip(w,X))*sum(a*y for a,y in zip(w,Y))
 def norm(X):
  return sum(a*x.sq() for a,x in zip(w,X))+t/D*sum(a*x for a,x in zip(w,X)).sq()
 L=[I(-t) for _ in J];F0=norm(L)
 k=F(2,m[1])-t-F0;q=dq-t-F0
 if min(k.a,q.a)<0:return False
 E=[I(int(i!=6)) for i in J]
 for ub,uc in ((1,1),(1,F(1,2)),(F(1,2),1),(F(1,2),F(1,2)),(1,0),(0,1),(0,0)):
  for x in (I(A),I(0),I(A/2),I(t),I(1/sum(w))) if m[2] else (I(0),):
   X=([x-t] if m[2] else [])+[ub*b-t,uc*c-t]
   dx=2-t-norm(X)
   if dx.a<=0:continue
   ig=f(X,L);G0=I(-t)-ig;G1=ee-t-ig
   k1=k-G0.sq()/dx;q1=q-G1.sq()/dx
   if min(k1.a,q1.a)<=0:continue
   for ud in (1,F(1,2),0):
    U=[ud*d-t if i==6 else I(-t) for i in J]
    r=-t-f(X,U);s=-f(X,E)
    a=norm(E)+s.sq()/dx;b1=f(U,E)+r*s/dx;c1=2-t-norm(U)-r.sq()/dx
    out=[]
    for G,v,e in ((G0,k1,-t),(G1,q1,ee-t)):
     r0=e-f(U,L)-r*G/dx;r1=-f(E,L)-s*G/dx
     a1=a+r1.sq()/v;b2=b1+r0*r1/v;c2=c1-r0.sq()/v
     if a1.a<=0:break
     z=-b2/a1;rad=(c2+b2.sq()/a1)/a1
     if rad.a<0:break
     out.append((z,rad))
    if len(out)==2 and ge((out[0][0]-out[1][0]).abs_hi(),out[0][1].a,out[1][1].a):return True
 return False

def long_target(m,b0,b1,c0,c1,d0,d1,flags):
 b,c,d=I(b0,b1),I(c0,c1),I(d0,d1)
 J=(2,6,7)
 w=[F(m[i],2) for i in J];W=sum(w);wK=F(m[1],2)
 rows=[[I(A),b,c],[I(A),d,I(A)]]
 active=[i for i in range(2) if flags>>i&1]
 def weights(M):
  mn=len(active)
  Q=[[M[i][j] for j in range(3)] for i in active]
  if not Q:return [],[I(x) if isinstance(M[0][0],I) else x for x in w]
  R=[1-sum(a*x for a,x in zip(w,row)) for row in Q]
  D=[2-sum(a*x*x for a,x in zip(w,row)) for row in Q]
  def lo(x):return x.a if isinstance(x,I) else x
  if min(map(lo,D))<=0:return None
  if mn==1:
   a=[R[0]/D[0]]
  else:
   e=sum(v*x*y for v,x,y in zip(w,Q[0],Q[1]));det=D[0]*D[1]-e*e
   if lo(det)<=0:return None
   a=[(D[1]*R[0]+e*R[1])/det,(D[0]*R[1]+e*R[0])/det]
  q=[w[j]*(1-sum(x*row[j] for x,row in zip(a,Q))) for j in range(3)]
  return (a,q) if min(map(lo,a+q))>=0 else None
 r=weights(rows)
 if r is None:return False
 def tau(b,c,d):
  r=weights([[A,b,c],[A,d,A]])
  if r is None:return None
  return 1/(wK+sum(r[0])+sum(r[1]))
 lb,ub=tau(b0,c0,d0),tau(b1,c1,d1)
 if lb is None or ub is None:return False
 t=I(lb,ub);D=1-t*W
 if D.a<=0:return False
 a,q=r
 paid=((1,2),(1,))
 for i in range(2):
  if i in active:continue
  rem=[j for j in range(3) if j not in paid[i]]
  Z=sum(q[j] for j in rem)
  if Z.a<=0:return False
  e=(1-sum(q[j]*rows[i][j] for j in paid[i]))/Z
  for j in rem:rows[i][j]=e
 def f(X,Y):
  return sum(a*x*y for a,x,y in zip(w,X,Y))+t/D*sum(a*x for a,x in zip(w,X))*sum(a*y for a,y in zip(w,Y))
 def sq(X):
  return sum(a*x.sq() for a,x in zip(w,X))+t/D*sum(a*x for a,x in zip(w,X)).sq()
 X,Y=[[x-t for x in u] for u in rows];L=[-t]*3
 xp=2-t-sq(X);yp=2-t-sq(Y);e=-t-f(X,Y)
 Dt=xp*yp-e.sq()
 if xp.a<=0 or Dt.a<=0:return False
 Q=F(2,m[3])-t-sq(L)
 if Q.a<0:return False
 grid=[I(0),-t,t,-t/2,t/2,I(1/W)-t,I(A)-t,I(A/2)-t]
 for z in grid:
  P=[z]*3
  r=F(2,m[4])-t-sq(P)
  if r.a<0 or (-t-f(L,P)).abs_hi()**2>Q.a*r.a:continue
  h,j=-t-f(X,P),-t-f(Y,P)
  if (r-(yp*h.sq()+xp*j.sq()-2*e*h*j)/Dt).a>=0:return True
 return False

def shared_axis(m,b0,b1,c0,c1,d0,d1):
 # Trial P+{I,S,Q}. At fixed shift, evaluate only the lower charged corner.
 assert b0==b1 and c0==c1 and d0==d1 and m[2]>0
 b,c,d=b0,c0,d0
 p=F(2,m[3])-A*A
 if p<=0 or 1-A*(1-A)/p<0:return False
 t=1/(F(m[4],2)+1+(1-A)**2/p)
 w=[F(m[2],2),F(1,2),F(1,2)];W=sum(w);D=1-t*W
 if D<=0:return False
 def f(X,Y):
  return sum(a*x*y for a,x,y in zip(w,X,Y))+t/D*sum(a*x for a,x in zip(w,X))*sum(a*y for a,y in zip(w,Y))
 L=[-t]*3
 ff=f(L,L);k=F(2,m[1])-t-ff;q=F(2,m[3])-t-ff
 if min(k,q)<=0:return False
 ranks=[F(1,2), k/(k+q)]+[F(j,8) for j in range(1,8) if j!=4]
 trims=(1,F(1,2),0)
 for rank in ranks:
  l=-A*rank
  G=max(l*l/k,(l+A)**2/q);S=1+D*l/t
  for u,v,h in product(trims,repeat=3):
   B,C,E=u*b,v*c,h*d
   x=(S-(B+C)/2)/w[0];y=(S-E/2)/(w[0]+w[2])
   X=[x-t,B-t,C-t];Y=[y-t,E-t,y-t]
   a=2-t-f(X,X)-G;bvar=2-t-f(Y,Y)-G;r=-t-f(X,Y)-G
   if min(a,bvar)>=0 and r*r<=a*bvar:return True
 return False

def ref(m):
 return (1,m[1],0,m[4],m[3],1,1,1)
def capcheck(m,B,C,D,t):
 return endpoint(m,B,C,D,t) or endpoint(ref(m),B,D,C,t)

counts=[];types=[0,0];depth=0
for n in range(7,14):
 count=0;ini=0
 for k in range(1,n-5):
  for p in range(1,n-4-k):
   q=n-4-k-p
   if q<p:continue
   m=(1,k,0,q,p,1,1,1);ini+=1
   Q=[(F(0),A,F(0),A,F(0),A,0)]
   while Q:
    b0,b1,c0,c1,d0,d1,h=Q.pop();b=(b0+b1)/2;c=(c0+c1)/2;d=(d0+d1)/2
    if any(alt(z,b0,b0,u,u,x,x,pure) for z,u,v,x,y in ((m,c0,c1,d0,d1),(ref(m),d0,d1,c0,c1)) for pure in (False,True)):
     types[0]+=1
    elif any(all(capcheck(m,x,y,z,t+u*x+v*y+w*z) for x,y,z in product((b0,b1),(c0,c1),(d0,d1))) for _,t,u,v,w in laws(m,b,c,d)):
     types[1]+=1
    else:
     assert h<8,(m,b0,b1,c0,c1,d0,d1,h)
     if h%3==0:Q.extend(((b0,b,c0,c1,d0,d1,h+1),(b,b1,c0,c1,d0,d1,h+1)))
     if h%3==1:Q.extend(((b0,b1,c0,c,d0,d1,h+1),(b0,b1,c,c1,d0,d1,h+1)))
     if h%3==2:Q.extend(((b0,b1,c0,c1,d0,d,h+1),(b0,b1,c0,c1,d,d1,h+1)))
     continue
    count+=1;depth=max(depth,h)
 counts.append(count)
assert counts==[1,2,4,8,9,17,31] and types==[35,37] and depth==7
print("PASS P4 (2,2):",counts,types,depth)

counts=[];types=[0,0,0];depth=0
for n in range(8,14):
 count=0;ini=0
 for j in range(1,n-6):
  for k in range(1,n-4-j):
   for q in range(1,n-3-j-k):
    p=n-4-j-k-q
    if p<=0:continue
    m=(1,k,j,q,p,1,1,1);ini+=1
    Q=[(F(0),A,F(0),A,F(0),A,0)]
    while Q:
     b0,b1,c0,c1,d0,d1,h=Q.pop();b=(b0+b1)/2;c=(c0+c1)/2;d=(d0+d1)/2
     if shared_axis(m,b0,b0,c0,c0,d0,d0) or any(long_target(m,b0,b1 if s&1 else b0,c0,c1 if s&1 else c0,d0,d1 if s&2 else d0,s) for s in (0,1,2,3)):types[0]+=1
     elif any(alt(m,b0,b0,c0,c0,d0,d0,pure) for pure in (False,True)):types[1]+=1
     elif any(all(endpoint(m,x,y,z,t+u*x+v*y+w*z) for x,y,z in product((b0,b1),(c0,c1),(d0,d1))) for _,t,u,v,w in laws(m,b,c,d)):
      types[2]+=1
     else:
      assert h<13,(m,b0,b1,c0,c1,d0,d1,h)
      if h%3==0:Q.extend(((b0,b,c0,c1,d0,d1,h+1),(b,b1,c0,c1,d0,d1,h+1)))
      if h%3==1:Q.extend(((b0,b1,c0,c,d0,d1,h+1),(b0,b1,c,c1,d0,d1,h+1)))
      if h%3==2:Q.extend(((b0,b1,c0,c1,d0,d,h+1),(b0,b1,c0,c1,d,d1,h+1)))
      continue
     count+=1;depth=max(depth,h)
 counts.append(count)
assert counts==[1,4,10,33,45,142] and types==[174,0,61] and depth==12
print("PASS P4 (2, >=3):",counts,types,depth)
