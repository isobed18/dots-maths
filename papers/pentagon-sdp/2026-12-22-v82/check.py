"""Exact no-total-weight q18 strongly balanced physical Schur shelf."""
from fractions import Fraction as F
from itertools import product
a=F(293,500)
Q=F(1507,500)
debit=4*a-2
p=1/a-F(3,2)
G=(range(3),range(3,5),(5,),(6,),range(7,9))
E=tuple((i,j) for L,H in zip(G,G[1:]+G[:1]) for i in L for j in H)
X,Y=(0,1,2,5),(0,1,2,6)
masks=tuple(sum(1<<i for L,k in zip(G,m) for i in L[:k]) for m in product(range(4),range(3),(0,),range(2),range(3)))
cap=F(3073,500)
eps=F(1249,10000)
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def rows(m):
 edges=tuple((i,j) for i,j in E if ((m>>i)^(m>>j))&1)
 n=9+len(edges)
 L=[];R=[]
 def add(v,r):L.append(v);R.append(r)
 add([-1]*9+[0]*(n-9),-Q)
 for T in (X,Y):add([-int(i in T) for i in range(n)],-1/a)
 for i in range(9):
  v=[-a*int((i,j) in E or (j,i) in E) for j in range(9)]+[0]*(n-9)
  v[i]=-2;add(v,-1)
  v=[0]*n;v[i]=2;de=0
  for h,(j,k) in enumerate(edges):
   if i==j or i==k:v[k if i==j else j]=a;v[9+h]=F(1,2);de+=1
  add(v,1+de*a/2)
 for i in (0,1,2,5,6):
  v=[0]*n;v[i]=-1;add(v,-p)
 return L,R,n,edges
def verified(m,record):
 A,b,n,_=rows(m)
 d=[F(int(i>=9)) for i in range(n)]
 ub=F(0)
 for i,z in record:
  assert type(z)==int and z>=0
  y=F(z,10**9)
  ub+=y*b[i]
  d=[u-y*v for u,v in zip(d,A[i])]
 return ub+sum(max(0,x)*(F(1,2) if j<9 else a) for j,x in enumerate(d))
def need(m):return len(rows(m)[-1])*a>=cap
# Each line is a nonnegative outward dual; exact coefficient rest is paid on the variable box.
CERT={7: [(0, 3516000000), (1, 484000000), (4, 2000000000), (6, 2000000000), (8, 2000000000)],
 67: [(0, 2758150945),
      (2, 827698110),
      (4, 1499817699),
      (6, 1499817699),
      (10, 500182301),
      (12, 500182301),
      (14, 292893172),
      (16, 1707106828)],
 71: [(0, 4000000000),
      (2, 688000000),
      (10, 2000000000),
      (12, 2000000000),
      (14, 2000000000),
      (18, 2000000000),
      (20, 2000000000)],
 75: [(0, 2548515634),
      (1, 1102226992),
      (4, 1753000442),
      (6, 1753000442),
      (8, 1636489529),
      (10, 363510471),
      (12, 246999558),
      (14, 1471863187),
      (16, 843001903)],
 79: [(0, 4000000000), (12, 2000000000), (14, 2000000000), (18, 2000000000), (20, 2000000000)],
 88: [(0, 1172000000),
      (2, 1172000000),
      (10, 2000000000),
      (12, 2000000000),
      (13, 1172000000),
      (16, 2000000000),
      (25, 969208000)],
 89: [(0, 2344000000), (2, 1656000000), (4, 2000000000), (6, 2000000000), (8, 2000000000), (16, 2000000000)],
 91: [(0, 2344000000), (1, 1656000000), (4, 2000000000), (6, 2000000000), (8, 2000000000), (14, 2000000000)],
 95: [(0, 1172000000),
      (1, 1172000000),
      (14, 2000000000),
      (15, 1172000000),
      (18, 2000000000),
      (20, 2000000000),
      (24, 969208000)],
 152: [(0, 4000000000), (10, 2000000000), (12, 2000000000), (18, 2000000000)],
 199: [(0, 3293881190),
       (4, 499376811),
       (6, 499376811),
       (8, 499376811),
       (10, 1207988378),
       (12, 1207988378),
       (14, 1500623189),
       (16, 499376811),
       (20, 1500623189)],
 216: [(0, 4000000000), (10, 2000000000), (12, 2000000000), (16, 2000000000), (18, 2000000000)],
 217: [(0, 2548515634),
       (2, 1102226992),
       (4, 1636489529),
       (6, 1753000442),
       (8, 1753000442),
       (14, 843001903),
       (16, 1471863187),
       (18, 246999558),
       (20, 363510471)],
 392: [(0, 4000000000), (10, 2000000000), (18, 2000000000), (20, 2000000000)],
 408: [(0, 4000000000),
       (1, 688000000),
       (10, 2000000000),
       (12, 2000000000),
       (18, 2000000000),
       (20, 2000000000)],
 409: [(0, 3432923257),
       (1, 283538371),
       (2, 283538371),
       (6, 2000000000),
       (8, 2000000000),
       (14, 1858230814),
       (16, 1858230814)],
 456: [(0, 3293881190),
       (4, 499376811),
       (6, 499376811),
       (8, 499376811),
       (10, 1500623189),
       (14, 499376811),
       (16, 1500623189),
       (18, 1207988378),
       (20, 1207988378)],
 472: [(0, 4000000000),
       (1, 688000000),
       (10, 2000000000),
       (12, 2000000000),
       (16, 2000000000),
       (18, 2000000000),
       (20, 2000000000)],
 473: [(0, 2758150945),
       (1, 827698110),
       (6, 1499817699),
       (8, 1499817699),
       (14, 1707106828),
       (16, 292893172),
       (18, 500182301),
       (20, 500182301)]}
def cuts():
 assert len(set(masks))==len(masks)==72
 assert set(CERT)=={m for m in masks if need(m)}
 bound=max(verified(m,record) for m,record in CERT.items())
 assert bound<cap
 k,left=divmod(cap,a)
 slack=(2-eps)**2-(k*a*a+left**2)
 assert slack>0
 print('cuts',len(masks),'dual',len(CERT),'max bound',bound,'spectral slack',slack)
 return bound,slack
def raw(lo=F(13,16)):
 B=[tuple(j for j in range(9) if (i,j) in E or (j,i) in E) for i in range(9)]
 def vec(S,i):return [a*int(j in S)-debit*int(j==i) for j in range(9)]
 res=[]
 for i,j in product((-1,*X),(-1,*Y)):
  u,v=vec(X,i),vec(Y,j)
  # The sign walls of g and the comparisons of its two neighbor sums.
  rays=list(zip(u,v))+[(sum(u[k] for k in S),sum(v[k] for k in S)) for S in B]
  T=sorted(set([lo,F(1)]+[x/y for x,y in rays if y and lo<x/y<1]))
  for l,h in zip(T,T[1:]):
   t=(l+h)/2
   assert not u[6] and not v[5]
   C=[2-dot(u,u)/2,dot(u,v)-a*u[5]*v[6]/2,2-dot(v,v)/2]
   for S in B:
    s=1 if sum(u[k]-t*v[k] for k in S)>=0 else -1
    J=[k for k in S if s*(u[k]-t*v[k])>0]
    x,y=a*sum(u[k] for k in J),a*sum(v[k] for k in J)
    C[0]-=x*x/(4*eps);C[1]+=2*x*y/(4*eps);C[2]-=y*y/(4*eps)
   vmin=lambda t:C[0]+C[1]*t+C[2]*t*t
   probe=[l,h]
   if C[2]>0 and l< -C[1]/(2*C[2]) <h:probe.append(-C[1]/(2*C[2]))
   res.append(min(map(vmin,probe)))
 print('ratio',lo,'exact quadratic regions',len(res),'min raw margin',min(res))
 return res
if __name__=='__main__':
 cuts()
 rr=raw()
 assert min(rr)>0
