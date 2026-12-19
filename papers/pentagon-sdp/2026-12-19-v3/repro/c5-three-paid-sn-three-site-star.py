
from itertools import product,combinations
from functools import lru_cache
from fractions import Fraction as F
A=F(577,985)
assert (2-A)**2<2
SPECIAL={(1,1,3,4,1,1,1),(1,1,3,5,1,1,1),(1,2,3,4,1,1,1),(1,3,3,3,1,1,1)}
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
def ge(x,r,s):
 return x<=0 or x*x<=r+s or (x*x-r-s)**2<=4*r*s
q=3; nloc=4+q
def dot(x,y):return sum(i*j for i,j in zip(x,y))
@lru_cache(None)
def laws(m,b):
 gs=(0,1,3,4)+(2,)*q
 M=[[F(2,m[i]) if i==j else A if (gs[i]-gs[j])%5 in (2,3) else F(0) for j in range(nloc)] for i in range(nloc)]
 for j,v in enumerate(b,4):M[0][j]=M[j][0]=v
 out=set()
 for s in range(1,1<<nloc):
  S=[i for i in range(nloc) if s>>i&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  p=[F(0)]*nloc
  for i,w in zip(S,z):p[i]=w/sum(z)
  assert min(p)>=0 and sum(p)==1
  t=1/sum(z);u=tuple(2*p[0]*p[j] for j in range(4,nloc))
  out.add((t,t-dot(u,b),u))
 return sorted(out)[:10]
@lru_cache(None)
def endpoint(m,b,t):
 if t<=0 or 2-q*t<=0:return False
 d=[F(2,x)-t for x in m]
 if min(d)<=0:return False
 scale=t/(2*(2-q*t))
 def f(X,Y):return dot(X,Y)/2+scale*sum(X)*sum(Y)
 L=(-t,)*q;E=(F(1),)*q
 k=d[1]-f(L,L);l=d[2]-f(L,L)
 if min(k,l)<0:return False
 vals=tuple(sorted(set(b)));cats=tuple(vals.index(x) for x in b);nc=len(vals)
 P0=(F(0),-t,t,-t/2,t/2,1-t,A-t,A/2-t,F(117,256)-t,F(41,128)-t,F(2,3)-t)
 if m in SPECIAL:
  P0+=tuple(v-t for v in (F(481,1024),F(463,1024),F(2,3),F(5,8),F(1,4),F(3,8),F(7,16),F(9,16),F(11,16),F(53,512),F(51,512),F(1,8),F(3,8),F(1,3),F(5,16),F(11,32),F(489,1024),F(273,512),F(75,128),F(2,5),F(1,2)))
 pivots=[]
 ratio=(2-A*m[2])/(4-A*A*m[2])*F(2,m[3]) if 4>A*A*m[2] else F(0)
 PU=tuple(F(2,m[3])-ratio*x-t for x in b)
 for P in (PU,)+tuple(tuple(u[c] for c in cats) for u in product(P0,repeat=nc)):
  pp=d[3]-f(P,P)
  if pp>=0 and (-t-f(L,P))**2<=l*pp:pivots.append((P,pp))
 C=(1,F(63,64),F(31,32),F(61,64),F(15,16),F(7,8),F(3,4),F(1,2),F(1,4),0) if m in SPECIAL else (1,F(1,2),0)
 for u in product(C,repeat=sum(v>0 for v in vals)):
  z=iter(u);kappa=tuple(F(0) if not v else v*next(z) for v in vals)
  I0=tuple(kappa[c]-t for c in cats);Iv=d[0]-f(I0,I0)
  if Iv<=0 or (-t-f(I0,L))**2>Iv*k:continue
  for P,pp in pivots:
   if (-t-f(I0,P))**2<=Iv*pp:return True
 return False
verts=[(F(0),)*(q-i)+(A,)*i for i in range(q+1)]
def chart(m,verts):
 mid=tuple(F(sum(col),len(verts)) for col in zip(*verts))
 done=set()
 l=sorted(set(laws(m,mid)+sum((laws(m,v)[:2] for v in verts),[])))
 for _,t,u in l:
  ts=tuple(t+dot(u,v) for v in verts)
  if ts in done:continue
  done.add(ts)
  if all(endpoint(m,v,s) for v,s in zip(verts,ts)):return True
 return False


def balanced_contact(m,verts):
 k,l,r=m[1:4]
 if l<=k and r<=2:return True
 Slo,SHi=min(map(sum,verts)),max(map(sum,verts))
 Qhi=max(dot(v,v) for v in verts);Qlo=max(Slo*Slo/3,sum(min(v[j] for v in verts)**2 for j in range(3)))
 umin,umax=2-SHi,2-Slo;vmin,vmax=4-Qhi,4-Qlo
 cmin=1/(k+umax**2/vmin);cmax=1/(k+umin**2/min(vmax,4-SHi**2/3))
 if (k,l,r)==(3,3,3):
  t1=1/(F(3,2)+2/(F(2,3)+A));cmax=min(cmax,t1/(2-3*t1))
 iv=max(k*vmin*cmin/2,(vmin-cmax*umax**2)/2)
 qv=F(2,l)-2*cmax
 if qv<0:return False
 W=[(F(j,144),)*3 for j in range(97)]
 if (k,l,r)==(3,3,3):
  L=(A,F(31,64),F(1,2),F(17,32),F(9,16),F(5,8),F(41,64),F(83,128),F(21,32),F(14804,22923),F(3701,7641))
  W+=product(L,repeat=3)
 for w in W:
  ex=2-sum(w)
  pv=F(2,r)-dot(w,w)/2-cmax*ex*ex/2
  if pv<0:continue
  ip=max(dot(b,w)+(2-sum(b))*cmax*ex for b in verts)/2
  qp=cmax*ex
  if ip*ip<=iv*pv and qp*qp<=qv*pv:return True
 return False

def contact(m,verts):
 if m==(1,3,3,3,1,1,1):return balanced_contact(m,verts)
 k,l,r=m[1:4]
 if l<=k and r<=2:return True
 Slo,SHi=min(map(sum,verts)),max(map(sum,verts))
 Qhi=max(dot(v,v) for v in verts);Qlo=max(Slo*Slo/3,sum(min(v[j] for v in verts)**2 for j in range(3)))
 umin,umax=2-SHi,2-Slo;vmin,vmax=4-Qhi,4-Qlo
 cmin=1/(k+umax**2/vmin);cmax=1/(k+umin**2/vmax)
 iv=k*vmin*cmin/2
 qv=F(2,l)-2*cmax
 if qv<0:return False
 for j in range(97):
  w=F(j,144);ex=2-3*w
  pv=F(2,r)-3*w*w/2-cmax*ex*ex/2
  if pv<0:continue
  ip=max(s*w+(2-s)*cmax*ex for s in (Slo,SHi))/2
  qp=cmax*ex
  if ip*ip<=iv*pv and qp*qp<=qv*pv:return True
 return False

def solvechart(m):
 work=[(tuple(verts),0)];n=0;maxdep=0
 while work:
  V,dep=work.pop();maxdep=max(dep,maxdep)
  if contact(m,V) or chart(m,V):n+=1;continue
  assert dep<8, (m,V,dep)
  i,j=max(combinations(range(4),2),key=lambda p:sum((a-b)**2 for a,b in zip(V[p[0]],V[p[1]])))
  mid=tuple((a+b)/2 for a,b in zip(V[i],V[j]))
  L=list(V);L[i]=mid;R=list(V);R[j]=mid
  work.extend(((tuple(L),dep+1),(tuple(R),dep+1)))
 return n,maxdep
counts=[];leaves=[];depths=[]
for n in range(7,14):
 pc=lc=md=0
 for k in range(1,n-5):
  for l in range(1,n-4-k):
   r=n-4-k-l
   m=(1,k,l,r,1,1,1)
   assert sum(m)==n and min(m)>0
   yes,depth=solvechart(m)
   pc+=1;lc+=yes;md=max(md,depth)
   laws.cache_clear();endpoint.cache_clear()
 counts.append(pc);leaves.append(lc);depths.append(md)
 print(n,pc,lc,md,flush=True)
assert counts==[1,3,6,10,15,21,28] and leaves==[1,3,6,10,19,21,39]
assert depths==[0,0,0,0,2,0,5]
print('PASS all 84 q=3 singleton-source three-paid stars, 99 tetrahedra')
