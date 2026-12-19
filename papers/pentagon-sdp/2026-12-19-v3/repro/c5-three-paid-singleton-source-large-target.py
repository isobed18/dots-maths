#!/usr/bin/env python3
"""Three paid pairs from an original singleton to a class of size >=4."""
from itertools import product
from functools import lru_cache
from fractions import Fraction as F
A=F(577,985)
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
def dot(x,y):return sum(a*b for a,b in zip(x,y))
@lru_cache(None)
def trials(m,b):
 gs=(0,1,3,4,2,2,2,2)
 M=[[F(2,m[i]) if i==j else A if (gs[i]-gs[j])%5 in (2,3) else F(0) for j in range(8)] for i in range(8)]
 for j,v in enumerate(b,5):M[0][j]=M[j][0]=v
 out=set()
 for s in range(1,256):
  S=[i for i in range(8) if s>>i&1]
  z=solve([[M[i][j] for j in S] for i in S])
  if z is None or min(z)<0 or sum(z)<=0:continue
  p=[F(0)]*8
  for i,w in zip(S,z):p[i]=w/sum(z)
  assert min(p)>=0 and sum(p)==1
  t=1/sum(z);u=tuple(2*p[0]*p[j] for j in range(5,8))
  out.add((t,t-dot(u,b),u))
 return sorted(out)[:8]
@lru_cache(None)
def complete(m,b,t):
 W0=F(m[4],2); W=W0+F(3,2); di=2-t; dk=F(2,m[1])-t; dq=F(2,m[2])-t;dp=F(2,m[3])-t
 if min(di,dk,dq,dp,1-t*W)<=0:return False
 wt=(W0,F(1,2),F(1,2),F(1,2)); fac=t/(1-t*W)
 def shifted(e): return tuple(v-t for v in e)
 def f(U,V):return sum(w*u*v for w,u,v in zip(wt,U,V))+fac*dot(wt,U)*dot(wt,V)
 L=(-t,)*4; k=dk-f(L,L);q=dq-f(L,L)
 if min(k,q)<0:return False
 vals=tuple(sorted(set(b)));cats=tuple(vals.index(x) for x in b); nc=len(vals)
 iset=(A,A/2,0,t,1/W,2*t,F(1,3),F(2,3),F(1,4))
 pset=(0,1/W,A,A/2,t,2*t,F(1,4),F(1,3),F(2,3),F(1,2))
 Ps=[]
 def addP(e):
  P=shifted(e);pr=dp-f(P,P)
  if pr>=0 and (-t-f(P,L))**2<=pr*q:Ps.append((P,pr))
 for v in pset:addP((v,)*4)
 for v,w in product(pset,repeat=2):
  addP((v,w,w,w))
 for tup in product((0,F(1,2),1),repeat=nc):
  coeff=tuple(b[j]*tup[cats[j]] for j in range(3))
  addP(((1-sum(coeff)/2)/W0,*coeff))
 Io=[]
 for factors in product((1,F(1,2),0),repeat=nc):
  tail=tuple(factors[cats[j]]*b[j] for j in range(3))
  for x in ((1-sum(tail)/2)/W0,*iset):
   U=shifted((x,*tail));iv=di-f(U,U)
   if iv>=0 and (-t-f(U,L))**2<=iv*k:Io.append((U,iv))
 for U,iv in Io:
  for P,pr in Ps:
   if (-t-f(U,P))**2<=iv*pr:return True
 return False

T=tuple((F(0),)*(3-i)+(A,)*i for i in range(4))
def check(m,V):
 mid=tuple(sum(col)/4 for col in zip(*V))
 opts=sorted(set(trials(m,mid)+sum((trials(m,v)[:3] for v in V),[])))
 done=set()
 for _,t,u in opts:
  ts=tuple(t+dot(v,u) for v in V)
  if ts in done:continue
  done.add(ts)
  if all(complete(m,v,w) for v,w in zip(V,ts)):return True
 return False
counts=[]
for n in range(8,14):
 count=0
 for q0 in range(1,n-6):
  for k in range(1,n-5-q0):
   for l in range(1,n-4-q0-k):
    r=n-4-q0-k-l;m=(1,k,l,r,q0,1,1,1)
    assert min(m)>0 and sum(m)==n
    assert check(m,T),m
    count+=1
    trials.cache_clear();complete.cache_clear()
 print(n,count,flush=True)
 counts.append(count)
assert counts==[1,4,10,20,35,56]
print("PASS 126 singleton-source three-mark stars with original target size >=4")
