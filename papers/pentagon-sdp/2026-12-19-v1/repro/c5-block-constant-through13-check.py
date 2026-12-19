from fractions import Fraction as F
from itertools import combinations
from math import isqrt
def orbit(w):
 return min(z[i:]+z[:i] for i in range(5) for z in (w,w[::-1]))
def solve(A):
 n=len(A);T=[r[:]+[F(1)] for r in A]
 for i in range(n):
  k=next((j for j in range(i,n) if T[j][i]),None)
  if k is None:return None
  T[i],T[k]=T[k],T[i]
  p=T[i][i];T[i]=[v/p for v in T[i]]
  for j in range(n):
   if j!=i:
    p=T[j][i];T[j]=[u-p*v for u,v in zip(T[j],T[i])]
 return [r[-1] for r in T]

A=F(577,985)
assert F(0)<A and (2-A)**2<2
R=10**8
def h(r):
 if r>=1:return F(0)
 c=F(isqrt(r.numerator*R*R//r.denominator)+1,R)
 z=2*(1-c)
 return F(isqrt(z.numerator*R*R//z.denominator),R)
def uu(m,W,U):
 d=[F(2,k) for k in m]
 E=[tuple(sorted((i,W[(j+1)%5]))) for j,i in enumerate(W) if (i-W[(j+1)%5])%5 in (2,3)]
 chi=dict(zip(E,U))
 M=[[d[i] if i==j else chi.get((min(i,j),max(i,j)),A) if (i-j)%5 in (2,3) else F(0) for j in range(5)] for i in range(5)]
 # all accepted normalized stationary candidates are legitimate trials, no completeness needed.
 q=F(2,max(m[i]+m[(i+1)%5] for i in range(5)))
 for s in range(1,32):
  I=[i for i in range(5) if s>>i&1];x=solve([[M[i][j] for j in I] for i in I])
  if x is None or sum(x)<=0 or min(x)<0:continue
  q=min(q,1/sum(x))
 return q
full=[]
Wd5=[(0,1,2,3,4),(0,1,2,4,3),(0,1,3,4,2),(0,2,4,1,3)]
from itertools import permutations
def cycles(w):
 return {frozenset(tuple(sorted((w[i],w[(i+1)%5]))) for i in range(5))}
def geometric_orbit(w):
 return set().union(*(cycles(tuple((z+e*i)%5 for i in w)) for z in range(5) for e in (-1,1)))
O=[geometric_orbit(w) for w in Wd5]
assert [len(o) for o in O]==[1,5,5,1]
assert len(set.union(*O))==12 and sum(map(len,O))==12
assert set.union(*O)==set().union(*(cycles((0,)+w) for w in permutations(range(1,5))))
assert F(0)<A and (2-A)**2<2
# Only the aligned multiplicities can be reduced modulo the entire geometric D5.
for n in range(5,14):
 sweep=list(combinations(range(1,n),4))
 expect=0
 for W in Wd5:
  K=[(j,i,W[(j+1)%5]) for j,i in enumerate(W) if (i-W[(j+1)%5])%5 in (2,3)]
  N=len(K);J={x:j for j,(x,i,k) in enumerate(K)}
  count=0;depth=0;small=F(10);number=0
  for S in sweep:
   m=tuple(b-a for a,b in zip((0,)+S,S+(n,)));d=tuple(F(2,k) for k in m)
   if not N and m!=orbit(m):continue
   number+=1
   Q=[(tuple([F(0)]*N),tuple([A]*N),0)]
   while Q:
    L,U,Z=Q.pop();q=uu(m,W,U);assert q<min(d)
    H=F(0)
    for a,i in enumerate(W):
     j=W[(a+1)%5];b=L[J[a]] if a in J else F(0)
     u=max(F(0),q-b)
     H+=h(u*u/((d[i]-q)*(d[j]-q)))
    if H>F(22,7):
     count+=1;depth=max(depth,Z);small=min(small,H);continue
    assert N and Z<20,(W,m,L,U,H)
    r=max(range(N),key=lambda j:U[j]-L[j]);v=(U[r]+L[r])/2
    Q.extend(((L,U[:r]+(v,)+U[r+1:],Z+1),(L[:r]+(v,)+L[r+1:],U,Z+1)))
  full.append((number,count,depth,small))
 print(n,full[-4:],flush=True)
assert [p[1:3] for p in full[-4:]]==[(57,0),(500,2),(507,2),(521,2)]
print("all n=5..13 PASS")
