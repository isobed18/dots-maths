from fractions import Fraction as F
from itertools import combinations
from math import isqrt
D=10**11
def orbit(w):return min(z[i:]+z[:i] for i in range(5) for z in (w,w[::-1]))
def solve(A):
 n=len(A);T=[r[:]+[F(1)] for r in A]
 for i in range(n):
  k=next((j for j in range(i,n) if T[j][i]),None)
  if k is None:return None
  T[i],T[k]=T[k],T[i];p=T[i][i];T[i]=[v/p for v in T[i]]
  for j in range(n):
   if j!=i:
    p=T[j][i];T[j]=[u-p*v for u,v in zip(T[j],T[i])]
 return [r[-1] for r in T]
def floorroot(x):return F(isqrt(x.numerator*D*D//x.denominator),D)
def chord(r):
 if r==1:return F(0)
 return floorroot(2*(1-floorroot(r)-F(1,D)))
ans=[]
for n in range(5,14):
 count=0
 for S in combinations(range(1,n),4):
  m=tuple(b-a for a,b in zip((0,)+S,S+(n,)))
  if m!=orbit(m):continue
  d=[F(2,w) for w in m]
  A=[[d[i] if i==j else F(577,985) if (i-j)%5 in (2,3) else F(0) for j in range(5)] for i in range(5)]
  t=F(2,max(m[i]+m[(i+1)%5] for i in range(5)))
  for mask in range(1,32):
   J=[i for i in range(5) if mask>>i&1];v=solve([[A[i][j] for j in J] for i in J])
   if v is None or sum(v)==0 or any(z*sum(v)<0 for z in v):continue
   law=[z/sum(v) for z in v];value=1/sum(v)
   assert sum(law)==1 and all(z>=0 for z in law)
   assert sum(law[u]*A[i][j]*law[w] for u,i in enumerate(J) for w,j in enumerate(J))==value
   t=min(t,value)
  assert all(0<t<x for x in d)
  R=[t*t/((d[i]-t)*(d[(i+1)%5]-t)) for i in range(5)]
  assert all(0<z<=1 for z in R)
  assert sum(map(chord,R))>F(22,7)
  count+=1
 ans.append(count)
assert ans==[1,1,3,5,10,16,26,38,57]
print('PASS: exact directed chord sums >22/7 for all',sum(ans),'orbit representatives, orders 5–13:',ans)
