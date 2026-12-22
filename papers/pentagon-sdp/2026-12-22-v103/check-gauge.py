"""Q276: 1.9 AB budget, five coordinate-deletion banks and pressure boxes."""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from math import lcm
p=Path(__file__).with_name('check-order.py')
assert sha256(p.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
z=run_path(str(p));I,E,A,B,mat,pd,cut=[z[k]for k in ('I','E','A','B','mat','pd','cut')]
AB=[(i,j)for i,j in E if ((A>>i&1 and B>>j&1)or(B>>i&1 and A>>j&1))]
def deletion(d):
 J=tuple(i for i in I if i!=d);J0=J[:-1];bad=[];nh=nv=0
 for s in range(1<<len(J0)):
  m=sum(1<<i for k,i in enumerate(J0)if s>>k&1);M=mat(m,0,276)
  if pd(cut(M,J)):continue
  nh+=1;ee=[(i,j)for i,j in AB if (m>>i^m>>j)&1]
  if 293*len(ee)<=950:bad.append(m);continue
  for i,j in ee:M[i][j]=M[j][i]=0
  fl=False
  for Y in combinations(ee,3):
   for i,j in Y:M[i][j]=M[j][i]=293
   for i,j in set(ee)-set(Y):
    M[i][j]=M[j][i]=71;fl |= not pd(cut(M,J));nv+=1;M[i][j]=M[j][i]=0
   for i,j in Y:M[i][j]=M[j][i]=0
  if fl:bad.append(m)
 return nh,nv,bad
assert [deletion(k)for k in(2,8,3,10,4)]==[(4,240,[]),(4,240,[]),(10,600,[]),(10,600,[]),(10,480,[389,900,901])]
a=F(293,500); h=F(207,1000); T=F(19,10)
def V(n,t):
 if t>=n*a:return [(a,)*n]
 k=t//a;rr=t-k*a
 return [tuple(a if i in S else rr if i==j else F(0)for i in range(n))for S in combinations(range(n),k)for j in ([None] if rr==0 else [i for i in range(n)if i not in S])]
def min_pivot(R):
 R=[list(map(F,r))for r in R];m=None
 for i in range(len(R)):
  a0=R[i][i];assert a0>0;m=a0 if m is None else min(m,a0)
  for j in range(i+1,len(R)):
   for k in range(i+1,len(R)):R[j][k]-=R[j][i]*R[i][k]/a0
 return m
J=tuple(i for i in I if i!=4);tabs=[]
L=[F(i,20)for i in range(6)]+[a];S=[F(0),F(4,5),F(1),2*a]
assert F(707,1000)**2<F(1,2)
for m,j in [(389,0),(900,9)]:
 N=mat(m,0,276);rec=[]
 for l0,l1 in zip(L,L[1:]):
  for s0,s1 in zip(S,S[1:]):
   u=h+min(s*max(F(0),2-a-s-l1)/8 for s in (s0,s1))
   cap=(2*(1-2*u)+a*T/2)/(1-a*u+a/2)
   assert 0<u<F(1,2) and cap>0 and -4+a*a*T/2<0
   for w,v in product(V(3,cap),V(2,s1)):
    t=lcm(*(x.denominator for x in w+v+(l0,)));Q=[[i*t for i in r]for r in N]
    for (i,b),k in zip(((j,1),(j,5),(j,6),(3,7),(10,7),(j,7)),w+v+(l0,)):
     Q[i][b]=Q[b][i]=int(500*t*k)
    rec.append(min_pivot(cut(Q,J[1:]+J[:1]))/t)
 tabs.append((len(rec),min(rec)))
assert tabs==[(90,F(8191966099573637170949220073342000,905517629361465948593866678230671))]*2
print('q276 gauge exact deletions PASS; pressure box minima',tabs)
