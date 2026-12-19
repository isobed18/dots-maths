#!/usr/bin/env python3
"""Exact Type-5 ordinary collars. Standard library only."""
from fractions import Fraction as F
from itertools import product, combinations
N=12; R=range(N)
G=(338,645,3082,788,3081,3392,673,1346,169,2122,180,564)
E=[(i,j) for i in R for j in R if i<j and G[i]>>j&1]
bad=(677,685,692,693,701,948,949)
U1=(3,4);U2=(0,8)
V={
677:(5,-6,5,-2,-1,6,-6,6,-4,5,-4,-4),
685:(5,-6,4,2,-2,6,-6,6,-5,4,-4,-4),
692:(-1,-4,6,-4,5,5,-4,5,-2,6,-6,-6),
693:(4,-6,6,-4,4,6,-6,6,-4,6,-6,-6),
701:(4,-6,4,1,2,6,-6,6,-5,4,-5,-5),
948:(-2,-4,6,-5,5,4,-4,4,2,6,-6,-6),
949:(2,-5,6,-5,4,4,-5,4,1,6,-6,-6)}
UNIT=10**6; EDGE=585787
assert EDGE%23==0 and 2*UNIT%23
assert F(EDGE-1,UNIT)**2-4*F(EDGE-1,UNIT)+2>0
assert F(EDGE,UNIT)**2-4*F(EDGE,UNIT)+2<0
def inverse_one(A,I):
 B=[[A[i][j] for j in I]+[1] for i in I];prev=1;n=len(B)
 for i in range(n-1):
  p=B[i][i];assert p
  for j in range(i+1,n):
   for k in range(i+1,n+1):
    q,r=divmod(p*B[j][k]-B[j][i]*B[i][k],prev);assert not r
    B[j][k]=q
   B[j][i]=0
  prev=p
 x=[F(0)]*n
 for i in reversed(range(n)):
  x[i]=(F(B[i][-1])-sum(B[i][j]*x[j] for j in range(i+1,n)))/B[i][i]
 return x
def pd(A):
 A=[r[:] for r in A]; prev=1
 for i in range(len(A)):
  p=A[i][i]
  if p<=0:return False
  for j in range(i+1,len(A)):
   for k in range(j,len(A)):
    q,r=divmod(p*A[j][k]-A[i][k]*A[j][i],prev);assert not r
    A[j][k]=A[k][j]=q
  prev=p
 return True
for s in bad:
 ticks=1080 if s==693 else 7500 if s in (685,948) else 7200
 EPS=F(ticks,UNIT)
 A=[[2*UNIT*(i==j)+EDGE*((G[i]>>j&1) and (((s>>i)^(s>>j))&1)) for j in R] for i in R]
 def restrict(i):
  L=[j for j in R if j!=i];b=L.pop()
  C=[[A[j][k]-4*ticks*(j==k) for k in R] for j in R]
  return [[C[j][k]-C[j][b]-C[b][k]+C[b][b] for k in L] for j in L]
 U=set(U1 if s in (677,685,701) else U2 if s in (692,948,949) else U1+U2)
 P=[i for i in R if i not in U and s>>i&1];Q=[i for i in R if i not in U and not s>>i&1]
 assert all(pd(restrict(i)) for i in P+Q)
 z=V[s];assert sum(z)==0
 assert all(z[i]>0 for i in P) and all(z[i]<0 for i in Q)
 assert sum(z[i]*A[i][j]*z[j] for i in R for j in R)+4*ticks*sum(c*c for c in z)<0
 vals={}
 for p in range(1,1<<N):
  I=[i for i in R if p>>i&1]
  x=inverse_one(A,I)
  if min(x)>0:vals[p]=1/(UNIT*sum(x))
 def energy(deleted):
  return min(q for p,q in vals.items() if not p&deleted)
 l=energy(0)
 gaps1=[energy(1<<i)-l for i in U]
 gaps2=[energy((1<<i)|(1<<j))-l for i,j in product(P,Q)]
 assert min(gaps1+gaps2)>EPS
 print(s,"capacity",l,"weak gap ≥",min(gaps1),"mixed gap ≥",min(gaps2),
       "radius",EPS,"all collar certificates pass")


# Entire noncentral cut-support boxes: exact strict stable deletions.
def cut_graph(g,s):
 return tuple(g[i]&((4095^s) if s>>i&1 else s) for i in R)
def proj_int(g,r=None):
 I=[i for i in R if i!=r]; k=I.pop()
 word=lambda i,j:g[i]>>j&1
 return [[1000*(1+(i==j))+293*(word(i,j)-word(i,k)-word(k,j)) for j in I] for i in I]
for s in (677,685,692,701,948,949):
 boxes={cut_graph(cut_graph(G,s),t) for t in range(2048)}
 unstable=set()
 for W in sorted(boxes):
  if pd(proj_int(W)):continue
  unstable.update(i for i in R if not pd(proj_int(W,i)))
 wanted=set(U1 if s in (677,685,701) else U2)
 assert unstable==wanted
 i,j=sorted(wanted)
 assert G[i]>>j&1
 print(s,len(boxes),"distinct subcuts; possible unstable deletions",sorted(unstable))


assert {s for s in range(2048) if not pd(proj_int(cut_graph(G,s)))}==set(bad)
assert all(pd(proj_int(cut_graph(G,s),i)) for s in bad for i in R if i not in {0,3,4,8})
assert all(G[i]>>j&1 for i,j in [(0,4),(3,8),(0,8),(3,4)])
print("All nonadverse cut supports and all stable deletions pass outer cap")

SLABS={(1,2):27,(5,11):27,(6,9):27,(7,10):27,
       (1,7):177,(2,10):177,(5,6):177,(9,11):177,(2,11):213,(6,7):213}
def slab_proj(s,r,e,u):
 I=[i for i in R if i!=r]; k=I.pop()
 def wt(i,j):
  if G[i]>>j&1 and ((s>>i)^(s>>j))&1:
   return 1000*u if tuple(sorted((i,j)))==e else 585787
  return 0
 return [[2000000*(1+(i==j))+wt(i,j)-wt(i,k)-wt(k,j) for j in I] for i in I]
for e,u in SLABS.items():
 assert G[e[0]]>>e[1]&1
 C={i for s in bad for i in (0,3,4,8) if not pd(proj_int(cut_graph(G,s),i)) and not pd(slab_proj(s,i,e,u))}
 assert len(C)<=2 and all(G[i]>>j&1 for i,j in combinations(sorted(C),2))
 print("single-edge slab",e,u,"unstable",sorted(C))
print("All nonadverse cut supports and all stable deletions pass outer cap")

