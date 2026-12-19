#!/usr/bin/env python3
"""Sharp uniform negative-type caps for the eight four-regular link graphs."""
from collections import defaultdict
from itertools import combinations, combinations_with_replacement
from fractions import Fraction as F

n=12;I=list(range(n));P=list(combinations(I,2))
S=sorted([0]+[1<<i for i in range(5)]+[(1<<i)|(1<<((i+2)%5)) for i in range(5)])
def profile(G):
 return tuple(tuple(sorted(((G[i]&G[j]).bit_count(),G[i]>>j&1) for j in I if j!=i)) for i in I)
def iso(G,H,U,V):
 C=[[j for j in I if U[i]==V[j]] for i in I];O=sorted(I,key=lambda i:len(C[i]));L=[]
 def rec(h,mask):
  if h==n:return 1
  i=O[h];s=0
  for j in C[i]:
   if mask>>j&1 or any(((G[i]>>u)^(H[j]>>v))&1 or (G[i]&G[u]).bit_count()!=(H[j]&H[v]).bit_count() for u,v in zip(O[:h],L)):continue
   L.append(j);s+=rec(h+1,mask|1<<j);L.pop()
  return s
 return rec(0,0)
def maximal(G):return all((G[i]>>j&1) or G[i]&G[j] for i,j in P)
def census():
 groups=defaultdict(list);profiles=total=max_total=0
 for pat in combinations_with_replacement(S,7):
  if any(sum(p>>i&1 for p in pat)!=2 for i in range(5)):continue
  profiles+=1
  G=[(1<<((i+1)%5))|(1<<((i-1)%5))|sum(1<<(j+5) for j,p in enumerate(pat) if p>>i&1) for i in range(5)]+list(pat)
  R=[0]*5+[4-p.bit_count() for p in pat]
  def go(i):
   nonlocal total,max_total
   if i==n:
    assert not any(R) and all(g.bit_count()==4 for g in G)
    total+=1;max_total+=maximal(G)
    U=profile(G);bucket=groups[tuple(sorted(U))]
    if not any(iso(G,H,U,V) for H,V in bucket):bucket.append((tuple(G),U))
    return
   available=[j for j in range(i+1,n) if R[j] and not G[i]&G[j]]
   d=R[i]
   for X in combinations(available,d):
    R[i]=0
    for j in X:G[i]|=1<<j;G[j]|=1<<i;R[j]-=1
    if all(R[j]<=sum(R[l]>0 and not G[j]&G[l] for l in range(i+1,n) if j!=l) for j in range(i+1,n)):go(i+1)
    for j in X:G[i]^=1<<j;G[j]^=1<<i;R[j]+=1
    R[i]=d
  go(5)
 return profiles,total,max_total,sorted((G,iso(G,G,U,U)) for Q in groups.values() for G,U in Q)
profiles,total,ma,R=census()
assert (profiles,total,ma,len(R))==(36,455,120,8)
classes=[(114,645,3082,788,3081,897,1665,2146,3112,106,340,404),(114,1541,2186,788,3081,1409,1409,612,2152,2186,114,788),(114,1541,2186,788,3081,3201,1793,804,2248,202,114,308),(338,645,3082,788,3081,1856,2209,1346,169,2090,180,596),(338,645,3082,788,3081,3392,673,1346,169,2122,180,564),(338,1541,2186,788,3081,1856,2209,1348,169,2090,178,596),(338,1541,2186,788,3081,3840,2689,1348,169,106,178,116),(402,1541,2186,788,3081,1920,3456,101,105,2090,114,596)]
assert [G for G,u in R]==classes and [u for G,u in R]==[16,128,16,8,4,16,48,8]
assert [i for i,G in enumerate(classes) if maximal(G)]==[6,7]

WINDOWS={1:(535898,535899),2:(571884,571885),3:(559972,559973),
         4:(571011,571012),5:(535898,535899),6:(535898,535899)}
ACTIVE={1:(917,),2:(630,884,1813,1925),3:(820,1845),4:(854,1876),
        5:(693,),6:(1876,),7:(250,374,1876),8:(629,1940)}
def factor(i,t):
 return {1:t*t-8*t+4,2:t**4+6*t**3-2*t*t-8*t+4,
         3:t**6+34*t**5-42*t**4-208*t**3+144*t*t+160*t-96,
         4:t**5+4*t**4-48*t**3+40*t*t+48*t-32,
         5:t*t-8*t+4,6:t*t-8*t+4}[i]
def polynomial(i,t):
 f=factor(i,t)
 return {1:4*(t*t-4)**2*(t+6)*(t*t-4*t-4)*(t*t+4*t-4)*f,
         2:512*(t**3-11*t*t+4*t+12)*f,
         3:-16*(t*t-4)**2*f,
         4:2*(t*t-4)*(t**4-14*t**3-80*t*t-16*t+96)*f,
         5:4*(t*t-4)*(t+6)*(t**3-6*t*t-4*t+8)*(t**3+6*t*t-4*t-8)*f,
         6:4*(t*t-4)**2*(t+6)*(3*t*t-4)**2*f}[i]
def proj(g,s):
 H=[row&((4095^s) if s>>i&1 else s) for i,row in enumerate(g)]
 return [[(H[i]>>j&1)-(H[i]>>11&1)-(H[11]>>j&1) for j in range(11)] for i in range(11)]
def scale(B,p,q):
 return [[2*q*(1+(i==j))+p*B[i][j] for j in range(11)] for i in range(11)]
def positives(A):
 """Return number of positive leading pivots (all earlier positive)."""
 A=[r[:] for r in A];prev=1
 for i in range(len(A)):
  d=A[i][i]
  if d<=0:return i,d
  for j in range(i+1,len(A)):
   for k in range(j,len(A)):
    q,r=divmod(d*A[j][k]-A[j][i]*A[i][k],prev);assert not r
    A[j][k]=A[k][j]=q
  prev=d
 return len(A),prev
def det(A):
 """Plain exact elimination with pivoting, only for polynomial interpolants."""
 M=[[F(x) for x in r] for r in A];p=1
 for i in range(len(M)):
  j=next((j for j in range(i,len(M)) if M[j][i]),None)
  if j is None:return 0
  if j!=i:M[i],M[j]=M[j],M[i];p=-p
  d=M[i][i];p*=d
  for j in range(i+1,len(M)):
   if M[j][i]:
    z=M[j][i]/d
    for k in range(i+1,len(M)):M[j][k]-=z*M[i][k]
 return p
def add(x,y):return x[0]+y[0],x[1]+y[1]
def sub(x,y):return x[0]-y[0],x[1]-y[1]
def mul(x,y):return x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0]
def sign(x):
 if x==(0,0):return 0
 a,b=x
 if a>=0 and b>=0:return 1
 if a<=0 and b<=0:return -1
 return 1 if ((a*a>2*b*b)==(a>0)) else -1
def div(x,y):
 z=mul(x,(y[0],-y[1]));d=y[0]**2-2*y[1]**2
 p,r=divmod(z[0],d);q,s=divmod(z[1],d)
 assert not r and not s
 return p,q
def physical(B):
 M=[[(2*(1+(i==j))+2*B[i][j],-B[i][j]) for j in range(11)] for i in range(11)]
 prev=(1,0)
 for i in range(11):
  d=M[i][i]
  if not sign(d):
   assert i==10
   return True
  assert sign(d)>0
  for j in range(i+1,11):
   for k in range(j,11):
    M[j][k]=M[k][j]=div(sub(mul(d,M[j][k]),mul(M[j][i],M[i][k])),prev)
  prev=d
 return False
assert F(585787,10**6)**2-4*F(585787,10**6)+2<0 # rational above physical endpoint
assert F(571885,10**6)**2-4*F(571885,10**6)+2>0 # largest upper bracket lies below it
for i,g in enumerate(classes,1):
 active=[]
 for s in range(1<<11):
  B=proj(g,s)
  if i>=7:
   if physical(B):active.append(s)
   continue
  L,U=WINDOWS[i]
  k,d=positives(scale(B,U,10**6))
  if k==11:continue
  assert k==10 and d<0
  assert positives(scale(B,L,10**6))[0]==11
  for t in range(12):assert det(scale(B,t,1))==polynomial(i,t)
  assert factor(i,F(L,10**6))*factor(i,F(U,10**6))<0
  active.append(s)
 assert tuple(active)==ACTIVE[i]
 print(i,"2048 exact cuts",active)
print("PASS eight exact census representatives and sharp uniform caps")


# Type 4: exact proper-deletion masks at the physical endpoint.
def strict_delete(g,s,r):
 H=[row&((4095^s) if s>>i&1 else s) for i,row in enumerate(g)]
 J=[i for i in range(12) if i!=r]; base=J.pop()
 B=[[(H[i]>>j&1)-(H[i]>>base&1)-(H[base]>>j&1) for j in J] for i in J]
 M=[[(2*(1+(i==j))+2*B[i][j],-B[i][j]) for j in range(10)] for i in range(10)]
 prev=(1,0)
 for i in range(10):
  d=M[i][i]
  if sign(d)<=0:return False
  for j in range(i+1,10):
   for k in range(j,10):
    M[j][k]=M[k][j]=div(sub(mul(d,M[j][k]),mul(M[j][i],M[i][k])),prev)
  prev=d
 return True
type4=classes[3]
eligible=(693,852,854,980,1874,1876,1878)
def phystate(B):
 M=[[(2*(1+(i==j))+2*B[i][j],-B[i][j]) for j in range(11)] for i in range(11)]
 prev=(1,0)
 for i in range(11):
  d=M[i][i]
  if sign(d)<=0:
   assert i==10
   return sign(d)
  for j in range(i+1,11):
   for k in range(j,11):
    M[j][k]=M[k][j]=div(sub(mul(d,M[j][k]),mul(M[j][i],M[i][k])),prev)
  prev=d
 return 1
states={s:phystate(proj(type4,s)) for s in range(2048)}
assert tuple(s for s,v in states.items() if v<=0)==eligible
assert states[693]==0 and all(states[s]<0 for s in eligible[1:])
miss={i:tuple(s for s in eligible if not strict_delete(type4,s,i)) for i in range(12)}
assert miss=={i:((1874,1878) if i==2 else (852,980) if i==7 else ()) for i in range(12)}
assert all(not s&1 for s in miss[2]+miss[7])
assert all(s>>10&1 for s in miss[2]) and all(not s>>10&1 for s in miss[7])
print("PASS type 4 simultaneous-instability exclusion")

