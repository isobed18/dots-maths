#!/usr/bin/env python3
"""E10 actual O1033, all three strict omission-deleted tangents."""

from itertools import combinations,product
from fractions import Fraction as Q
from math import lcm

A,B,C,D,F = (1+512),(2+32+64),(4+256),(8+1024),(16+128)
I=tuple(range(11)); full=(1<<11)-1
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
def bs(m):return tuple(i for i in I if (m>>i)&1)
groups=A,B,C,D,F
for k,g in enumerate(groups):
 assert all(G[i]==(groups[k-1]|groups[(k+1)%5])for i in bs(g))
def cut(M,S):
 w=S[-1]
 return [[M[i][j]-M[i][w]-M[w][j]+M[w][w]for j in S[:-1]]for i in S[:-1]]
def pd(H):
 prev=1
 for i,row in enumerate(H):
  p=row[i]
  if p<=0:return False
  for j in range(i+1,len(H)):
   for k in range(i+1,len(H)):
    n,r=divmod(p*H[j][k]-H[j][i]*row[k],prev)
    assert not r
    H[j][k]=n
  prev=p
 return True

a=Q(293,500); delta=2-3*a; p=1/a-1; s=2-1/a; L=2/(1+a)
def cross(m,i,j):return ((m>>i)^(m>>j))&1
def vv(E,T,f=None):
 if f is None:f=[Q(0)]*len(E)
 T=min(T-sum(f),sum(a-u for u in f));assert T>=0
 if not E: return [()]
 out=set()
 for j in range(len(E)):
  for k in product(range(2),repeat=len(E)-1):
   a0=list(k[:j])+[0]+list(k[j:]);r=[v*(a-b) for v,b in zip(a0,f)]
   r[j]=T-sum(r)
   if not 0<=r[j]<=a-f[j]:continue
   out.add(tuple(x+y for x,y in zip(r,f)))
 return sorted(out)

from collections import Counter
from functools import lru_cache
from math import isqrt
@lru_cache(None)
def capbc(uh,c,credit):
 def g(t):return t*(1-a*uh-min(t,a)/2-(c-Q(1,2))*max(0,t-a))
 def mn(W):
  return min(min(g(x)+g(y)+g(W-x-y)for x,y in product((0,a,2*a),repeat=2)if 0<=W-x-y<=2*a), min(g(x)+g(y)+g(w)for x,y,w in product((0,a,2*a),repeat=3)if x+y+w>=W))
 i,j=0,3516
 while j-i>1:
  k=(i+j)//2
  if Q(k,1000)>6*a or mn(Q(k,1000))>4*(1-c)-credit:j=k
  else:i=k
 return min(6*a,Q(j,1000))
@lru_cache(None)
def capab(ulo,uhi,Blo,Clo,Wlo):
 lo,hi=0,1758
 def rem(W):
  D=3*a-W;E=6*a-Wlo
  return D*(1-a*Clo+max(ulo*(D-a),uhi*(D-a))+E/2)-(2*a*Blo-2+4*ulo)
 if rem(0)<0:return Q(-1)
 while hi-lo>1:
  k=(hi+lo)//2
  if rem(Q(k,1000))<0:hi=k
  else:lo=k
 return Q(hi,1000)
def lower_sqrt_bound(t):
 if t <0:return None
 N=10**6
 return Q(isqrt((t*N*N).numerator//(t*N*N).denominator)+1,N)
M0=Q(3,2)+L
assert (2-a)**2 < 2 and (2-3*a)>0
def mat(m):
 H=[[1000*(i==j) for j in I]for i in I]
 for i,j in combinations(I,2):
  if G[i]>>j&1:H[i][j]=H[j][i]=(293 if cross(m,i,j) else 121 if i in (3,10) or j in (3,10) else 0)
 return H
Ab=tuple((9,i)for i in bs(B));Bc=tuple((i,j)for i in bs(B)for j in bs(C));Af=tuple((9,i)for i in bs(F))
def contract(W):
 for _ in range(3):
  (ul,uh),(XL,XH),(YL,YH),(FL,FH)=W
  fhi=1-ul*FL/2;flo=1-uh*FH/2
  c0=b0=1/a-fhi
  c1=min(1,1-(1-a*(uh+1))*YL/4)
  ffmin=max(flo-Q(1,2),(1-a*uh)/2)
  D=3*a-XL;E=6*a-YL
  J=min(Q(1,2),(1-a*c0+max(ul*(D-a),uh*(D-a))+E/2)/2)
  b1=min(Q(3,2),Q(3,2)-(ul*XL+max(0,YL/2-3*a*(1-c0)))/2,(1-2*ul+D*J-FL*ffmin)/a,
      (1-2*ul)/a+(5*a-XL-FL)/(2*a)-flo)
  c0=max(c0,M0-uh-fhi-b1);b0=max(b0,M0-uh-fhi-c1)
  if c0>c1 or b0>b1:return None
  Qmax=min(uh+b1+c1+fhi,
     1+(1-2*ul+(5*a-XL-FL)/2)/a+ul)
  rt=lower_sqrt_bound(2*(Qmax-M0))
  if rt is None:return None
  XL=max(XL,2-4*uh-FH)
  XH=min(XH,5*a-4*ul-FL,2-4*ul+2*a*(Q(3,2)-b0),capab(ul,uh,b0,c0,YL),2*(1-2*ul)/(1-a*(uh+c1)))
  YH=min(YH,capbc(uh,c0,ul*(3*a-XH)*max(0,YL-4*a)),4*(1-c0)+4*a*(Q(3,2)-b0))
  FL=max(FL,2-4*uh-XH,(1-rt-XH/2)*2*(1+a));FH=min(FH,5*a-4*ul-XL,(1-2*ul)/ffmin)
  W=((ul,uh),(XL,XH),(YL,YH),(FL,FH))
  if any(l>h for l,h in W):return None
 return W
def scan(jdel,m,W):
 J=bs(full^(1<<jdel))
 (ul,uh),(XL,XH),(YL,YH),(FL,FH)=W
 banks=[];vl=[];floors=[]
 for E,lo,hi in ((Ab,XL,XH),(Bc,YL,YH),(Af,FL,FH)):
  cr=tuple((i,j)for i,j in E if cross(m,i,j));sa=tuple((i,j)for i,j in E if not cross(m,i,j))
  if cr:banks.append(cr);vl.append(min(hi,len(cr)*a));floors.append(None)
  if sa:banks.append(sa);vl.append(max(0,lo-len(cr)*a));floors.append(None)
 for j in (0,10):
  if j==jdel:continue
  assert not(G[j]>>jdel&1)
  neigh=bs(G[j]); sa=tuple((j,i)for i in neigh if not cross(m,i,j));f=Q(0) if j==0 else 2-3*a
  if sa:banks.append(sa);vl.append(max(f*len(sa),2-a*(len(neigh)-len(sa))));floors.append((f,)*len(sa))
 count=0
 for rows in product(*(vv(ee,t,f)for ee,t,f in zip(banks,vl,floors))):
  den=lcm(500,*(v.denominator for rr in rows for v in rr));k=den//500
  P=[[k*v for v in row]for row in mat(m)]
  for edges,rr in zip(banks,rows):
   for (i,j),v in zip(edges,rr):P[i][j]=P[j][i]=v.numerator*(den//v.denominator)
  count+=1
  if not pd(cut(P,J)):return False,count
 return True,count
def trial(j,m):
 C0=Counter();P=[(0,tuple((Q(0),hi)for hi in (Q(1,2),3*a,6*a,2*a)))]
 while P:
  d,W=P.pop();C0['node']+=1;assert d<=15
  W=contract(W)
  if W is None:C0['infeasible']+=1;continue
  r,n=scan(j,m,W);C0['vertices']+=n
  if r:C0['strict']+=1;continue
  C0['d']=max(C0['d'],d)
  ix=max(range(4),key=lambda k:(W[k][1]-W[k][0])*(6 if k==0 else 1))
  l,h=W[ix];assert l<h;u=(l+h)/2
  for wh in ((l,u),(u,h)):
   L=list(W);L[ix]=wh;P.append((d+1,tuple(L)))
 return tuple(C0[k]for k in ('node','strict','infeasible','vertices','d'))
def bare(j):
 J=bs(full^(1<<j)); js=10 if j==0 else 0
 masks=[m for m in range(full+1) if not(m>>j&1) and m>>js&1]
 assert len(masks)==512
 return [m for m in masks if not pd(cut(mat(m),J))]
assert sorted(m for m in bare(0))==[1130,1146,1258,1642]
assert bare(3)==[773,789,901,917,1541,1793,1797,1813,1925,1941]
for m,n,i,j in ((789,901,4,7),(1813,1925,4,7),(1541,1793,2,8)):
 assert m^(1<<i)^(1<<j)==n
counts={0:{1130:(59,27,3,2315,13),1146:(1,1,0,6,0),1258:(1,1,0,6,0),1642:(1,1,0,6,0)},
3:{773:(39,20,0,4471,9),789:(21,11,0,550,9),917:(11,6,0,425,4),1541:(77,32,7,224,13),1797:(91,39,7,13494,13),1813:(19,10,0,1360,8),1941:(11,6,0,1695,4)}}
for j,bank in counts.items():
 for m,want in bank.items():
  s=trial(j,m);assert s==want,(j,m,s,want)
  print(j,m,*s)
print("all three O1033 deleted tangents: strict")
