#!/usr/bin/env python3
"""E10 q9, both strict deletion tangent sections, Python standard library only."""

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
def mat(m,x=0,q=9):
 assert x==0 and q==9
 M=[[1000*(i==j)for j in I]for i in I]
 for i,j in combinations(I,2):
  if (G[i]>>j)&1:
   M[i][j]=M[j][i]=(293 if cross(m,i,j) else 121 if 3 in (i,j) else 0)
 return M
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
def contract_easy(W):
 u,v,X,Y,Z,F0=W
 W=[list(w) for w in W]
 for _ in range(3):
  (ul,uh),(vl,vh),(XL,XH),(YL,YH),(ZL,ZH),(FL,FH)=W
  if any(l>h for l,h in W):return None
  D=3*a-XL;E=6*a-YL
  fhi=1-(ul*FL+vl*max(0,ZL-2*a))/2
  flo=1-(uh*FH+vh*min(ZH,2*a))/2
  c0=1/a-fhi
  c1=min(Q(1),(1-2*vl)/a+(4*a-ZL)/(2*a)-flo)
  if c0>c1:return None
  b0=max(c0,M0-uh-vh-fhi-c1)
  if b0>Q(3,2):return None
  J=min(Q(1,2),(1-a*c0+max(ul*(D-a),uh*(D-a))+E/2)/2)
  Qmax=min(uh+vh+Q(3,2)+c1+fhi,
           2/a+(1-2/a)*(ul+vl)+(D*J+(4*a-ZL)/2)/a)
  smax=lower_sqrt_bound(2*(Qmax-M0))
  if smax is None:return None
  W[2][0]=max(XL,2-4*uh-FH)
  W[2][1]=min(XH,5*a-4*ul-FL,2-4*ul+2*a*(Q(3,2)-b0),capab(ul,uh,b0,c0,YL),
             2*(1-2*ul)/(1-a*(uh+c1)))
  W[3][1]=min(YH,capbc(uh,c0,ul*(3*a-XH)*max(0,YL-4*a)+2*vl*max(0,ZL-2*a)),4*(1-c0)+4*a*(Q(3,2)-max(b0,M0-uh-vh-fhi-c0)))
  W[4][0]=max(ZL,2-4*vh);W[4][1]=min(ZH,4*a-4*vl)
  W[5][0]=max(FL,2-4*uh-XH,(1-smax-XH/2)*2*(1+a))
  W[5][1]=min(FH,5*a-4*ul-XL,(1-2*ul)/max(flo-Q(1,2),(1-a*(uh+vh))/2))
  if any(l>h for l,h in W):return None
 return tuple(map(tuple,W))

def contract_hard(W):
 u,v,X,Y,Z,F0,G0=W
 W=[list(w) for w in W]
 for _ in range(3):
  (ul,uh),(vl,vh),(XL,XH),(YL,YH),(ZL,ZH),(FL,FH),(GL,GH)=W
  if any(l>h for l,h in W):return None
  D=3*a-XL;E=6*a-YL
  fhi=1-(ul*FL+vl*GL)/2
  flo=1-(uh*FH+vh*GH)/2
  c0=1/a-fhi
  c1=min(Q(1),(1-2*vl)/a+(4*a-ZL)/(2*a)-flo)
  c1=min(c1, 1-((1-a*(uh+c1))*YL/2+vl*max(0,ZL-GH))/2)
  if c0>c1:return None
  b0=max(c0,M0-uh-vh-fhi-c1)
  if b0>Q(3,2):return None
  ffmin=max(flo-Q(1,2),(1-a*(uh+vh))/2)
  J=min(Q(1,2),(1-a*c0+max(ul*(D-a),uh*(D-a))+E/2)/2)
  bmax=min(Q(3,2),Q(3,2)-(ul*XL+max(0,YL/2-3*a*(1-c0)))/2,(1-2*ul+D*J-FL*ffmin)/a, (1-2*ul)/a+(5*a-XL-FL)/(2*a)-flo)
  c0=max(c0,M0-uh-vh-fhi-bmax)
  if c0>c1:return None
  Qmax=min(uh+vh+bmax+c1+fhi, 1+1/a+(1-2/a)*ul+vh+(5*a-XL-FL)/(2*a), Q(3,2)+1/a+uh+(1-2/a)*vl+(4*a-ZL)/(2*a),2/a+(1-2/a)*(ul+vl)+(9*a-XL-FL-ZL)/(2*a)-flo,
           2/a+(1-2/a)*(ul+vl)+(D*J+(4*a-ZL)/2)/a)
  smax=lower_sqrt_bound(2*(Qmax-M0))
  if smax is None:return None
  W[2][0]=max(XL,2-4*uh-FH)
  W[2][1]=min(XH,5*a-4*ul-FL,2-4*ul+2*a*(Q(3,2)-b0),capab(ul,uh,b0,c0,YL),
             2*(1-2*ul)/(1-a*(uh+c1)))
  W[3][1]=min(YH,capbc(uh,c0,ul*(3*a-XH)*max(0,YL-4*a)+2*vl*max(0,ZL-GH)),4*(1-c0)+4*a*(Q(3,2)-max(b0,M0-uh-vh-fhi-c0)))
  W[4][0]=max(ZL,2-4*vh);W[4][1]=min(ZH,4*a-4*vl)
  W[5][0]=max(FL,2-4*uh-XH,(1-smax-XH/2)*2*(1+a))
  W[5][1]=min(FH,5*a-4*ul-XL,(1-2*ul)/max(flo-Q(1,2),(1-a*(uh+vh))/2))
  W[6][0]=max(GL,ZL-2*a);W[6][1]=min(GH,ZH)
  if any(l>h for l,h in W):return None
 return tuple(map(tuple,W))

CF=bs(C|F)
Ab=tuple((9,b)for b in bs(B))
Bc=tuple((b,c)for b in bs(B)for c in bs(C))
Dcf=tuple((10,k)for k in CF)
Af=tuple((9,f)for f in bs(F))
@lru_cache(None)
def vertices(E,t,l):return tuple(vv(E,t,l))
def prepare(i,j,m,hard):
 X=list(bs(full^(1<<i))); n=len(X)
 raw=mat(m,0,9)

 ed=[[tuple((x,y)for x,y in vv if cross(m,x,y)==s and i not in (x,y)) for s in [0,1]]
      for vv in ([Ab,Bc,tuple((10,k)for k in bs(C)),Af,tuple((10,k)for k in bs(F))] if hard else [Ab,Bc,Dcf,Af])]
 ne=[v for v in bs(G[j])if not cross(m,j,v)]
 js=tuple((j,v)for v in ne); jL=max(Q(len(ne))*delta if j==3 else Q(0),2-a*(G[j].bit_count()-len(ne)))
 ed=[(sm,cr)for sm,cr in ed]
 def scan(W):
  groups=[]
  V=list(W[2:])
  if hard:V[2]=(max(0,W[4][0]-W[6][1]),min(2*a,W[4][1]-W[6][0]))
  for (sm,cr),(l,h) in zip(ed,V):
   if sm:groups.append((sm,max(0,l-a*len(cr)),None))
   if cr:groups.append((cr,min(h,a*len(cr)),None))
  if js:groups.append((js,jL,tuple(delta if j==3 else Q(0)for _ in js)))
  groups=[(e,t,f)for e,t,f in groups if e]
  count=0
  for opt in product(*(vertices(*g)for g in groups)):
   den=lcm(500,*(q.denominator for w in opt for q in w))
   e=den//500
   M=[[e*v for v in row]for row in raw]
   for (edges,t,f), w in zip(groups,opt):
    for (x,y),q in zip(edges,w):
     M[x][y]=M[y][x]=q.numerator*(den//q.denominator)
   count+=1
   if not pd(cut(M,X)):return False,count,0
  return True,count,1
 return scan

ORIG=tuple((Q(0),hi) for hi in (Q(1,2),Q(1,2),3*a,6*a,4*a,2*a,2*a))
def trial(i,j,m,hard,want):
 scan=prepare(i,j,m,hard); contract=contract_hard if hard else contract_easy
 P=[(0,ORIG if hard else ORIG[:-1])]; ct=Counter(); maxd=0
 while P:
  d,W=P.pop(); ct['node']+=1
  assert ct['node']<=want[0]
  W=contract(W)
  if W is None:ct['inconsistent']+=1;continue
  ok,n,_=scan(W);ct['vertices']+=n
  if ok:ct['positive']+=1;continue
  maxd=max(maxd,d)
  ix=max(range(len(W)),key=lambda k:(W[k][1]-W[k][0])*[6,3,1,1,1,1,1][k])
  l,h=W[ix];w=(l+h)/2
  assert l<w<h
  for lw,rw in ((l,w),(w,h)):
   V=list(W);V[ix]=(lw,rw);P.append((d+1,tuple(V)))
 got=(ct['node'],ct['positive'],ct['inconsistent'],ct['vertices'],maxd)
 assert got==want,(i,j,m,got,want)
 print(i,m,*got,flush=True)
def perm_mask(m,i,j):
 return m if not cross(m,i,j) else m^(1<<i)^(1<<j)
def walls(i,j):
 S=bs(full^(1<<i))
 m0=[m for m in range(full+1)if not(m>>i&1)and m>>j&1]
 assert len(m0)==512
 return [m for m in m0 if not pd(cut(mat(m),S))]
assert walls(0,3)==[1130,1146,1258,1642]
assert walls(3,0)==[773,789,901,917,1541,1793,1797,1813,1925,1941]
print('base cuts 1024, strict 1010; listed 14 residual masks')
assert perm_mask(1146,4,7)==1258
assert perm_mask(789,4,7)==901
assert perm_mask(1541,2,8)==1793
assert perm_mask(1813,4,7)==1925
for m,T in [(1130,(95,40,8,4481,20)),(1146,(1,1,0,6,0)),(1642,(1,1,0,6,0))]:
 trial(0,3,m,False,T)
for m,T in [(773,(511,237,19,43351,20)),(789,(175,80,8,10285,14)),
            (917,(19,10,0,1887,5)),(1813,(63,32,0,2761,10)),(1941,(1,1,0,12,0)),
            (1541,(2981,985,506,10396,32)),(1797,(3297,1106,543,465527,32))]:
 trial(3,0,m,m in (1541,1797),T)
print('both deletion tangents strictly positive')
