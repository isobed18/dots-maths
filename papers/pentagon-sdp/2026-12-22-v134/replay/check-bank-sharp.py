#!/usr/bin/env python3
"""Sharp physical bank cap and exact seven new omitted-pair supports."""
from fractions import Fraction as Fr
from itertools import combinations
from math import isqrt

# Ordered Q(sqrt(2)) arithmetic, for the scalar analytic proof.
def q(x):return x if isinstance(x,tuple) else (Fr(x),Fr(0))
def add(x,y):
 x,y=q(x),q(y);return (x[0]+y[0],x[1]+y[1])
def neg(x):x=q(x);return (-x[0],-x[1])
def sub(x,y):return add(x,neg(y))
def mul(x,y):
 x,y=q(x),q(y);return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def div(x,y):
 x,y=q(x),q(y); z=mul(x,(y[0],-y[1]));n=y[0]**2-2*y[1]**2
 return (z[0]/n,z[1]/n)
def sgn(z):
 m,n=q(z)
 if m>=0 and n>=0:return int(bool(m or n))
 if m<=0 and n<=0:return -1
 return 1 if ((m*m>2*n*n)==(m>0)) else -1
def lt(x,y):return sgn(sub(y,x))>0
a=(Fr(2),Fr(-1));b=(Fr(0),Fr(1,2));s=sub(1,b);k=sub(b,Fr(1,2));t=Fr(39,200);L=Fr(1,2)-t
assert mul(2,s)==a and sub(2,div(1,a))==s
assert lt(mul(s,Fr(1,2)),t) and lt(t,s)
assert lt(L,mul(b,Fr(1,2)))
small=add(add(mul(4,s),mul(8,add(mul(t,t),mul(sub(s,t),sub(s,t))))),mul(4,mul(a,mul(s,s))))
assert lt(small,mul(3,a))
# Physical identities used by the two-heavy dual.
assert sub(1,mul(2,s))==mul(a,b)
assert mul(2,sub(s,k))==mul(a,s)
assert div(sub(b,mul(2,s)),sub(b,s))==s
# Corners for x,y in [k,s].
assert lt(div(sub(s,k),k),a)
assert div(mul(2,sub(s,k)),s)==a
# Sharp abstract bank witness: each shore masses s,2b−1,1/2,1/2.
h=sub(b,Fr(1,2));l=sub(Fr(3,2),mul(2,b))
assert add(h,l)==s
assert mul(a,add(sub(Fr(1,2),h),sub(Fr(1,2),l)))==mul(2,h)
assert mul(a,sub(Fr(1,2),h))==mul(2,l)
# Rational outer cap and forced same-sign floor.
assert lt(a,Fr(293,500)) and lt(Fr(121,500),sub(2,mul(3,a)))
print("PASS sharp physical bank scalar identities; T<=3a, abstract equality feasible")

N=12;I=tuple(range(N));F=(1<<N)-1
def pd(M):
 M=[list(r)for r in M];n=len(M);prev=1
 for i in range(n):
  p=M[i][i]
  if p<=0:return False
  for j in range(i+1,n):
   for k in range(j,n):
    val,r=divmod(p*M[j][k]-M[j][i]*M[i][k],prev)
    assert not r;M[j][k]=M[k][j]=val
  prev=p
 return True
def matrix(g,s,fl):
 M=[[2000*(i==j)for j in I]for i in I]
 for i,j in combinations(I,2):
  if not g[i]>>j&1:continue
  M[i][j]=M[j][i]=586 if ((s>>i)^(s>>j))&1 else 242 if (i,j) in fl else 0
 return M
def tangent(M):
 return [[M[i][j]-M[i][11]-M[11][j]+M[11][11]for j in I[:-1]]for i in I[:-1]]
def groups(g,O):
 out=[(i,)for i in sorted(O|{11})]
 for i in I:
  if any(i in s for s in out):continue
  out.append(tuple(j for j in I if j not in O|{11} and g[j]==g[i]))
 return out
def canonical(s,G):
 return all(tuple(s>>i&1 for i in g)==tuple(sorted(s>>i&1 for i in g))for g in G)
def check(g,i,j,expected):
 O={i,j}
 N1={k for k in I if g[i]>>k&1}-O;N2={k for k in I if g[j]>>k&1}-O
 assert g[i]>>j&1 and len(N1)==len(N2)==4 and not N1&N2
 bank=tuple(sorted((x,y)for x in N1 for y in N2 if g[x]>>y&1));fl={tuple(sorted(e))for e in [(i,k)for k in N1]+[(j,k)for k in N2]}
 groups0=groups(g,O);assert sorted(x for a in groups0 for x in a)==list(I)
 ncut=nbad=nv=0
 for m in range(2048):
  if not canonical(m,groups0):continue
  M=matrix(g,m,fl);ncut+=1
  if pd(tangent(M)):continue
  nbad+=1
  cross=[e for e in bank if ((m>>e[0])^(m>>e[1]))&1];assert len(cross)>=4
  for full in combinations(cross,3):
   for u,v in cross:M[u][v]=M[v][u]=586 if (u,v) in full else 0
   assert pd(tangent(M)),(m,full)
   nv+=1
 assert (len(bank),nbad,nv)==tuple(expected),(ncut,nbad,nv,expected)
 return ncut,nbad,nv
cases={
16:([242,1797,2058,788,3081,3841,3841,3841,234,234,242,244],(5,8),(12,217,16782)),
23:([242,1797,2186,1812,2057,3585,3585,1797,2186,234,234,372],(1,9),(11,118,7346)),
43:([466,3589,458,1556,2057,3328,3589,3589,549,458,234,242],(1,2),(12,211,16050)),
62:([498,3589,234,1812,2057,3589,3589,3589,2057,234,234,498],(1,2),(14,165,19478)),
83:([914,3077,394,532,3081,2944,2944,1125,1125,1129,914,114],(0,7),(10,106,5222)),
86:([914,3077,394,1556,2057,2816,2816,3077,1125,105,394,242],(0,8),(6,21,264)),
87:([914,3077,394,1556,2057,2944,2944,1125,1125,105,394,114],(0,7),(8,52,1400))}
if __name__=='__main__':
 import sys
 for n in list(map(int,sys.argv[1:])) or list(cases):
  g,(i,j),ex=cases[n]
  print('PASS',n,(i,j),check(g,i,j,ex),flush=True)
