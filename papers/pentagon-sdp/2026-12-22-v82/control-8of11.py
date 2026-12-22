"""Strict physical q18 control beyond both the old weight regions and the 13/16 ratio."""
from fractions import Fraction as F
G=((0,9,10),(1,5,6),(2,),(3,),(4,7,8))
E=tuple((i,j) for L,H in zip(G,G[1:]+G[:1]) for i in L for j in H)
W=(4940,0,5436,5761,0,5857,5857,0,4751,5857,3023,5857,5857,5857,3023,5857,5857,4800,5857,0,0,0,5214,5857,4974)
M=[[F(2*(i==j)) for j in range(11)] for i in range(11)]
for (i,j),w in zip(E,W):
 w=F(w,10000)
 assert 0<=w<1 and (2-w)**2>2
 M[i][j]=M[j][i]=w
S=[i for i in range(11) if i not in (1,4)]
def eliminate(A,b):
 n=len(A);v=[r[:] + [f] for r,f in zip(A,b)]
 piv=[]
 for i in range(n):
  pi=v[i][i]
  assert pi>0
  piv.append(pi)
  for j in range(i+1,n):
   m=v[j][i]/pi
   for k in range(i+1,n+1):v[j][k]-=m*v[i][k]
 x=[F(0)]*n
 for i in range(n-1,-1,-1):
  x[i]=(v[i][-1]-sum(v[i][j]*x[j] for j in range(i+1,n)))/piv[i]
 return x,piv
P=[[M[i][j] for j in S] for i in S]
q,_=eliminate(P,[F(1)]*9)
r=[sum(q0*M[i][j] for i,q0 in zip(S,q))-1 for j in (1,4)]
assert min(q)>F(19,10000) and min(r)>F(19,1000)
assert min(r)>F(13,16)*max(r)
# Decrease one genuine exterior edge but leave it strictly above calibrated.
d=r[1]-3*r[0]/4
assert 0<d<r[1]
e=d/q[S.index(9)]
M[4][9]-=e;M[9][4]-=e
r=[sum(q0*M[i][j] for i,q0 in zip(S,q))-1 for j in (1,4)]
assert r[1]/r[0]==F(3,4)>F(8,11)
w=sum(P[i][j] for i in range(9) for j in range(i))
assert w>F(27,5)
for j,d in zip((1,4),r):
 e=d/q[S.index(9)]
 M[j][9]-=e;M[9][j]-=e
 assert M[9][j]>0
 assert sum(q0*M[i][j] for i,q0 in zip(S,q))==1
_,piv=eliminate(M,[F(0)]*11)
assert min(piv)>F(1,60) and sum(q)>F(1507,500)
print('Strict physical q18 outside all original W shelves: W =',w,'Q >',F(1507,500),'r ratio =',F(3,4),'min calibrated pivot >',F(1,60))
