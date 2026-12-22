"""Uniform correlation test for S80 paid exterior {0,2}|{10,11}; exact rational."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
a=F(293,500)
ld=[a*a+2*a*a/(4-a*a),a*a/2+2*a*a/(4-a*a)]*2
lc={(0,2):a*a,(0,3):a*a/2+2*a*a/(4-a*a),(1,2):a*a/2+2*a*a/(4-a*a),(1,3):F(0)}
def maxsq(s):
 k=s//a
 return k*a*a+(s-k*a)**2
def sqr_up(x,scale=10000):
 # exact upper rational square root on [0,infinity)
 import math
 n=math.isqrt((x.numerator*scale*scale)//x.denominator)
 return F(n+1,scale) if F(n*n,scale*scale)<x else F(n,scale)
def upper(lo,hi):
 den=2-maxsq(hi[0])/2
 assert den>0
 p=[maxsq(s)/den for s in hi[1:]]
 D=[2-l-u for l,u in zip(ld,p)]
 assert min(D)>0
 RAsq=(a*a/2+sqr_up(p[0]*p[1]))**2/(D[0]*D[1])
 RBsq=(a*a/2+sqr_up(p[2]*p[3]))**2/(D[2]*D[3])
 t=max(0,lo[0]-3*a);w=[max(0,s-a)for s in lo[1:]]
 r2=max(max(0,lc[i,j]-w[i]*w[j]*(lo[0]/4+t**3/(1-t*t)))**2/(D[i]*D[j]) for i,j in lc)
 X=1-RAsq-RBsq-r2
 return X>0 and X*X>4*RAsq*RBsq*r2
def pd(M):
 n=len(M);prev=1
 for i in range(n):
  p=M[i][i]
  if p<=0:return False
  for j in range(i+1,n):
   for k in range(j,n):
    d,r=divmod(p*M[j][k]-M[j][i]*M[i][k],prev)
    assert r==0
    M[j][k]=M[k][j]=d
  prev=p
 return True
g=[914,1029,2826,1044,2057,3840,3840,3073,101,101,234,244]
C=[1,3,4,5,6,7,8,9]; X=[0,2,10,11]
for i,j in combinations(X,2):
 J=C+[i,j]
 assert pd([[1000 if u==v else -293 if g[u]>>v&1 else 0 for v in J]for u in J])
 # All core coordinates have at most 3 total contacts on these 10-site faces.
 # Same-side faces may have 4 contacts, but only opposite pair faces are used here.
 if (i in X[:2]) != (j in X[:2]):
  assert max(sum(g[u]>>v&1 for v in J)for u in C)<=3
sizes=[4*a]+[2*a]*4
stack=[([F(0)]*5,sizes,0)];n=0;leaves=0;depths=Counter()
while stack:
 lo,hi,d=stack.pop();n+=1
 if upper(lo,hi):
  leaves+=1;depths[d]+=1;continue
 k=max(range(5),key=lambda j:((hi[j]-lo[j])/sizes[j],-j))
 assert d<100
 h=hi[:];l=lo[:];h[k]=l[k]=(lo[k]+hi[k])/2
 stack.extend(((lo,h,d+1),(l,hi,d+1)))
print('PASS exact negative-total correlation tree:',n,'nodes',leaves,'leaves',max(depths),'depth')
