"""Second singular mass in q50 crossing cap tables."""
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
g=run_path(str(Path(__file__).with_name('q50-core-502.py')))
a=g['a']; gap=None; count=0; c=0
for mask in g['masks']:
 _,_,_,E=g['mat'](mask);n=len(E)
 if n<7:continue
 c+=1
 X=[i for i in range(8) if mask>>i&1];Y=[i for i in range(8) if not(mask>>i&1)]
 K={tuple(sorted(e)):i for i,e in enumerate(E)}
 H=[tuple(K.get(tuple(sorted((i,j))),n) for i,j in ((x,y),(x,v),(u,y),(u,v))) for x,u in combinations(X,2) for y,v in combinations(Y,2)]
 H=[(i,j,k,l) for i,j,k,l in H if max(i,l)<n or max(j,k)<n]
 W=[0]*(n+1)
 for caps in combinations(range(n),6):
  for i in caps:W[i]=293
  for j in range(n):
   if j in caps:continue
   W[j]=214;count+=1
   m=sum((W[i]*W[l]-W[j]*W[k])**2 for i,j,k,l in H)
   gap=m if gap is None else min(gap,m)
   W[j]=0
  for i in caps:W[i]=0
s=F(6*293**2+214**2,500**2)
d=F(gap,500**4)
print(c,count,gap,d,'cross squared Frobenius',s)
assert (c,count,gap)==(23,15890,11794622412)
ep=F(531,1000)
assert (2-ep)**2>6*a*a and (2-ep)**4>s*s-2*d
print('certified q50 spectral floor',ep)
