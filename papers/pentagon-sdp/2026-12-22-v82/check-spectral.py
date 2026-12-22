from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
z=run_path(str(Path(__file__).with_name('check.py')))
z['cuts'](); eps=F(333,2000); a=z['a']
min10=10**30; min11=10**30; c10=c11=n11=0
for m in z['masks']:
 E=z['rows'](m)[-1]; n=len(E)
 if n<10: continue
 X=[i for i in range(9) if m>>i&1];Y=[i for i in range(9) if not(m>>i&1)]
 K={tuple(sorted(e)):i for i,e in enumerate(E)}
 H=[tuple(K.get(tuple(sorted((i,j))),n) for i,j in ((x,y),(x,v),(u,y),(u,v))) for x,u in combinations(X,2) for y,v in combinations(Y,2)]
 H=[(i,j,k,l) for i,j,k,l in H if max(i,l)<n or max(j,k)<n]
 W=[0]*(n+1)
 def minors():return sum((W[i]*W[l]-W[j]*W[k])**2 for i,j,k,l in H)
 if n==10:
  W[:n]=[293]*n;c10+=1;min10=min(min10,minors());continue
 n11+=1
 for T in combinations(range(n),10):
  for i in T:W[i]=293
  for j in range(n):
   if j in T:continue
   W[j]=143;c11+=1;min11=min(min11,minors());W[j]=0
  for i in T:W[i]=0
assert (c10,n11,c11)==(4,19,80432)
assert (min10,min11)==(9*293**4,33171538506)
assert 9*a*a<(2-eps)**2
for v,d in ((0,min10),(143,min11)):
 s=F(10*293**2+v*v,500**2)
 assert (2-eps)**4>s*s-2*F(d,500**4)
f=z['raw']; f.__globals__['eps']=eps
b=f(F(8,11))
assert len(b)==35 and min(b)==F(39974092481,5036625000000)
print('q18 second-mass floor',eps,'saturated corners',c11,'raw ratio',F(8,11),'gap',min(b))
