from fractions import Fraction as F
from collections import Counter
# Outward box lower bounds for donor at opposite singleton.
a=F(293,500); d=4*a-2; p=1/a-F(3,2); h=2*a-1; eps=F(531,1000)
# variable s=q_j, residual r of u, e=C-D. The live H slots attached to j: 1 if C, 2 if D.
def lower(box,k):
 (s0,s1),(r0,r1),(e0,e1)=box
 if r0>h-a*e0*s0/2:return None
 r1=min(r1,h-a*e0*s0/2)
 tau=r1/s0
 L=1/a-1-s1
 U=min(d,(h-r0)/L)
 V=min(d,a*(s1-p)/L)
 dot=3*a*a-a*(U+V+tau)
 direct=a*a*e1
 sq=k*a*a*max(V,U+a+tau)**2+(3-k)*a*a*max(V+a,U)**2+e1*e1*(a*a+(a+tau)**2)
 return dot/2-direct/4-sq/(16*eps)

def verify(k):
 stack=[(((p,F(1,2)),(F(0),h),(F(0),a)),0)]
 stats=Counter();m=None;deep=0
 while stack:
  box,depth=stack.pop();v=lower(box,k);deep=max(deep,depth)
  if v is None:stats['infeasible']+=1;continue
  if v>0:
   stats['verified']+=1;m=v if m is None else min(m,v);continue
  if depth>=45:raise RuntimeError((k,depth,box,v))
  # scaled longest dimension, all endpoints exact
  j=max(range(3),key=lambda j:(box[j][1]-box[j][0])/(F(1,2)-p,h,a)[j])
  lo,hi=box[j];mid=(lo+hi)/2
  for sub in ((lo,mid),(mid,hi)):
   new=list(box);new[j]=sub;stack.append((tuple(new),depth+1))
 assert m>0
 print(k,stats,'max depth',deep,'min',m,float(m),flush=True)
for k in (1,2):verify(k)
