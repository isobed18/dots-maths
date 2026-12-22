from fractions import Fraction as F
from importlib import import_module
z=import_module('eleven-cut-screen')
G=(498,1541,234,788,1033,1541,1541,1541,1033,234,498)
A={0,10};B={1,5,6,7};C={2,9};E={4,8};R=A|C;I=list(range(11))
J=[0]*11
for X,Y in [(A,B),(B,C),(C,{3}),({3},E),(E,A)]:
 for i in X:
  for j in Y:J[i]|=1<<j;J[j]|=1<<i
assert tuple(J)==G
W=[((i,1),(0,-1)) if i in R else ((i,1),(1,-1)) for i in I if i not in (0,1)]
def ip(H,x,y):
 p=q=0
 for i,a in x:
  for j,b in y:
   if i==j:p+=2*a*b
   elif H[i]>>j&1:p+=2*a*b;q-=a*b
 return p,q
counts=[0]*5
for s in range(1024):
 H=z.cut(G,s)
 assert z.eliminated([[ip(H,x,y) for y in W] for x in W])
 if z.eliminated(z.basis(H,I)):continue
 b=sum(s>>i&1 for i in B)
 if b<=1:s=2047^s;b=4-b
 assert b>=3 and sum(s>>i&1 for i in R)<=1
 if b==3:assert not any(s>>i&1 for i in A)
 counts[b]+=1
assert counts==[0,0,0,40,40]
a=F(293,500);assert (2-a)**2<2
q=a*a;L=2-2*q;P=2-3*a;C=q
assert P>0 and L>0 and P*L-C*q==F(12492220199,62500000000)>0
assert C*(2-q)-q*P==F(30360584699,62500000000)>0
print('E36 EXACT SIGNS HYPERPLANE AND CONTACT PASS',sum(counts),1024)
