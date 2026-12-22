from importlib import import_module
z=import_module('eleven-cut-screen')
G=(498,1541,234,1812,9,1541,1541,1541,9,234,234)
P={0};B={1,5,6,7};C={2,9,10};D={3};E={4,8};I=list(range(11))
J=[0]*11
for X,Y in ((P,B),(B,C),(C,D),(D,E),(E,P)):
 for i in X:
  for j in Y:J[i]|=1<<j;J[j]|=1<<i
assert tuple(J)==G
W=[((i,1),(1,-1)) if i in B else ((i,1),(0,-1)) for i in I if i not in (0,1)]
def ip(H,x,y):
 p=q=0
 for i,a in x:
  for j,b in y:
   if i==j:p+=2*a*b
   elif H[i]>>j&1:p+=2*a*b;q-=a*b
 return p,q
counts={}
for s in range(1024):
 H=z.cut(G,s)
 assert z.eliminated([[ip(H,x,y) for y in W] for x in W])
 if z.eliminated(z.basis(H,I)):continue
 b=sum(s>>i&1 for i in B)
 if b<=1:s=2047^s;b=4-b
 c=sum(s>>i&1 for i in C);p=s&1;d=(s>>3)&1
 assert b>=3 and c<=1
 if c==1:assert b==4 and p==0
 if b==3:assert c==0 and (p==0 or d==1)
 counts[b,c]=counts.get((b,c),0)+1
assert counts=={(3,0):48,(4,0):16,(4,1):24}
print('E37 EXACT AVERAGE HYPERPLANE AND SIGN CUTS PASS',1024,sum(counts.values()))
