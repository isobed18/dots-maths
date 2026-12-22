"""E16 q772 raw-core floor, Schur pairings and balanced 3-charge shelf."""
from fractions import Fraction as F
from itertools import combinations
G=(242,1797,234,1812,9,1797,1797,1797,234,234,234)
q=772; S=tuple(i for i in range(11) if not(q>>i&1))
a=F(293,500); d=5*a-2; eps=F(6,25)
def pd(M):
 M=[r[:]for r in M]; prev=1
 for k in range(len(M)):
  p=M[k][k]
  if p<=0:return False
  for i in range(k+1,len(M)):
   for j in range(i,len(M)):
    x,r=divmod(p*M[i][j]-M[k][i]*M[k][j],prev)
    assert r==0; M[i][j]=M[j][i]=x
  prev=p
 return True
assert len(S)==8
for m in range(128):
 M=[[int((2-eps)*500) if i==j else 293 if G[u]>>v&1 and ((m>>i)^(m>>j))&1 else 0 for j,v in enumerate(S)]for i,u in enumerate(S)]
 assert pd(M)
pair=(4*a-5*a*a)/2-(2*(a*d)**2+a**4)/(16*eps)
assert pair>0
b=F(481,500); assert b*b>2*(a*a+(d-a)**2)
def f(p,s):
 # norm of weighted contrast, plus unbalanced extra share
 B=b+F(9,4)*a*(s-1)
 E1=a*d+4*a*a*(s-1)
 E2=a*d+5*a*a*(s-1)
 E3=a*a*s
 return 2*(s*s/p+F(1,3-p))-B*B/2-(E1*E1+E2*E2+E3*E3)/(4*eps)
for p in (1,2):
 v=min(f(p,F(1)),f(p,F(27,20)))
 assert f(p,2)-2*f(p,1)+f(p,0)<0 and v>0
 print('q772 balanced wall',p,v)
print('q772 Schur pair margin',pair)
