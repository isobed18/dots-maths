from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
from hashlib import sha256
from runpy import run_path
p=Path(__file__).with_name('check-order.py')
assert sha256(p.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
z=run_path(str(p));I,mat,pd,cut=[z[k]for k in ('I','mat','pd','cut')]
a=F(293,500);eps=2-3*a*a/2-2*a*a/(2-2*a*a);assert eps>0
def V(T,w,mon=False):
 n=len(w);out=set()
 for c in product((F(0),a),repeat=n):
  if sum(x*y for x,y in zip(c,w))<=T:out.add(c)
 for i in range(n):
  for c in product((F(0),a),repeat=n-1):
   v=(T-sum(x*y for x,y in zip(c,w[:i]+w[i+1:])))/w[i]
   if 0<=v<=a:out.add(c[:i]+(v,)+c[i:])
 return sorted(x for x in out if not mon or x[0]<=x[1]<=x[2])
E=((9,1),(9,5),(9,6),(9,4),(9,7),(4,3),(4,10),(7,3),(7,10))
E0=((0,1),(0,5),(0,6),(0,4),(0,7))
J=tuple(i for i in I if i!=2)
ms=[m for m in range(1024)if not(m>>2&1)and not pd(cut(mat(m,0,261),J))]
assert ms==[242,250,498,777]
S=[F(0),F(2,5),F(7,10),F(9,10),F(1),F(11,10),2*a]
U=[F(0),F(1,20),F(1,10),F(1,5),F(7,20),F(1,2)]
k=F(11,10);g=2*a
extra={(1,k,k,g,0,F(1,20)),(k,g,1,k,0,F(1,20)),(k,g,k,g,0,F(1,20)),(k,g,k,g,F(1,20),F(1,10))}
counts=[]
for m in ms:
 N=mat(m,0,261);cc=[0,0]
 for (l0,h0),(l1,h1) in product(zip(S,S[1:]),repeat=2):
  d0=2-l0*l0/4;d1=2-l1*l1/4;o=a*max(F(0),l0+l1-2*a)/2
  r0=1-h0/2;r1=1-h1/2;det=d0*d1-o*o;assert det>0
  def lower(u):return ((d1*(r0-a*u)+o*(r1-a*u))/det,(d0*(r1-a*u)+o*(r0-a*u))/det)
  f0,f1=lower(F(0))
  for u0,u1 in zip(U,U[1:])if m==242 else [(F(0),F(0))]:
   pp=V(2-2*eps*u0,(1,1,1,2*f0,2*f1),mon=True);S0=V(h0,(1,1));S1=V(h1,(1,1))
   if m==242:
    f,g=lower(u1);b=(1-a*u1)/2
    den=F(1,2)-(max(F(0),l0-a)*f+max(F(0),l1-a)*g)/2
    k0=(1-3*a/2)/den
    assert 0<k0<a and f>0 and g>0
    ee=((3,k0),(10,k0))
   else:ee=((3,F(0)),)
   add=m==242 and (l0,h0,l1,h1,u0,u1)in extra
   ww=V(1,(b,b,b,f,g))if add else [()]
   for w,x,y,(D,k1),v in product(pp,S0,S1,ee,ww):
    el=E+((8,D),) if m==242 else E
    vals=w+x+y+(k1,) if m==242 else w+x+y
    el+=E0 if add else ();vals+=v
    t=lcm(*(F(x).denominator for x in vals));Q=[[t*x for x in r]for r in N]
    for (i,j),x in zip(el,vals):Q[i][j]=Q[j][i]=int(500*t*x)
    assert pd(cut(Q,J)),(m,l0,h0,l1,h1,u0,u1,vals)
    cc[add]+=1
 counts.append((m,tuple(cc)))
assert counts==[(242,(124820,101376)),(250,(13161,0)),(498,(13161,0)),(777,(13161,0))]
print('q261 exact-A cyclic deletion',counts)
