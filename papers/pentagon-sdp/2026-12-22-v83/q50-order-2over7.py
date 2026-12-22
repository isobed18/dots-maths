from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
s=run_path(str(Path(__file__).with_name('q50-aniso531.py')))
a,d,B,V,dp,mp=(s[k] for k in ('a','d','B','V','dot','minpoly'))
D=2-3*a;k=D/a;y=d*d/(d+D*(1-k));assert (k*y,y)==(F(5203,51750),F(12599,51750))
H=B[0]; X=(0,1,2,3)
def vtx(b,j):return tuple(x-b*(i==j) for i,x in enumerate(H))
P=[(vtx(x,i),vtx(y,j)) for x,y in ((F(0),F(0)),(d,F(0)),(d,d),(k*y,y)) for i,j in product(X if x else (None,),X if y else (None,))]
assert len(P)==37
out=[]
for e,r,(u,v) in product((F(0),a),V,P):
 rr,uu,vv=dp(r,r,e),dp(u,u,e),dp(v,v,e)
 ru,rv,uv=dp(r,u,e),dp(r,v,e),dp(u,v,e)
 p=2-rr;assert p>0
 out.append(mp(F(2,7),F(1),p*(2-uu)-ru*ru,p*(2-vv)-rv*rv,2*(p*uv+ru*rv)))
assert len(out)==370 and min(out)==F(59468363010402004,7124172272830769121)>0
print('F-exact actual-order 2/7: 370, min',min(out))
