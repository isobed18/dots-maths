from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
s=run_path(str(Path(__file__).with_name('q50-aniso531.py')))
a,d,B,V,dp,mp=(s[k] for k in ('a','d','B','V','dot','minpoly'))
p0=1/a-F(3,2); D=2-3*a; b0=2-a*a/2; ell=(1-a/2)/b0; c=1/(p0*b0)
h=d+2*a*(ell-F(1,2)); slope=1+a*c/D; y0=d-h/slope
assert (h,y0)==(F(136547,646500),F(15654667052763,49616542395500))
X=(0,1,2,3); Y=(0,1,2,4)
col=lambda S,b,j:tuple((a-b*(i==j)) if i in S else F(0) for i in range(5))
P=[(col(X,x,i),col(Y,y,j)) for x,y in ((0,0),(d,0),(d,d),(h,d),(0,y0)) for i,j in product(X if x else (None,),Y if y else (None,))]
assert len(P)==41
out=[]
for e,r,(u,v) in product((F(0),a),B,P):
 rr,uu,vv=dp(r,r,e),dp(u,u,e),dp(v,v,e)
 ru,rv,uv=dp(r,u,e),dp(r,v,e),dp(u,v,e)
 p=2-rr;assert p>0
 out.append(mp(F(7,11),F(1),p*(2-uu)-ru*ru,p*(2-vv)-rv*rv,2*(p*uv+ru*rv)))
assert len(out)==410 and min(out)==F(1260234848546499722821692970985867958918136,47264111422743281688850946444245326030610365)>0
print('B-exact actual-order 7/11: 410, min',min(out))
