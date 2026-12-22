from fractions import Fraction as F
from pathlib import Path
import subprocess,sys
p=Path(__file__).resolve().parent/'check-k66-cap-bucket.py'
A=F(586,1000);B=F(344,1000);D=F(293,1000);k=F(207,1000)
R=F(1516,1000)
assert B==4*A-2 and D==2-F(1707,1000) and R==4*D+B
U=F(1771,1000)
assert (-2+(U-B)/2)**2<8*k
# L <= 16A-4z0 < 4+B ensures the linear coefficient is negative
assert 16*A-4*F(1707,1000)<4+B
buckets=[(0,1625,0,1516),(1625,1650,229,1424),(1650,1700,237,1396),(1700,1750,254,1327),(1750,1771,283,1212)]
for lo,hi,ml,ru in buckets:
 if lo:
  L=F(lo,1000);m=F(ml,1000);r=F(ru,1000)
  coef=-2+(L-B)/2
  assert 4*m+coef<0 # polynomial decreasing on [0,m]
  assert 2*m*m+coef*m+k>0
  assert (R-2*m*L)/(1-2*m)<=r
 else: assert F(ru,1000)==R
 print('validated mass bucket',lo,hi,ml,ru,flush=True)
 subprocess.run([sys.executable,'-I','-B','-S',str(p),str(hi),str(ru)],check=True)
