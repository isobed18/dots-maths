"""E16 q773 B-donor and weak-DF exact margins."""
from fractions import Fraction as F
a=F(293,500); R=5*a/2-1; B=a/(1-a/2)
c=B-a
F0=a*(2-a)/2-R*B
B0=a*(2-2*a)/2-(2*a-1)*B
cc=a*(2-a)/2-(2*a-1)*B-c*R
lo=F0-c/9; hi=B0-(c-F(2,63))*R
assert min(B0-F0,cc,lo,hi,c-F(2,63))>0
print('B-donor margins',cc,lo,hi)
e=F(1,200); T=a/(1-(a+e)/2); f=a/(1-e/2)
wcc=a*(2-a)/2-(2*a-1)*T-(T-a)*R
ff=a*(2-a)/2-R*(f+T-a)
bd_lo=a*(2-a)/2-R*T-c/9
bd_hi=B0-(T-a-F(2,63))*R
assert min(wcc,ff,bd_lo,bd_hi,T-a-F(2,63))>0
print('weak-DF margins',wcc,ff,bd_lo,bd_hi)
