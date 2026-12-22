"""Rational margins for E16 q13 with D3 residual zero."""
from fractions import Fraction as F
a=F(293,500); h=1/a-F(3,2); d=2-1/a
W0=(4+6*a)*d
R=(1-2*h+a*W0/4)/(F(1,2)+a/4-a*h/2)
W1=(4+2*R)*d
s=F(107,100); H=4-s*s; k=2*F(7,4)*s*a*a/H
assert h>0 and d>0 and 1-a*a*W0/8>0
assert 3*a<W1<4*a and s*s-3*a*a-(W1-3*a)**2>0
T=2-8*a*a/H; Z=2-6*a*a/H-a*a/2; C=2-a*a/2
A1,B1,L1=T-a*a/2,Z-a*a/2,a*a/2+k
A2,B2,L2=T,Z-a**4/(4*C),a+k
assert min(A1,B1,A2,B2,C)>0
v1,v2=A1*B1-L1*L1,A2*B2-L2*L2
assert min(v1,v2)>0
print('E16 q13 D-exact', W1, s*s-3*a*a-(W1-3*a)**2, v1,v2)
