from fractions import Fraction as F
a,c,c9,d=map(F,('293/500','27/50','53/100','103/200'))
h=(1-a/2)/2
for _ in range(4):
 p_hi=(F(3,2)-F(3,2)*c-d*h/2)/(1-F(3,2)*c*a)
 r_lo=1-a*p_hi
 v_hi=(1-c*r_lo-d*h)/2
 h=(1-a*v_hi)/2
assert h>F(103,250)
r0=(1-F(3,2)*a+a*d*F(103,250)/2)/(1-F(3,2)*a*c)
beta=F(3,2)*a*c9/(1-F(3,2)*a*c)
assert r0>F(87,250) and beta>a
D=2-a/4
C=c+c9/D
pmin=(F(3,2)-a/4-F(3,2)*a*(1+F(3,4)/D))/(1-F(3,2)*a*C)
assert 1-F(3,2)*a*C>0 and pmin>F(1,4) and 1-c*pmin<F(383,500)
zlo=(F(271,500)+F(3,2)*c*c*F(271,500))/2
assert zlo/((1-c/4)/2)>a/(1-a/2)
assert 3*a/2<1
D3=2-a*a/2
assert 1-a*a*(1+1/D3)*(1+1/(2-a*a))>0
print('PASS E11 contact iteration, saturation ratios and uniform capped SPD')
