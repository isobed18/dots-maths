#!/usr/bin/env python3
from fractions import Fraction as Q
a=Q(293,500); delta=2-3*a
c0=(2-a*a)/a
z0=2*(c0/a-1)/(3*a)-c0
assert z0==Q(19162550801,12576878500)>0
assert 2/(3*a*a)>1
dmax=a*a*(Q(5,2)-1/a)/(2-2*a*a+(delta*delta+a*a*delta)*z0/2)
assert dmax==Q(285589468538750000,1489449734371747143)
assert 1/a-Q(3,2)-dmax==Q(12867989295273904303,872817544341843825798)>0
D=(2-3*a*a/2)*(2-a*a)-a*a
assert D==Q(264563152403,125000000000)>0
assert a*(4-5*a)/2-3*a**5/D==Q(5703009529354853,26456315240300000)>0
b=(1-a/2)/(2-a*a/2)
assert 2*b>Q(499,1000) and (2*a-1)/b<Q(689,1000)
# Exact physical-cap identities in Q[sqrt(2)].
def lift(x):
    return x if isinstance(x,tuple) else (Q(x),Q(0))
def add(x,y):
    x,y=lift(x),lift(y);return (x[0]+y[0],x[1]+y[1])
def mul(x,y):
    x,y=lift(x),lift(y);return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def sub(x,y):return add(x,mul(-1,y))
f=(Q(2),Q(-1)); d=sub(2,mul(3,f))
A=sub(f,mul(d,sub(1,f))); C=sub(sub(1,d),mul(Q(1,2),mul(sub(f,d),f)))
T=sub(2,mul(f,f))
assert mul(A,mul(f,f))==mul(mul(d,sub(1,f)),T)
assert sub(mul(C,T),mul(A,f))==mul(mul(2,d),T)
assert 6**2*2>8**2  # 2 delta > 0
print("q1541: exact D-mass, inverse-pairing, matching, and physical cancellation checks PASS")
