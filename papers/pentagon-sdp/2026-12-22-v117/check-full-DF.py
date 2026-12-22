#!/usr/bin/env python3
"""E15 full physical D-F: constants for B-omitting support uniqueness and C'≤2."""
from fractions import Fraction as Q
a=Q(293,500)
assert 0<a<1 and (2-a)**2<2
S=2-a*a
eta=2*a-3*a*a-a**4/S
U=5*a*a/2+a**4/S
assert eta==Q(3656422301,51768875000)>0
assert U==Q(192512347597,207075500000)<1
# At most 2 appended common B sites: H=2I-L, 0≤L_ij≤U.
assert 2-2*U>0
rho=2/(4-a*a);e=a**3/(4-a*a);d=5*a-2;theta=Q(7,5)
res=[]
for m,c in [(0,Q(0)),(1,Q(1,25)),(2,Q(13,250))]:
 assert m*c<1
 if m:assert -e+c*(2-m*(a*d/2+rho*a*a))>0
 assert a*(theta-d)/2-e-c*m*(a*theta/2+rho*a*a)>0
 rhoAA=(4*a-5*a*a)/2-c*m*a*theta-2*m*c*c
 rhoAC=(4*a-6*a*a)/2-e-c*m*(a*theta/2+rho*a*a)
 assert rhoAA>0 and rhoAC>0
 res.append((rhoAA,rhoAC))
assert min(x for x,y in res)==Q(543431,2500000)
assert min(y for x,y in res)==Q(28093828289,1142688750000)
print("full-DF constants: eta",eta,"B/B upper",U,"AA AC",res[-1])
