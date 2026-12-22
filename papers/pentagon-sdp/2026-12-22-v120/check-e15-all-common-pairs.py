"""E15 common-right Schur pair margins for each common-left profile of size at most 2."""
from fractions import Fraction as F
a=F(293,500);g=2-a*a/2;h=2-2*a*a-a*a/g
rho=1/g;E=a**3/(2*g); L=2*a*a+a*a/g; J=1+L/h;ell=a*a*J/(2*g);d=5*a-2
assert h>0 and a*d/2>E and (a*d/2)*2*a*a>E*E
def P(x):return 2-a*x/2-rho*a*a-max(a*x/2,E)**2/h
def N(x):return a*x/2+rho*a*a+max((a*x/2)*2*a*a,E**2)/h
x=d+2*ell; M=E*2*a*a/h; y=d+2*M/a
assert min(P(x),P(y))>0
slope=a/2+a**3/h
log=-1/(2*ell)+slope/N(d)+(a/2+a*a*x/(2*h))/P(x)
beta=(4*a-6*a*a)/2-E*J
loss1=a*ell*N(d)/P(d)
loss2=M*(a*y*J/2)/P(y)
assert log<0 and beta>max(loss1,loss2)
print('mixed inverse overlap margin',beta-max(loss1,loss2))

# Static SPD floors: equal-type two-row Schurs, and one A/one C.
assert 2-4*a*a-2*rho*a*a>0
assert 2-4*a*a-rho*a*a>0 and E<2*a*a
# Common A1/C1 actual geometric C/C pairing (v110): the adverse product
# |phi_u phi_v|/p peaks at the load x=d after lowering p to P(d+2 ell).
assert 2*ell<d
sameC=(4*a-5*a*a)/2-a*a*ell*d*J/(2*P(x))
assert sameC>0
# No common C, one common A.
t=d+2*E/a
p0=2-a*t/2-rho*a*a
AA=(4*a-5*a*a)/2
CC=AA-E*(a*t/2)/p0
AC=(4*a-6*a*a)/2-E-E*(a*t/2+rho*a*a)/p0
assert min(p0,AA,CC,AC)>0
# Common C-only or common A-only, at most 2 rows. The weak-set
# comparison is the same after switching the two D/F orientations.
theta=F(3,2); normals=tuple(map(F,('0','.037','.052')))
for m,c in enumerate(normals):
    H=a*theta/2+rho*a*a
    assert m*c<1
    if m:assert -E+c*(2-m*(a*d/2+rho*a*a))>0
    assert a*(theta-d)/2-E-c*m*H>0
    assert (4*a-6*a*a)/2-E-c*m*H>0
    assert (4*a-5*a*a)/2-c*m*a*theta-2*m*c*c>0
print('all common-left profiles pass, A1/C1 same-type margin',sameC)
