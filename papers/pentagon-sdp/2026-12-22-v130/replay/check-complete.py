"""Exact scalar and interval certificates for order-free q240 in S63."""
from fractions import Fraction as F
from pathlib import Path
import runpy

a=F(293,500)
assert 2-a>0 and (2-a)**2<2
D0=2-a*a
S0=2-3*a*a-a**4/D0
assert D0>0 and S0>0
# Upper-bound inverse core factor t=eta/S for nonnegative eta.
assert a/2+a**3/(2*D0)<1-a/2
T=a/(2-a)
eta0=a**3/D0
m0=eta0/S0
assert m0<1
r0=5*a/2-1
Lp=(2*a-1)/(1-a)+a/D0
assert 2*a-1>0
# Individual column norm, either sign eta.
assert 2*a*a+a*a/D0+(2*a*a)**2/S0<2
# Cancellations for 3 vs 1 using actual COP:
# eta>=0; Y>=1; positive coordinate ratios are A,P,J.
assert r0*a*(1+T)/(1-a/2)<a
assert Lp*a<a
assert r0*(a+eta0)*T/(1-a)<a
# eta<0; Y>=1-m0; positive coordinate ratios are A,P,Q.
assert a*(1-m0)-r0*a/(1-a/2)>0
assert a*(1-m0)-(a+a*a*m0)*Lp>0
assert a*(1-m0)-8*r0*m0>0
# Positivity of bracket in Y expression, and <=1.
assert 1-a-a**3/D0>0
# On two-vs-two sign sector, all raw clipping terms:
e0=a*a/(2-a)
U=a+a**3/D0+e0
assert U<1
# eta signs opposite; P attached to exactly one sign side, so the
# polynomial gap need not use P-charge on both sides.
A0=1-a-e0
B0=1-a-a**3/D0-eta0**2/S0
C0=2*eta0*T
assert A0>0 and B0>0
assert C0*C0<4*A0*B0
print('Uniform signs: scalar constants PASS')
print('  individual norm <2:',float(2*a*a+a*a/D0+(2*a*a)**2/S0))
print('  both eta signs same U:', U, float(U))
print('  opposite eta gap endpoints:',A0,B0,'discriminant margin',4*A0*B0-C0*C0)
print('  three-vs-one eta>=0 margins:',
      [float(x) for x in (a-r0*a*(1+T)/(1-a/2),a-Lp*a,a-r0*(a+eta0)*T/(1-a))])
print('  three-vs-one eta<0 large Q margins:',
      [float(x) for x in (a*(1-m0)-r0*a/(1-a/2),a*(1-m0)-(a+a*a*m0)*Lp,a*(1-m0)-8*r0*m0)])
runpy.run_path(str(Path(__file__).with_name('check-missing.py')))
print('PASS all q240 signed sectors')
