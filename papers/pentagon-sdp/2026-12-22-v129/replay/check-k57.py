from fractions import Fraction as F
# a=2-sqrt(2): exact rational upper A and minimum opposite mass lower z0.
A,z=F(293,500),F(1707,1000)
k=z-F(3,2)
assert k==F(207,1000)
assert F(0)<k<F(1,2)
assert 2>F(2-A)**2 # A>a
assert 2>(2*z-2)**2 # z<1/a=1+sqrt(2)/2
assert 35*A*A<16 # strict aggregate wall for K5,7
assert 36*A*A<16 # also for K6,6
assert 3*A/2<1
for N,target in [(4,F(88640132597,78339750000)),(5,F(5595228393,70830500000))]:
    assert N*A>2
    S=A*(4*N*A-4*z)
    assert S<4
    QR=sum((N*A-4*t)**2 for t in ([k]+[F(1,2)]*3))
    R=F(N,2)+QR/(2*(4-S))
    lower=2-A*A*R
    assert lower==target>0
    print('K5,7 active 4 ×',N,'S=',S,'positive left Schur margin=',lower)
