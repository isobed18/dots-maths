from fractions import Fraction as F
A,k,z=F(293,500),F(207,1000),F(1707,1000)
assert 2>F(707,500)**2 and (F(3,2))**2>2
# k<1/(2-sqrt(2))-3/2 = (sqrt(2)-1)/2.
assert (2*k+1)**2<2
for n,want in [(4,(F(10300382597,39169875000),F(88640132597,78339750000))),
               (5,(F(2791132597,35415250000),F(5595228393,70830500000)))]:
    x=[k]+[F(1,2)]*3; y=([F(0)]+x if n==5 else x)
    assert len(x)==4 and len(y)==n and sum(x)==sum(y)==z
    assert min(n*A-2,4*A-2)>0
    S=A*(4*n*A-4*z); assert S<4
    QR=sum((n*A-4*t)**2 for t in x); QC=sum((4*A-4*t)**2 for t in y)
    L=2+QC/(2*(4-S)); R=F(n,2)+QR/(2*(4-S))
    got=(2-(6-n)*A*A*L,2-A*A*R)
    assert got==want and min(got)>0
    print(n,S,*got)
