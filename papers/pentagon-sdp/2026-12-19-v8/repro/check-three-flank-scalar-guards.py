from fractions import Fraction as F
a=F(59,100)
assert (2-a)**2<2
B0=3*a
D=2-a*B0
M=3*a*a/D
N=2*a*a/D
C=M*N*a*B0/2
assert (M,N,C)==(F(10443,9557),F(6962,9557),F(379624802769,913362490000))
def L(p,M):return 2-(a*(1-2*p)+a*M/2)/(1-a/2-a*p)
def R(p):return 2-a/(1-a*p)-N
def maxx(p,M):return (a*(1-2*p)-(1-a-a*p)*M)/(1-a/2-a*p)
assert 1-a>0 and 1-a/2-a/2>0 and D>0
assert a*M/2+2*a-2<0 # L increasing p, x upper decreasing p, uniformly in M
assert R(F(1,2))>0 and L(0,M)>0
part=[F(0),F(1,5),F(2,5),F(1,2)]
for lo,hi in zip(part,part[1:]):
    prod=L(lo,M)*R(hi)
    assert prod>C
    print("nonnegative-schur-offdiag margin",lo,hi,prod-C)
assert L(0,F(7,10))*R(F(1,2))>a*a
assert maxx(0,F(7,10))==F(101,235)
assert L(0,M)*R(F(1,2))>F(101,235)**2
print("negative-schur-offdiag margins",
      L(0,F(7,10))*R(F(1,2))-a*a,
      L(0,M)*R(F(1,2))-F(101,235)**2)
print("PASS exact scalar inequalities for both signs")
