from fractions import Fraction as F
from itertools import combinations
A=F(577,985)
assert (2-A)**2 < 2 and A < F(3,5)
def w(p,q):
    if min(p,q)==1:return F(0)
    # k=1 via normalized projected coordinate outer product.
    # k>=2 via unnormalized projected partial permutation.
    return A*max(F(3,4),F(p*q-1,2*(p*q-p-q+2)))
def pd(A):
    n=len(A);a=[r[:] for r in A]
    for i in range(n):
        x=a[i][i]
        if x<=0:return False
        for j in range(i+1,n):
            for k in range(j,n):
                a[j][k]=a[k][j]=a[j][k]-a[j][i]*a[k][i]/x
    return True
def orbit(m):
    return min(x[i:]+x[:i] for i in range(5) for x in (m,m[::-1]))
def matrix(m):
    return [[F(1) if i==j else -w(m[i],m[j]) if (i-j)%5 in (2,3) else F(0) for j in range(5)]for i in range(5)]
for n in range(5,14):
    count=0
    for S in combinations(range(1,n),4):
        m=tuple(b-a for a,b in zip((0,)+S,S+(n,)))
        if m!=orbit(m): continue
        assert pd(matrix(m)),(m,matrix(m))
        # Independent rational positive row-scaling test via simple inverse load can be added.
        count+=1
    print(n,count)
print("PASS simultaneous matching decrement bound for all multiplicities 5..13")
