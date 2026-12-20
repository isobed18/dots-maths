#!/usr/bin/env python3
"""Exact cut, reweighted tangent slice and rational row bounds for m=5,...,10."""
from fractions import Fraction as F
from itertools import product
from math import comb
from collections import Counter

A=F(293,500)
assert (2-A)**2<2 and A<F(3,5) and 2-3*A>F(1,5)
def pd(M):
    M=[r[:] for r in M]
    prev=1
    for i in range(len(M)):
        t=M[i][i]
        if t<=0:
            return False
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                q,r=divmod(t*M[j][k]-M[j][i]*M[i][k],prev)
                assert not r
                M[j][k]=M[k][j]=q
        prev=t
    return True
def slice_matrix(T,w,drop):
    u=[i for i in range(len(T)) if i!=drop]
    s=w[drop]
    return [[s*s*T[i][j]-s*w[i]*T[drop][j]-s*w[j]*T[i][drop]
             +w[i]*w[j]*T[drop][drop] for j in u] for i in u]

full_expected={5:180,6:560,7:1517,8:3752,9:9428,10:23560}
for m in range(5,11):
    # Order p,d,e,C,C,C,B,...,B. R is p and the three C sites.
    n=m+6; p,d,e=0,1,2; C=range(3,6); B=range(6,n)
    E=[(p,e),(d,e)]+[(d,j) for j in C]+list(product(B,(p,*C)))
    w=([1]*6 if m<10 else [2,1,4,4,4,4])+[0]*(m-1)
    total=bad=bal=0; minority=Counter()
    # Complement forces p into the negative half. Permute C and B separately.
    for ds,es,c,b in product(range(2),range(2),range(4),range(m+1)):
        s=[0,ds,es]+[1]*c+[0]*(3-c)+[1]*b+[0]*(m-b)
        Q=[[1000*(i==j) for j in range(n)] for i in range(n)]
        for i,j in E:
            if s[i]!=s[j]:
                Q[i][j]=Q[j][i]=293
        T=[[Q[i][j]-Q[i][-1]-Q[-1][j]+1000 for j in range(n-1)]
           for i in range(n-1)]
        assert pd(slice_matrix(T,w,5))
        k=comb(3,c)*comb(m,b); total+=k
        if pd(T):
            continue
        bad+=k
        if c!=2:
            assert (b if c<2 else m-b)>=3
            continue
        bal+=k
        minor=min(m-b,b)
        minority[minor]+=k
        if m<10:
            assert minor<=3
        else:
            assert minor<=4 or (b,ds,es)==(5,0,1)
            # For that last profile, complement to p+,d+,one C+,e-, B+5.
    assert total==1<<(n-1)
    assert bad==full_expected.get(m,bad)
    print(m,total,bad,bal,sorted(minority.items()))

# Single positive R (all m<=10), and balanced cuts of minority size <=4.
a=F(3,5)
beta=F(1,3); gamma=F(1,10)
assert a*(7*a/2+beta)<2
assert a*gamma/(2-a*(7*a/2+beta))==F(1,9)
assert a/9<F(1,5)
r=a*gamma/(1-a*(2*a+beta))
assert r==F(3,4) and a*((2*a+beta-1)*r+gamma)<1-a
# Remaining m10 balanced profile p+,d+,e-, one C+, five B+.
h=A/2; alpha=h/(1-h*h); beta=h*h/(1-h*h)
s=2-5*A*A-A*alpha
assert s>0
r=A*beta/s
assert r<F(3,5)
assert A*((5*A/2+alpha-1)*F(3,5)+beta)<1-A
print("PASS ordinary comparison cut and contact gates: m=5 through 10")
