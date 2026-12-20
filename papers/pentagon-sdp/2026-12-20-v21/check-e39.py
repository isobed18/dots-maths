#!/usr/bin/env python3
"""Exact integer sign-cut and rational-contraction replay for E39."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

# Move the quadratic cap up to 293/500 (checked below).
N,p,d,e=11,0,3,4
B=(1,5,6,7,8)
C=(2,9,10)
R=(p,)+C
H=(498,1541,490,1556,9,1541,1541,1541,1541,490,490)
E = ({tuple(sorted((i,j))) for i in B for j in R} |
     {tuple(sorted((d,j))) for j in C} | {(p,e),(d,e)})
assert len(E)==25 and all(H[i] == sum(1<<j for j in range(N)
                                     if tuple(sorted((i,j))) in E) for i in range(N))
a=F(293,500); delta=2-3*a
assert (2-a)**2<2 and a<F(3,5) and delta>F(1,5)

def pd(M):
    """Bareiss leading principal minors (rows of M are privately mutable)."""
    old=1
    for i in range(len(M)):
        piv=M[i][i]
        if piv<=0:
            return False
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                v,r=divmod(piv*M[j][k]-M[j][i]*M[i][k],old)
                assert r==0
                M[j][k]=M[k][j]=v
        old=piv
    return True
def project(Q,V):
    return [[Q[i][j]-Q[b][j]-Q[i][c]+Q[b][c] for j,c in V] for i,b in V]

# Deliberately use B anchor 8, non-B anchor 10. Each vector has plus at i.
mass=[(i,10) for i in range(10)]
slice_=[(i,8 if i in B else 10) for i in range(11) if i not in (8,10)]
bad=Counter()
for s in range(1<<(N-1)):
    Q=[[1000 if i==j else 293*int((i,j) in E or (j,i) in E)*((s>>i^s>>j)&1)
        for j in range(N)] for i in range(N)]
    assert pd(project(Q,slice_))
    if not pd(project(Q,mass)):
        T={i for i in range(N) if (s>>i)&1}
        if len(T.intersection(B))<=2:
            T=set(range(N))-T
        u,v=len(T.intersection(B)),len(T.intersection(R))
        assert u>=3 and v<=1
        bad[u,v]+=1
assert sum(bad.values())==180
print("PASS E39:",sum(bad.values()),"adverse sign cuts; all 1024 slice forms PD;",sorted(bad.items()))

b=F(3,5); h=b/2
lhs=2-b*b-b*h/(1-h*h)
rhs=b*h*h/(1-h*h)
assert lhs>0 and rhs/lhs == F(135,3281)
assert b*rhs/lhs<F(1,5)
print("PASS E39: residual contraction X/Y <= 135/3281")
