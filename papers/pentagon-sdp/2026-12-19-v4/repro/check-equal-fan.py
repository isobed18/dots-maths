#!/usr/bin/env python3
"""Evidence for the all-size equal nonadjacent two-plus-one fan argument."""
from fractions import Fraction as F
A=F(577,985)
assert (2-A)**2==2-F(1,985**2)
u=1/(2+A)
assert F(3867,10000)<u<F(3868,10000)
r,D=4*u-1,8*u*u
assert F(19,16)<D<F(6,5)
assert 4*u*u/r+4*u*u/3<F(13,10)
for m,test in ((1,F(2,15)),(2,F(8,15))):
    assert D*D*m*(3/r+1)/(36*(3-m))<test
assert (2-D/2)**2/4<F(1,2)
assert (1-F(3,10)**2)*(1-F(1,2))>F(2,15)
assert (1-F(3,10)**2)*(1-F(1,4))>F(8,15)
def build(p,m,different):
    k=3-m
    assert p>=3 and (k==2 or not different)
    t=1/(F(p,2)+2*u)
    R=[F(2) if i<m else 2-D/(p-m) for i in range(p)]
    X=[[x/p for _ in range(p)] for x in R]
    x0=R[-1]/p
    def P(i,j): return F(i==j)-F(1,p)
    pairs=[(m+i,i if different else 0) for i in range(k)]
    if different:
        scale=x0/(1-F(2,p)+F(2,p*p))
        for i in range(p):
            for j in range(p):
                X[i][j]-=scale*sum(P(i,a)*P(j,b) for a,b in pairs)
    else:
        for i in range(p):
            f=x0/(1-F(1,p))*(1 if m<=i<m+k else -F(k,p-k))
            for j in range(p): X[i][j]-=f*P(j,0)
    assert all(X[i][j]==0 for i,j in pairs)
    assert list(map(sum,X))==R and all(sum(col)==2-D/p for col in zip(*X))
    K=[[F(2*(i==j))-t for j in range(2*p+1)] for i in range(2*p+1)]
    for i in range(p):
        for j in range(p):K[i][p+j]=K[p+j][i]=X[i][j]-t
    H=[row[:] for row in K]
    for i in range(len(H)):
        h=H[i][i]
        assert h>0
        for j in range(i+1,len(H)):
            for l in range(i+1,len(H)): H[j][l]-=H[j][i]*H[i][l]/h
    c=1/(2*u)
    P1=[-c if i<p else -1 if i==2*p else 0 for i in range(2*p+1)]
    Q1=[-c if p<=i<2*p else -1 if i==2*p else 0 for i in range(2*p+1)]
    def act(v,i):return sum(a*b for a,b in zip(v,K[i]))
    def dot(v,w):return sum(w[i]*act(v,i) for i in range(len(w)))
    assert dot(P1,P1)==dot(Q1,Q1)==2-t and dot(P1,Q1)==-t
    assert act(P1,2*p)==act(Q1,2*p)==A-t
    for i in range(p):
        assert act(P1,i)==act(Q1,i+p)==-t and act(Q1,i)+t==c*(2-R[i])
        if i<m: assert act(Q1,i)==-t
for p in (3,4,5,13):
    build(p,1,False);build(p,1,True);build(p,2,False)
print("PASS rational scalar bounds and 12 exact Gram witnesses")
