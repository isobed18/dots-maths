#!/usr/bin/env python3
"""Exact rational example and identity checks for the 12-site long-preserving construction."""
from fractions import Fraction as F

def pd_or_psd(M):
    A=[row[:] for row in M]
    for i in range(len(A)):
        p=A[i][i]
        assert p >= 0
        if p == 0:
            assert all(A[i][j] == 0 for j in range(i+1,len(A)))
            continue
        for j in range(i+1,len(A)):
            for k in range(j,len(A)):
                A[j][k]=A[k][j]=A[j][k]-A[i][j]*A[i][k]/p

def physical(x):
    return 0<=x<2 and (2-x)**2>=2

def verify(u,v,pj,ab,aq,pb,c=None):
    assert all(physical(x) for x in (*u,*v,*pj,ab,aq,pb))
    assert all(0<=x<=y for x,y in zip(v,pj))
    D=2-sum(x*x for x in u)/2; H=2-sum(x*x for x in v)/2
    R=1-sum(u)/2; t=R/D; W=-sum(x*y for x,y in zip(u,v))/2
    j=[(1-t*x)/2 for x in u]
    b=(1-sum(x*y for x,y in zip(v,j)))/2
    L=H-2*b*b-W*W/D; ell=t*b-W/D; k=t*t/2+1/D
    g=L*k+ell*ell; B=t*L+2*b*ell
    assert L>0 and g>0
    assert B*B-4*g*b*b==L*(t*t*H-(1-sum(v)/2)**2/D)
    if c is None: c=B/(2*g)
    f=(1-c*t)/2
    schur=[[t*c-k*c*c,-b+c*ell],[-b+c*ell,L]]
    det=schur[0][0]*L-schur[0][1]**2
    assert det>=0 and schur[0][0]>=0
    assert 0<=c<=aq and 0<=b<=pb and 0<=f<=ab
    # 12 fine labels, blocks A=(0..3), B=(4..7), P=8, J=(9,10), Q=11.
    A=range(4); BB=range(4,8); P=8; J=(9,10); Q=11; n=12
    R0=[[F(2 if i==j else 0) for j in range(n)] for i in range(n)]
    M=[row[:] for row in R0]
    def edge(x,y,new,old):
        assert new<=old and 0<=new
        R0[x][y]=R0[y][x]=new
        M[x][y]=M[y][x]=old
    for i in A:
        for z in BB: edge(i,z,f,ab)
        edge(i,Q,c,aq)
    for z in BB: edge(z,P,b,pb)
    for index,z in enumerate(J):
        edge(z,P,v[index],pj[index])
        edge(z,Q,u[index],u[index])
    q=[F(0)]*4+[F(1,2)]*4+[F(0)]+j+[t]
    assert all(sum(R0[i][z]*q[z] for z in range(n))==1 for i in range(n))
    assert all(R0[i][z]==M[i][z] for i in range(n) for z in range(n) if q[i]*q[z]>0)
    lam=1/sum(q)
    assert lam==1/(3+t*(1-sum(u)/2))
    pd_or_psd(R0)
    pd_or_psd([[R0[i][z]-lam for z in range(n)] for i in range(n)])
    return t,c,b,f,det,lam

u=(F(14,25),)*2
a=F(29289,50000); z=F(448711,956000)
# Exact-long comparator for the J-deletion witness: weaker uniform original AB bound z suffices.
t,c,p,b,e,l=verify(u,u,u,z,a,a,F(275,1054))
assert t==c==p==F(275,1054) and b==F(1035291,2221832) and e==0 and l==F(1054,3283)
print("Fixed J deletion: exact-long comparison; shift",l)
# Crossed PJ entries: genuine angular inputs violate the componentwise sufficient condition.
v=(F(11,20),F(23,40)); pj=(F(551,1000),F(576,1000))
t,c,p,b,e,l=verify(u,v,pj,F(1,2),F(1,3),F(1,3))
assert c==F(18519307,71012800) and p==F(2191,8432) and b==F(5294473,11362048)
assert pj[0]<u[0] and e>0 and c<F(1,3) and p<F(1,3) and b<F(1,2)
print("Crossed PJ: det",e,"own shift",l)
# A different region violates PB>=t even though PJ dominates QJ.
v=(F(364,625),)*2; pj=(F(584,1000),)*2
t,c,p,b,e,l=verify(u,v,pj,F(47,100),F(14,25),F(254,1000),F(275,1054))
assert p==F(6623,26350) and F(254,1000)<t and e==F(81334556079,22686293365000)
print("Lower PB: det",e,"own shift",l)
