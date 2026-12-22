#!/usr/bin/env python3
"""Exact clipping gate for row-specific AQ and AB debits."""
from fractions import Fraction as F

def psd(M):
    A=[list(row) for row in M]
    for i in range(len(A)):
        p=A[i][i]
        assert p>=0
        if p==0:
            assert all(A[i][j]==0 for j in range(i+1,len(A)))
            continue
        for j in range(i+1,len(A)):
            for k in range(j,len(A)):
                A[j][k]=A[k][j]=A[j][k]-A[i][j]*A[i][k]/p

def parameters(u,v):
    h=2-sum(x*x for x in u)/2
    t=(1-sum(u)/2)/h
    j=[(1-t*x)/2 for x in u]
    b=(1-sum(x*y for x,y in zip(v,j)))/2
    d=sum(x*y for x,y in zip(u,v))/2
    D=2-2*b*b-sum(x*x for x in v)/2-d*d/h
    ell=t*b+d/h; k=t*t/2+1/h
    kap=k+ell*ell/D; theta=t+2*b*ell/D; delta=theta*theta-4*kap*b*b/D
    assert 0<t<=F(1,2) and D>0 and kap>0
    assert delta==(t*t*(2-sum(x*x for x in v)/2)-(1-sum(v)/2)**2/h)/D
    return h,t,j,b,d,D,ell,kap,theta,delta

def moments(c):
    mu=sum(c)/4; s=sum((x-mu)**2 for x in c)
    return mu,s

def solve_box(L,U,kap,theta,delta,b,D):
    if any(x>y for x,y in zip(L,U)) or delta<0:
        return None
    cut=sorted(set(tuple(L)+tuple(U)))
    def clip(r): return [max(x,min(y,r)) for x,y in zip(L,U)]
    def H(mu): return -kap*mu*mu+theta*mu-b*b/D
    def score(r):
        mu,s=moments(clip(r))
        return 8*H(mu)-s*delta
    if delta==0:
        mu0=theta/(2*kap)
        candidates=[r for r in cut if moments(clip(r))[0]==mu0]
        for l,r in zip(cut,cut[1:]):
            ml=moments(clip(l))[0]; mr=moments(clip(r))[0]
            if ml<mu0<mr: candidates.append(l+(r-l)*(mu0-ml)/(mr-ml))
        for r in candidates:
            c=clip(r); mu,s=moments(c)
            if mu==mu0 and s<=2/kap: return c
        return None
    # Exact quadratic optimization on each breakpoint interval,
    # parameter x in [0,1], evaluated at endpoints and concave vertex.
    candidates=list(cut)
    for l,r in zip(cut,cut[1:]):
        f0,f1,fm=score(l),score(r),score((l+r)/2)
        A=2*(f0+f1-2*fm); B=f1-f0-A
        if A<0 and 0<-B/(2*A)<1: candidates.append(l+(r-l)*(-B/(2*A)))
    r=max(candidates,key=score)
    return clip(r) if score(r)>=0 else None

def check(u,v,pj,AB,AQ,PB,c=None):
    h,t,j,b,d,D,ell,kap,theta,delta=parameters(u,v)
    assert all(0<=x<2 and (2-x)**2>=2 for x in u+v+pj+AB+AQ+PB)
    assert all(x<=y for x,y in zip(v,pj))
    assert all(b<=x for x in PB)
    L=[max(F(0),(1-2*z)/t) for z in AB]; U=AQ
    if c is None: c=solve_box(L,U,kap,theta,delta,b,D)
    assert c is not None and all(l<=x<=r for l,x,r in zip(L,c,U))
    mu,s=moments(c)
    H=-kap*mu*mu+theta*mu-b*b/D; Hp=theta-2*kap*mu
    assert 4*kap*H+Hp*Hp==delta
    assert H>=0 and 2-kap*s>=0 and 8*H-s*delta>=0
    z=[(1-t*x)/2 for x in c]; w=[-2*b*y+d*x/h for x,y in zip(c,z)]
    S=[[F(2 if i==j else 0)-2*z[i]*z[j]-c[i]*c[j]/h-w[i]*w[j]/D for j in range(4)] for i in range(4)]
    psd(S)
    R=[[F(2 if i==j else 0) for j in range(12)] for i in range(12)]
    M=[row[:] for row in R]
    def edge(i,j,new,old):
        assert 0<=new<=old
        R[i][j]=R[j][i]=new
        M[i][j]=M[j][i]=old
    for i in range(4):
        for j0 in range(4,8): edge(i,j0,z[i],AB[i])
        edge(i,11,c[i],AQ[i])
    for i in range(4,8): edge(i,8,b,PB[i-4])
    for i in range(2):
        edge(8,9+i,v[i],pj[i]); edge(11,9+i,u[i],u[i])
    q=[F(0)]*4+[F(1,2)]*4+[F(0)]+j+[t]
    assert all(sum(R[i][j]*q[j] for j in range(12))==1 for i in range(12))
    assert all(R[i][j]==M[i][j] for i in range(12) for j in range(12) if q[i]*q[j]>0)
    lam=1/sum(q); psd(R); psd([[x-lam for x in row] for row in R])
    return c,mu,s,8*H-s*delta,lam
u=(F(14,25),)*2; v=(F(11,20),F(23,40)); pj=(F(551,1000),F(576,1000))
h,t,j,b,d,D,ell,kap,theta,delta=parameters(u,v)
star=theta/(2*kap); assert star==F(18519307,71012800)
e=F(1,1000)
AB=(F(1,2),(1-t*(star+3*e/4))/2,F(1,2),F(1,2))
AQ=(star-3*e/4,F(1,3),F(1,3),F(1,3)); PB=(F(1,3),)*4
assert max((1-2*z)/t for z in AB)>min(AQ)  # no uniform c, regardless of chosen v
c0=(star-e,star+e,star,star)
q=check(u,v,pj,AB,AQ,PB,c0)
print("Nonuniform witness determinant",q[3],"shift",q[4])
q=check(u,v,pj,AB,AQ,PB)
print("Clipping algorithm: c",q[0],"determinant",q[3],"shift",q[4])
assert q[3]>0
# Discriminant-zero branch: same chosen u/v, symmetric c=t is valid.
h,t,j,b,d,D,ell,kap,theta,delta=parameters(u,u)
assert delta==0
q=check(u,u,u,(F(1,2),)*4,(F(1,3),)*4,(F(1,3),)*4)
assert q[1]==t and q[3]==0
print("Zero-discriminant branch: c",q[0],"shift",q[4])
# Strictly negative unconstrained discriminant cannot work in the proposed family.
h,t,j,b,d,D,ell,kap,theta,delta=parameters(u,(F(27,50),F(29,50)))
assert delta<0 and solve_box([F(0)]*4,[F(1,2)]*4,kap,theta,delta,b,D) is None
print("Negative-discriminant branch: infeasible")
