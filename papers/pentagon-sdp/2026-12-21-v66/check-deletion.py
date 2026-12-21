#!/usr/bin/env python3
"""Independent exact deletion wall for the E10 three-site omission."""
from fractions import Fraction as Q
from itertools import product
from math import lcm

A,B,C,D,F=((0,9),(1,5,6),(2,8),(3,10),(4,7))
G=A,B,C,D,F
S=sorted(set(range(11))-set(B))
core=list(product(A,F))+list(product(F,D))+list(product(D,C))
genuine=[(i,j) for k in range(5) for i,j in product(G[k],G[(k+1)%5])]
basis=list(zip([i for i in range(11) if i!=1],[i for i in range(2,11)]))
assert len(basis)==9 and basis[0]==(0,2)
a=Q(293,500)

def solve(H,b):
    R=[r[:]+[z] for r,z in zip(H,b)]
    n=len(R)
    for k in range(n):
        p=R[k][k];assert p>0
        for i in range(k+1,n):
            v=R[i][k]/p
            for j in range(k+1,n+1):
                R[i][j]-=v*R[k][j]
    x=[0]*n
    for k in reversed(range(n)):
        x[k]=(R[k][-1]-sum(R[k][i]*x[i] for i in range(k+1,n)))/R[k][k]
    return x

def sign(m,i,j):
    return bool((m>>i^m>>j)&1)
def M(m,a):
    T=[[2*(i==j)*Q(1) for j in range(11)] for i in range(11)]
    for i,j in genuine:
        T[i][j]=T[j][i]=a if sign(m,i,j) else 2-3*a if i in B or j in B else 0*a
    return T
def small(T):
    return [[T[i][j]-T[i][l]-T[k][j]+T[k][l] for j,l in basis]for i,k in basis]

def bareiss(H):
    d=lcm(*(Q(v).denominator for row in H for v in row));p0=1
    R=[[int(d*z)for z in row]for row in H]; piv=[]
    for k in range(len(R)):
        p=R[k][k];piv.append(Q(p,d*p0))
        if p<=0:return piv
        for i in range(k+1,len(R)):
            for j in range(i,len(R)):
                R[i][j],r=divmod(p*R[i][j]-R[i][k]*R[k][j],p0)
                assert r==0
                R[j][i]=R[i][j]
        p0=p
    return piv

class L:
    def __init__(self,a=0,b=0):
        self.a,self.b=Q(a),Q(b)
    @staticmethod
    def cast(x):return x if isinstance(x,L) else L(x)
    def __add__(x,y):
        y=L.cast(y);return L(x.a+y.a,x.b+y.b)
    __radd__=__add__
    def __neg__(x):return L(-x.a,-x.b)
    def __sub__(x,y):return x+-L.cast(y)
    def __rsub__(x,y):return L.cast(y)+-x
    def __mul__(x,y):
        y=L.cast(y);return L(x.a*y.a+2*x.b*y.b,x.a*y.b+x.b*y.a)
    __rmul__=__mul__
    def __truediv__(x,y):
        y=L.cast(y); return x*L(y.a,-y.b)*(1/(y.a*y.a-2*y.b*y.b))
    def sign(x):
        a,b=x.a,x.b
        if not b:return (a>0)-(a<0)
        if not a:return (b>0)-(b<0)
        if a*b>0:return 1 if a>0 else -1
        return (1 if a>0 else -1)*(1 if a*a>2*b*b else -1)
    def __repr__(x):return str((x.a,x.b))

def field_check(mask):
    H=[[L.cast(z)for z in row]for row in small(M(mask,L(2,-1)))];n=len(H)
    for k in range(n):
        p=H[k][k]
        if k==n-1:
            assert p.sign()==0,(mask,k,p)
            return 1
        assert p.sign()>0,(mask,k,p)
        for i in range(k+1,n):
            for j in range(i,n):
                H[i][j]=H[j][i]=H[i][j]-H[i][k]*H[k][j]/p

def clipped(mask):
    # Form a budget on deviations from the appropriate orthant endpoint.
    T=M(mask,a)
    P=[[T[i][j] for j in S]for i in S]
    q=solve(P,[Q(1)]*8)
    tests=[([Q(i==j)for j in range(8)],-x,i) for i,x in enumerate(q) if x<0]
    v=[Q(i in A+C)for i in S]
    t=1/a-sum(x*y for x,y in zip(q,v))
    if t>0:tests.append((v,t,'endpoint'))
    assert tests,(mask,q)
    for ell,margin,typ in tests:
        beta=solve(P,ell)
        sig=[-1 if sign(mask,i,j) else 1 for i,j in core]
        c=[(max(0,-s*beta[S.index(i)])+max(0,-s*beta[S.index(j)]))/2
            for (i,j),s in zip(core,sig)]
        # On this orthant, dropping zero-budget deviations and scaling down
        # to the equality slice can only lower the quadratic form.
        active=[k for k in range(12) if c[k]>0]
        n=len(active)
        c=[c[k] for k in active]
        pts=set()
        for j in range(n):
            for Z in product((Q(0),a),repeat=n-1):
                x=(margin-sum(u*v for u,v in zip(c[:j]+c[j+1:],Z)))/c[j]
                if 0<=x<=a:pts.add(Z[:j]+(x,)+Z[j:])
        best=None
        for z in sorted(pts):
            zz=dict(zip(active,z))
            for k,((i,j),s) in enumerate(zip(core,sig)):
                T[i][j]=T[j][i]=(a if s<0 else Q(0))+s*zz.get(k,0)
            piv=bareiss(small(T))
            if min(piv)<=0:
                break
            z0=min(piv)
            best=z0 if best is None else min(best,z0)
        else:
            print('clipped',mask,typ,len(pts),best,flush=True)
            return (typ,len(pts),best)
    raise AssertionError((mask,len(tests),q))

if __name__=='__main__':
    bad=[]
    for mask in range(1024):
        if mask&2:continue
        if min(bareiss(small(M(mask,a))))<=0:bad.append(mask)
    assert bad==[240,248,773,781,789,901,917],bad
    for mask in (248,781,789,901):
        field_check(mask)
    print('physical boundary: four exact zero last pivots; all earlier pivots positive',flush=True)
    reports={m:clipped(m) for m in (240,773,917)}
    assert {m:v[1] for m,v in reports.items()}=={240:140,773:132,917:140}
    assert min(v[2] for v in reports.values())==Q(1554829490907821428,6181499419053705357)
