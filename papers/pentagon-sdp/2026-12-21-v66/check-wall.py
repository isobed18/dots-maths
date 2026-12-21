#!/usr/bin/env python3
"""Exact wall certificates for two omission sectors of E10 (Python 3 only)."""
from fractions import Fraction as Q
from itertools import product

A,B,C,D,F=((0,9),(1,5,6),(2,8),(3,10),(4,7))
G=(A,B,C,D,F)
E=[(i,j) for k in range(5) for i in G[k] for j in G[(k+1)%5]]
a=Q(293,500)
delta=2-3*a
T0,T1=Q(219,1000),Q(11,50)
bad={406,436,438,468,470,500}
def bases(S, adjacent=False):
    P=sorted(S),sorted(set(range(11))-set(S))
    return ([(i,j) for p in P for i,j in zip(p,p[1:])] if adjacent
            else [(i,p[0]) for p in P for i in p[1:]])

def wall(mask,floor,paid=(),tau=0):
    M=[[Q(2)*(i==j) for j in range(11)] for i in range(11)]
    cross=lambda i,j: (mask>>i ^ mask>>j)&1
    for i,j in E:
        M[i][j]=M[j][i]=a if cross(i,j) else delta if i in floor or j in floor else Q(0)
    for i,j in paid:
        if not cross(i,j):
            M[i][j]=M[j][i]=-tau
    return M

def compress(M,b):
    return [[M[i][j]-M[i][l]-M[k][j]+M[k][l]
             for j,l in b] for i,k in b]

def fraction_pivots(H):
    R=[r[:] for r in H]; out=[]
    for k in range(len(R)):
        p=R[k][k]
        out.append(p)
        if p<=0:
            break
        for i in range(k+1,len(R)):
            for j in range(i,len(R)):
                R[i][j]=R[j][i]=R[i][j]-R[i][k]*R[k][j]/p
    return out

def integer_det(H):
    # Fraction-free Bareiss, with scaling clearing denominators.
    from math import lcm
    n=len(H)
    d=lcm(*(x.denominator for row in H for x in row))
    R=[[int(d*x) for x in row] for row in H]
    s=prev=1
    for k in range(n-1):
        if R[k][k]==0:
            j=next((j for j in range(k+1,n) if R[j][k]),None)
            if j is None:return Q(0)
            R[j],R[k]=R[k],R[j];s=-s
        p=R[k][k]
        for i in range(k+1,n):
            for j in range(k+1,n):
                R[i][j],r=divmod(p*R[i][j]-R[i][k]*R[k][j],prev)
                assert r==0
            R[i][k]=0
        prev=p
    return Q(s*R[-1][-1],d**n)

def interpolation(f):
    # Degree <=2: the coefficient of tau has rank <=2 for each wall.
    C=f(Q(0)); X=f(Q(1)); Y=f(Q(-1))
    return C,(X-Y)/2,(X+Y)/2-C

def positive_on(p,sgn):
    c,b,a=p; h=T1-T0
    f0=sgn*(c+b*T0+a*T0*T0)
    f1=f0+sgn*h*(b+2*a*T0)/2
    f2=sgn*(c+b*T1+a*T1*T1)
    return min(f0,f1,f2)>0

def run():
    wb=bases(B)
    paid=list(product(B,D))
    worst=None
    for m in range(1024):
        v0=fraction_pivots(compress(wall(m,B,paid,T0),wb))
        v1=fraction_pivots(compress(wall(m,B,paid,T1),wb))
        assert len(v0)==len(v1)==9 and min(v0)>0 and min(v1[:-1])>0
        assert (v1[-1]<0 if m in bad else v1[-1]>0)
        if m not in bad:
            continue
        getH=lambda t:compress(wall(m,B,paid,t),wb)
        c,b,a2=interpolation(lambda t:integer_det(getH(t)))
        scale=-Q(32,244140625)
        assert (c,b,a2)==tuple(scale*z for z in (-2514926967,8907493000,11598468750))
        # At the positive determinant root, solve first 8 equations with z8=1.
        # Cramer denominators are positive by the strict leading block.
        def num(t, k):
            H=getH(t)
            R=[row[:8] for row in H[:8]]
            for i in range(8):
                R[i][k]=-H[i][8]
            return integer_det(R)
        coeff=[interpolation(lambda t,k=k:num(t,k)) for k in range(8)]
        coeff.append(interpolation(lambda t:integer_det([r[:8] for r in getH(t)[:8]])))
        Y=[[Q(0)]*3 for _ in range(11)]
        for (i,j),p in zip(wb,coeff):
            for k,v in enumerate(p):
                Y[i][k]+=v
                Y[j][k]-=v
        # z8=1 makes y10>0; other signs must match the cut or its complement.
        for i in range(11):
            sgn=1 if ((m>>i)^(m>>10))&1==0 else -1
            assert positive_on(Y[i],sgn), (m,i,Y[i],sgn)
    bc=bases(A+C,adjacent=True)
    best=None
    for m in range(1024):
        piv=fraction_pivots(compress(wall(m,(1,5)),bc))
        assert len(piv)==9 and min(piv)>0
        z=min((p,m,k) for k,p in enumerate(piv))
        best=z if best is None or z<best else best
    assert best==(Q(1885065604,19582236401),438,8)
    print('q98: 1024 sign forms; six sharp walls, each with compatible strict null signs')
    print('q773: 1024 sign forms; minimum positive pivot, mask, number:',best)

if __name__=='__main__':
    run()
