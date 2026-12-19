#!/usr/bin/env python3
"""Exact capacity and forced Gram obstructions for weighted pentagon tables."""
from fractions import Fraction as Q
from itertools import combinations

b = Q(29289, 50000)  # 0.58578 < 2-sqrt(2).
assert (2-b)**2 > 2

def dot(a, b): return sum(x*y for x, y in zip(a,b))

def solve(a, rhs):
    M = [list(row)+[v] for row,v in zip(a,rhs)]
    n = len(rhs)
    for i in range(n):
        piv=next((j for j in range(i,n) if M[j][i]),None)
        if piv is None: return None
        M[i], M[piv] = M[piv], M[i]
        p=M[i][i]; M[i]=[x/p for x in M[i]]
        for j in range(n):
            if j==i: continue
            q=M[j][i]
            if q: M[j]=[x-q*y for x,y in zip(M[j],M[i])]
    return [row[-1] for row in M]

def stationary(K):
    """Every global min has a nonsingular representative with minimal support."""
    n=len(K); out={}
    for s in range(1,n+1):
        for A in combinations(range(n),s):
            M=[[K[i][j] for j in A]+[-1] for i in A]+[[Q(1)]*s+[Q(0)]]
            v=solve(M,[Q(0)]*s+[Q(1)])
            if v is None or min(v[:-1]) <= 0: continue
            lam=v[-1]
            assert sum(v[:-1])==1
            if any(sum(K[i][j]*v[h] for h,j in enumerate(A)) < lam for i in range(n) if i not in A): continue
            out[A]=lam
    return out

def block(sizes, edges):
    n=len(sizes)
    K=[[Q(2, sizes[i]) if i==j else Q(0) for j in range(n)] for i in range(n)]
    for i,j,d in edges: K[i][j]=K[j][i]=d
    return K



def test_aq_free(m,l,x,y,z,w,pb):
    M=block((m,3,1,1,l),((0,2,x),(0,3,y),(1,3,w),(1,4,z),(2,4,pb)))
    assert all(Q(0)<=a<=b for a in (x,y,z,w,pb))
    tab=stationary(M);la=min(tab.values())
    support=(0,1,3,4)
    assert tab[support]==la
    r0=solve([[M[i][j] for j in support] for i in support],[Q(1)]*4)
    assert r0 and min(r0)>0
    r=r0[:2]+[Q(0)]+r0[2:]
    S=sum(r);assert S>0 and la==1/S
    assert all(dot(a,r)>=1 for a in M)
    e=solve([a[:4] for a in M[:4]],[Q(1)]*4)+[Q(0)]
    h=sum(e);assert min(e[:3])>0>e[3] and h>S
    alpha=-e[1]*e[3]/(r[1]*r[3]);assert alpha>0
    D=[[e[i]*e[j]+alpha*r[i]*r[j] for j in range(5)] for i in range(5)]
    assert D[1][3]==D[2][4]==0
    assert min(D[0][2],D[0][3],D[1][4])>0
    a=sum(D[i][j]*(M[i][j]-la) for i in range(5) for j in range(5))
    assert a==h-h*h/S<0
    # All m>=base: dual TDT^T on the new zero raw row has
    # nonnegative coefficients into P,Q, the only new paid shorts.
    assert h*e[2]+alpha*S*r[2]>0
    assert h*e[3]+alpha*S*r[3]>0
    rho=la/2
    for n in (1,4,100):
        lnew=1/(S+Q(n,2))
        assert 2*n*rho*rho-lnew*(1+n*rho)**2==-la
    return la,a,(h+alpha*S)/(h*h+alpha*S*S)


def new_negative(l):
    m=3
    x,y,z=(Q(14,25),Q(14,25),Q(448711,956000)) if l==4 else (Q(0),Q(4195531,7215900),Q(93,250))
    M=block((m,3,1,1,1,l),((0,3,x),(0,4,y),(1,4,b),(1,5,z),(2,4,b),(2,5,b),(3,5,b)))
    assert max(x,y,z)<=b
    values=stationary(M)
    lam=min(values.values())
    if l==4:
        S1,S2=(0,1,2,3),(0,4,5)
        assert lam==values[S1]==values[S2]==Q(478,1681)
    else:
        S2=(0,1,5)
        assert lam==values[S2]==Q(48106,193159)
    r=solve([[M[i][j] for j in S2] for i in S2],[Q(1)]*len(S2))
    assert r and min(r)>0 and sum(r)==1/lam
    assert dot([M[{4:1,5:4}[l]][j] for j in S2],r)==1
    g=1/(1/lam-Q(m,2))
    R=1-m*y/2
    dQ=2-m*y*y/2-g*R*R-3*(b-g*R)**2/(2-3*g)
    U=1-m*x/2
    D=2-m*x*x/2
    dP=D-2*g*U*U/(2-3*g)
    K=g*(3*b-2*R)/(2-3*g)
    cross=K*U-m*x*y/2
    deficit=cross**2-dQ*dP
    assert 2-3*g>0 and dQ>0 and deficit>0
    if l==4:
        assert cross==Q(-19132787,77187500)
        assert deficit==Q(1866199515123,48242187500000)
    else:
        assert K>0 and deficit==Q(24911692008262341308747,211926035237767500000000)
    return lam,deficit

def positive_scalar_checks():
    a=Q(293,500); b=Q(59,100)
    assert (2-a)**2<2 and a<b
    # Signed general, large flanks; nonnegative c<=tau, two u branches.
    assert 13*b*b/4<Q(8,7) and 3*b*b<Q(8,7)
    for u0,u1 in [(Q(0),Q(1,2)),(Q(1,2),Q(1))]:
        assert (Q(3,2)-(1-u0)**2/(2-b if u0 else 2))*(2-b-(b*u1)**2/(2-b)-3*b*b/2)>9*b*b/4
    # m=2.
    n2=2-a*a-a**4/(2-a*a)
    assert 2*max(2*a-1,a*a/2)**2+3*a*a<n2
    assert 2*(5*a/2-1)**2+3*a*a/2<n2
    # m=3; signed E<=1/2, nonnegative E<=1.
    D3=2-3*b*b/2; n3=D3-(3*b*b/2)**2/D3
    assert b*b+2*(5*b/2-1)**2<n3
    assert 2*(b/2)**2+3*b*b<n3
    assert (3*b-1)**2+3*b*b/2<n3
    # Packed norm for arbitrary m and the l=3,4 remaining flanks.
    kap=(3*b*b+(2-3*b)**2)/2; D=2-kap; n0=D-kap*kap/D
    g=1-3*b/2; assert (n0-3*b*b/2)/2>Q(9,25)
    for p in [Q(6,5),3*b]:
        assert p-(2-2*b)**2*(p-2*b)/(8*b*g)-3*b*(p-Q(6,5))/2>0
    p=Q(171,100); Y=Q(152,100); z=Q(573,100)
    assert p*p/4+b*p/2<n0 and Y-kap*kap/D>15*b*b/4
    assert 8*(6-p*p/Y)<z*z and p>2*b
    assert 2*(3*b)*(3*b-2*b)<4*D
    L=(p-2*b)*(6-z)/4
    assert (3*b/2-L)**2+3*b*b/2<n0
    return "all positive scalar inequalities pass"

if __name__=="__main__":
    for m,l,vec in [
        (2,3,(Q(53,100),Q(21,40),Q(14,25),Q(29,50),Q(7,12))),
        (2,4,(Q(0),Q(7,12),Q(5,12),Q(7,12),Q(7,12))),
        (3,5,(Q(0),Q(7,12),Q(3,8),Q(7,12),Q(7,12)))]:
        print("AQ-free",m,l,test_aq_free(m,l,*vec))
    for l in [4,5]:
        print("m=3 k=4",l,new_negative(l))
    print(positive_scalar_checks())
