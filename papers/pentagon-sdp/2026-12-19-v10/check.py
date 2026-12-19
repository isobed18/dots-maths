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


def fixture(k,l):
    m0=2 if l==3 else 4
    z,w={3:(Q(11,20),b),4:(Q(4767,10000),b),5:(Q(3999,10000),Q(7,12))}[l]
    H=2-Q(3*l,2)*z*z
    r=1-Q(l,2)*z
    alpha=3*r/H
    R=w*alpha
    delta=r*alpha
    assert min(H,alpha,1-z*alpha)>0
    if l==3:
        y=[1-R]*2
        x=[y[0]+Q(1,500)]*2
    elif l==4:
        y=[(1-R)/2]*4
        x=[Q(1,2) if k==4 else Q(0)]*4
    else:
        t=Q(5857,10000)
        y=[t,t,t,2-3*t-2*R]
        x=[t,t,t,2-3*t] if k==5 else [Q(0)]*4
    assert min(x+y+[z,w])>=0 and max(x+y+[z,w])<=b
    # Order J (or J123,J4), I, optional Aextra, P,Q,B.
    J=[(m0,0)] if l<5 else [(3,0),(1,3)]
    dims=[n for n,_ in J]+[3]+([k-3] if k>3 else [])+[1,1,l]
    i=len(J)
    P=len(dims)-3; QQ=P+1; B=P+2
    edges=[(i,QQ,w),(i,B,z),(P,B,b)]
    if k>3: edges += [(i+1,QQ,b),(i+1,B,b)]
    for j,(_,offset) in enumerate(J):
        edges += [(j,P,x[offset]),(j,QQ,y[offset])]
    K=block(dims,edges)
    la=1/(Q(m0+l,2)+delta); g=1/(Q(l,2)+delta)
    D=2-3*g
    assert D>0
    tab=stationary(K)
    exact={3:Q(73,193),4:Q(31827133,127634266),5:Q(32023997,144107994)}[l]
    assert min(tab.values())==la==exact
    assert any(tab[S]==la and set(S)==set(range(i+1))|{B} for S in tab)
    # Exact right-law contact, including the sole zero coordinate Q.
    si=alpha/3; sb=(1-z*alpha)/2
    assert 2*si+l*z*sb==1 and 2*sb+3*z*si==1 and sum(y)/2+3*w*si==1
    assert Q(m0,2)+3*si+l*sb==1/la
    Y=2-dot(y,y)/2
    Bq=Y-g*R*R-3*(w-g*R)**2/D
    slope=g*(3*w-2*R)/D
    assert Bq>0 and slope>0
    d=dot(x,y)/2
    if not sum(x):
        Pmax=2-2*g/D; gap=slope
    elif l==3:
        u0=1-sum(x)/2
        Pmax=2-2*g*u0*u0/D; gap=slope*u0-d
    elif l==4:
        # u < 3/20 from the exact all-long left core.
        assert 2*delta<Q(3,20)**2
        Pmax=Q(2); gap=y[0]*(1-Q(3,20))-slope*Q(3,20)
    else:
        L=Q(1,500)
        assert L-4*delta/9>0 and (L-4*delta/9)**2>8*delta
        Pmax=2-dot(x,x)/2+b*L
        gap=d-(b+slope)*L/2
    margin=gap*gap-Pmax*Bq
    assert Pmax>0 and gap>0 and margin>0
    return la,len(dims),len(tab),margin


def all_pair_certificate():
    z=Q(4767,10000);w=b
    H0=2-6*z*z;r=1-2*z;alpha=3*r/H0;R=w*alpha
    la=1/(4+r*alpha);y=(1-R)/2
    M=block((4,3,1,1,1,4),((0,3,Q(1,2)),(0,4,y),(1,4,w),(1,5,z),(2,4,b),(2,5,b),(3,5,b)))
    H=[[5234927,375239,5489,0,80541,4941230],
       [375239,51985,4297,0,0,320888],
       [5489,4297,1431,232,0,0],
       [0,0,232,70,232,0],
       [80541,0,0,232,3386,83687],
       [4941230,320888,0,0,83687,4708225]]
    assert all(c>=0 for row in H for c in row)
    A=[list(map(Q,row)) for row in H]; minors=[]; det=Q(1)
    for i in range(6):
        p=A[i][i]
        assert p>0
        det*=p; minors.append(det)
        for j in range(i+1,6):
            for h in range(i+1,6):
                A[j][h]-=A[i][j]*A[i][h]/p
    assert minors==[5234927,131333372974,107413957112240,450089530904224,3704322717326748,63340767084320940]
    val=sum(H[i][j]*(M[i][j]-la) for i in range(6) for j in range(6))
    assert val==Q(-112376612462042476,17232322225704375)
    for d in (1,2,7,100):
        q=la/2;lamd=1/(1/la+Q(d,2))
        assert 2*d*q*q-lamd*(1+d*q)**2==-la
    return val

if __name__ == "__main__":
    print("All-pair certificate (4 by 4): negative pairing",all_pair_certificate())
    lower=(Q(106,100),Q(216,100),Q(58,100),Q(16,1000),Q(58,100),Q(3,100))
    cases=((3,3),(3,4),(3,5),(4,4),(4,5),(5,5))
    for (k,l),bound in zip(cases,lower):
        la,n,nlaws,margin=fixture(k,l)
        assert margin>bound
        print(f"{k} by {l}: capacity={la}; {2**n-1} supports, {nlaws} KKT laws; positive minor deficit={margin}")

