#!/usr/bin/env python3
from fractions import Fraction as Q
from itertools import product
S=10**6; E=[]
G=(242,1797,106,404,1545,1797,1797,1545,106,242,242)
for i in range(1,11):
    E.extend((i,j) for j in range(i+1,11) if G[i]>>j&1)
B={1,5,6}; C={2,8}
V=[(i,j) for i,j in E if (i in B and j in C) or (i in C and j in B)]
assert len(V)==6
J=range(1,10)
a=Q(293,500); assert Q(4)*(2*a-1)/a**2<Q(1001759,500000)
def chk(s,X=None):
    if X is None: X={}
    M=[[2*S*(i==j) for j in range(11)] for i in range(11)]
    for i,j in E:
        w=X.get((i,j),586000) if (s>>i^s>>j)&1 else (242000 if 3 in (i,j) else 0)
        M[i][j]=M[j][i]=w
    H=[[M[i][j]-M[i][10]-M[10][j]+M[10][10] for j in J] for i in J]
    prev=1;best=None
    for k in range(9):
        d=H[k][k]
        if d<=0:return None
        pivot=Q(d,S*prev);best=pivot if best is None else min(best,pivot)
        for i in range(k+1,9):
            for j in range(i,9):
                t,r=divmod(d*H[i][j]-H[i][k]*H[k][j],prev)
                assert r==0
                H[i][j]=H[j][i]=t
        prev=d
    return best
bad=[s for s in range(0,1024,2) if chk(s) is None]
assert bad==[98,106,114,122,226,234,242,246,250,498]
mixed=[s for s in bad if s&520]
assert mixed==[106,122,234,250]
bound=2003518;cap=586000
vertices={v for v in product((0,cap),repeat=6) if sum(v)<=bound}
for i in range(6):
    for rest in product((0,cap),repeat=5):
        x=bound-sum(rest)
        if 0<x<cap: vertices.add(rest[:i]+(x,)+rest[i:])
assert len(vertices)==102
for s in mixed:
    assert all((s>>i^s>>j)&1 for i,j in V)
    actual=[chk(s,dict(zip(V,v))) for v in sorted(vertices)]
    assert all(p is not None and p>0 for p in actual)
    print('mask', s, 'vertices', len(actual), 'min', min(actual))
