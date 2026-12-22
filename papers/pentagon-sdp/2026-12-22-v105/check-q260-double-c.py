#!/usr/bin/env python3
"""Exact E10 double-C wall test; Python standard library only."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm

A, B, C, D, F = (0,9), (1,5,6), (2,8), (3,10), (4,7)
groups = A,B,C,D,F
I = tuple(range(11))
E = tuple(sorted((min(i,j),max(i,j))
    for g in range(5) for i in groups[g] for j in groups[(g+1)%5]))
assert len(set(E)) == len(E) == 24
a = Q(293,500)
L = 2/(1+a)
s0 = Q(83,50)
k0 = (s0-2*a)/2
T0 = 4+4*a*a
T1 = (4*(2-L)+4*a*a)/(1-a*(L-1))
T2 = 4+4*a*a*(1-k0*L)/(1-k0)
T = max(T1,T2)
assert 0 < 2*a < s0 < 4*a < 4 and 1 < L < 2
assert 4*(a+a**3-1) < 0 and 0 < T1 < T0 and 0 < T2 < T0
S = tuple(i for i in I if i!=2)
q = 8
assert sum(q in e for e in E)==5

def cross(m,i,j):
    return ((m>>i)^(m>>j))&1

def raw(m):
    M = [[Q(2*(i==j)) for j in I] for i in I]
    for i,j in E:
        if cross(m,i,j):
            M[i][j]=M[j][i]=a
    return M

def pd(M):
    # Restrict to the tangent on S by basis e_i-e_10, i in S excluding 10.
    w=S[-1]
    H = [[M[i][j]-M[i][w]-M[w][j]+M[w][w] for j in S[:-1]]
         for i in S[:-1]]
    d=lcm(*(x.denominator for row in H for x in row))
    H=[[int(x*d) for x in row] for row in H]
    prev=1
    for i,row in enumerate(H):
        p=row[i]
        if p<=0:
            return False
        for j in range(i+1,len(H)):
            for k in range(i+1,len(H)):
                v,rem=divmod(p*H[j][k]-H[j][i]*row[k],prev)
                assert rem==0
                H[j][k]=v
        prev=p
    return True

cuts=[m for m in range(1<<11) if not (m>>2&1) and (m>>8&1)]
assert len(cuts)==512
bad=[m for m in cuts if not pd(raw(m))]
assert bad==[498,777,1793,1801]
assert 1793==777^(1<<3)^(1<<10)
print("raw cuts 512, positive 508, remainder",bad)

def box_vertices(E0, cap):
    # Maximal mass min(cap, a|E0|); every coordinate vector dominated by
    # a convex combination of these, or equal if cap is a lower quota.
    n=len(E0)
    h=min(n,int(cap/a))
    f=cap-h*a
    for K in combinations(E0,h):
        for x in ((e for e in E0 if e not in K) if h<n and f else (None,)):
            yield {e:a if e in K else f if e==x else Q(0) for e in E0}

def test(m,tmax,smax):
    e1=tuple((i,j) for i in A for j in B+F if cross(m,i,j))
    e2=tuple((i,j) for i in D for j in F if cross(m,i,j))
    e3=tuple((8,i) for i in B+D if m>>i&1)
    low=max(Q(0),2-a*(5-len(e3)))
    assert low<=a*len(e3)
    ct=0
    for v in product(box_vertices(e1,tmax),box_vertices(e2,smax),box_vertices(e3,low)):
        M=raw(m)
        for es in v:
            for (i,j),u in es.items():
                M[i][j]=M[j][i]=u
        assert pd(M),(m,v)
        ct+=1
    return ct

result = [test(498,T0,4*a),test(777,T0,4*a),
          test(1801,T0,s0),test(1801,T,4*a)]
assert result==[60,10,240,180]
print("clipped vertices",result,"sum",sum(result))
print("bounds", T0, T1, T2, T)
