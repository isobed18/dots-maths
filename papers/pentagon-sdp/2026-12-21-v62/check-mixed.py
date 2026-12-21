#!/usr/bin/env python3
"""Exact signed B-companion test in the total-zero, A-sum-zero section."""
from fractions import Fraction as Q
from itertools import product
A,B,C,D,F=(0,9,10),(1,5,6),(2,8),(3,),(4,7)
G=(A,B,C,D,F); S=10**6; a=Q(293,500); delta=2-3*a
E={tuple(sorted((i,j))) for X,Y in zip(G,G[1:]+G[:1]) for i in X for j in Y}
V=sorted((i,j) for i,j in E if (i in B and j in C) or (i in C and j in B))
I=[i for i in range(11) if i not in (0,1)]
anc={i:0 if i in A else 1 for i in I}
m=(1-a)/(2-a*a)
N=689000; T=344000; L=2003518; cap=586000
assert (2-a)**2<2 and 2*m>Q(499,1000)
assert (2*a-1)/m<Q(N,S) and a*a<Q(T,S)
assert 4*(2*a-1)/(a*a)<Q(L,S)
vs={v for v in product((0,cap),repeat=6) if sum(v)<=L}
for i in range(6):
    for rest in product((0,cap),repeat=5):
        x=L-sum(rest)
        if 0<x<cap: vs.add(rest[:i]+(x,)+rest[i:])
assert len(vs)==102
def form(k,depth,col,mask,v=None):
    cross=lambda i,j: ((mask>>i)^(mask>>j))&1
    dep=dict(zip(A,depth)); signed=set(B[:k]); z=T if col is not None else 0
    neg={tuple(sorted((i,j))):n for i,j,n in zip(A,B,depth)}
    bcs=dict(zip(V,v or [cap]*6))
    M=[[2*S*(i==j) for j in range(11)] for i in range(11)]
    for i,j in E:
        ai=i if i in dep else j if j in dep else None
        if cross(i,j): w=bcs.get((i,j),cap)
        elif (i,j) in neg: w=-neg[i,j]
        elif ai is not None: w=242000+499*dep[ai]//1000
        elif i in signed or j in signed: w=242000
        else: w=0
        if 3 in (i,j) and not cross(i,j): w=max(w,242000+499*z//1000)
        M[i][j]=M[j][i]=w
    if col is not None and not cross(3,col): M[3][col]=M[col][3]=-T
    return [[M[i][j]-M[i][anc[j]]-M[anc[i]][j]+M[anc[i]][anc[j]] for j in I] for i in I]
def check(H):
    prev=1;best=None
    for k in range(9):
        p=H[k][k]
        if p<=0:return None
        z=Q(p,S*prev);best=z if best is None else min(best,z)
        for i in range(k+1,9):
            for j in range(i,9):
                x,r=divmod(p*H[i][j]-H[i][k]*H[j][k],prev)
                assert not r
                H[i][j]=H[j][i]=x
        prev=p
    return best
good=[];patch=[];bad=[]
for k in range(4):
    for depth in product((0,N),repeat=k):
        for col in (None,*B):
            for mask in range(1024):
                h=check(form(k,depth,col,mask))
                if h is not None:good.append(h);continue
                bad.append((k,depth,col,mask))
                for v in vs:
                    h=check(form(k,depth,col,mask,v))
                    assert h is not None, (bad[-1],v)
                    patch.append(h)
assert len(good)+len(bad)==61440 and len(bad)==19 and len(patch)==1938
assert min(good)==Q(1200780063942521766162,4734149253440910152125)
assert min(patch)==Q(285339034658079160683,254374639979466192250)
print(len(good)+len(bad),'base forms;',len(bad),'patch cases;',len(patch),'strict exact patched forms')
print('minimum pivots',min(good),min(patch))
