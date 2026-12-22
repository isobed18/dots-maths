#!/usr/bin/env python3
"""Twelve-site pentagon A4-B4-P-J2-Q: exact partial support results."""
from fractions import Fraction as F
from itertools import combinations, product
from collections import Counter

A,B,P,J,Q,I=tuple(range(4)),tuple(range(4,8)),(8,),(9,10),(11,),tuple(range(12))
G=A,B,P,J,Q
E=tuple((i,j)for X,Y in zip(G,G[1:]+G[:1])for i in X for j in Y)
N={i:set() for i in I}
for i,j in E: N[i].add(j);N[j].add(i)
full=(1<<12)-1
def bits(m): return tuple(i for i in I if m>>i&1)
def mark(g): return sum(1<<i for i in g)
def xedge(m,i,j): return ((m>>i)^(m>>j))&1
def matrix(m,scale=500,floors=()):
    z=[[2*scale*(i==j)for j in I]for i in I]
    for i,j in E:z[i][j]=z[j][i]=293*(scale//500) if xedge(m,i,j) else 121*(scale//500) if (i,j) in floors else 0
    return z
def basis(g):return [(i,g[-1])for i in g[:-1]]
def form(m,b):
    def e(i,j):return m[i][j] if i is not None and j is not None else 0
    return [[e(i,j)-e(i,q)-e(p,j)+e(p,q)for j,q in b]for i,p in b]
def tangent(m,*Gs):return form(m,[p for g in Gs for p in basis(g)])
def pd(m):
    v=1
    for i in range(len(m)):
        p=m[i][i]
        if p<=0:return False
        for j in range(i+1,len(m)):
            for k in range(j,len(m)):
                t,r=divmod(p*m[j][k]-m[j][i]*m[i][k],v)
                assert not r
                m[j][k]=m[k][j]=t
        v=p
    return True
def solve(rows,rhs):
    z=[[F(a)for a in row]+[F(b)]for row,b in zip(rows,rhs)]
    for j in range(len(z)):
        k=next(i for i in range(j,len(z))if z[i][j])
        z[j],z[k]=z[k],z[j]
        p=z[j][j];z[j]=[u/p for u in z[j]]
        for k in range(len(z)):
            if k!=j and z[k][j]:
                p=z[k][j];z[k]=[a-p*b for a,b in zip(z[k],z[j])]
    return [r[-1]for r in z]
def canonical(m,groups):
    return all(tuple(m>>i&1 for i in g)==tuple(sorted(m>>i&1 for i in g))for g in groups)
def floors(O):
    return {(i,j)for i,j in E if any(s in O and t not in O and len(N[s]-O)==4 for s,t in ((i,j),(j,i)))}

a=F(293,500)
assert 3+(1-a)**2/(2-a*a)>3
stag=[tuple((*A,*P)),tuple((*B,*Q))]
aggs=(A,B,*stag); sign=(1,-1,1,-1)
L=[int(i in A)for i in I[:-1]]
orient=[]
for m in range(2048):
    M=matrix(m)
    for g in (A,B):assert pd(form(M,basis(g)+[(i,None)for i in I if i not in g]))
    H=tangent(M,I)
    if pd([r[:]for r in H]):continue
    for g in aggs:assert pd(tangent(M,g,tuple(i for i in I if i not in g)))
    vv=solve([r+[-L[k]]for k,r in enumerate(H)]+[L+[0]],[0]*11+[1])
    assert vv[-1]<=0
    v=vv[:-1];v.append(-sum(v))
    assert all(s*sum(v[i]for i in g)>0 for s,g in zip(sign,aggs))
    force=[i for i in I if pd(tangent(M,tuple(j for j in I if j!=i)))]
    assert all(v[i]!=0 for i in force)
    cand=[]
    for s in (m,m^full):
        if any(bool(s>>i&1)!=(v[i]>0)for i in force):continue
        if all(mark(g)&(s if k>0 else s^full)for k,g in zip(sign,aggs)):cand.append(s)
    assert len(cand)==1
    orient.extend(cand)
assert len(orient)==len(set(orient))==432
def legal(O):return 2<=len(O)<=5 and all(len(N[i]-O)>=4 for i in O)
orbit=[mark(O)for k in product(*(range(len(g)+1)for g in G))if legal(O:=set(i for t,g in zip(k,G)for i in g[:t]))]
assert len(orbit)==24
def terminal(q):
    qs=set(bits(q)); B0=[tuple(i for i in g if (i in qs)==b)for g in G for b in (False,True)]
    count=0
    for m in orient:
        if m&q or not canonical(m,B0):continue
        groups=[tuple(i for i in g if bool(m>>i&1)==b)for g in B0 for b in (False,True)]
        avail=[range(len(g)+1) if g and ((g[0] not in qs)==bool(m>>g[0]&1)) else range(1)for g in groups]
        for numbers in product(*avail):
            xs={i for g,k in zip(groups,numbers)for i in g[:k]}
            if not legal(xs):continue
            z=mark(qs&xs)
            if not all(mark(g)&~z&(m if s>0 else m^full)for g,s in zip(aggs,sign)):continue
            if not pd(tangent(matrix(m,floors=floors(qs)|floors(xs)),bits(full^z))):count+=1
    return count
closed=(7,15,259,263,271,2307)
assert all(q in orbit for q in closed)
assert all(terminal(q)==0 for q in closed)
print("432 oriented cuts; earlier companion free A-max cases",closed)

# Order-free simultaneous A0 and B0 omissions.
s=2-1/a;k=F(1,2)-s;t=F(113,500); cap=F(191,100)
assert max(4*s+8*t*s+4*a*s*s,a+4*(s-t)/k)<cap
o={0,4}; fl=floors(o)
bank=tuple((i,j)for i,j in E if not set((i,j))&(o|set(J)))
assert len(bank)==15
ng=nc=nv=0
for m in range(2048):
    if not canonical(m,((0,),A[1:],(4,),B[1:],P,J,Q)):continue
    M=matrix(m,1000,fl);ng+=1
    if pd(tangent(M,I)):continue
    es=[e for e in bank if xedge(m,*e)]
    assert len(es)>=4
    nc+=1
    for ff in combinations(es,3):
        for h in es:
            if h in ff:continue
            for i,j in es:M[i][j]=M[j][i]=586 if (i,j) in ff else 152 if (i,j)==h else 0
            assert pd(tangent(M,I))
            nv+=1
assert (ng,nc,nv)==(384,126,174288)
print("A0,B0 omissions",(ng,nc,nv))

# q271: B4 isolated and J2--Q star give a positive raw core.
# The A4 exterior principal Schur is copositive Z (its inverse overlaps are nonnegative),
# hence PSD. A single P extension is SPN by principal deletion.
assert 2-a*a>0
print("q271: positive star pivot; A4 exterior principal deletion covered analytically")
