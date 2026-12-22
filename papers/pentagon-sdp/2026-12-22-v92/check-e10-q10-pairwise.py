"""Exact pairwise E10 q10 B-order pressure screen for a B1–A0 mark."""
from fractions import Fraction as Q
from collections import Counter
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from hashlib import sha256
pin=Path(__file__).with_name('check-e10-order-q42.py')
assert sha256(pin.read_bytes()).hexdigest()=='20a90f3d8dd11db68c396403d7e2a6fc4afd74b799f5342ebc3499e7c0f2430c'
z=run_path(str(pin))
A,B,C,D,F=(z[k]for k in 'ABCDF');FULL=z['full'];G=z['G'];I=z['I']
bs,mat,pd,cut,solve,orbit=(z[k] for k in ('bs','mat','pd','cut','solve','orbit'))
a=Q(293,500);d=4*a-2
def dot(a,b):return sum(u*v for u,v in zip(a,b))
def tangent(L,m):return tuple(Q((m>>i&1)-(m>>L[-1]&1)) for i in L[:-1])
def plus(u,v,t=1):return tuple(x+t*y for x,y in zip(u,v))
def prog(H,norm,constraints):
    n=len(norm);W=[list(row)+[norm[i]]for i,row in enumerate(H)]+[list(norm)+[0]]
    x0=solve(W,[0]*n+[1]);assert x0 is not None
    x0=x0[:n];cost=sum(x*dot(r,x0)for x,r in zip(x0,H))
    P={}
    for P0 in constraints:
        for w in P0:
            if w not in P:
                x=solve(W,[*w,0]);assert x is not None
                P[w]=x[:n]
    vals=[]
    for c in constraints:
        v=None
        for h in range(len(c)+1):
            for S in combinations(c,h):
                Z=[[dot(i,P[j])for j in S]for i in S]; rhs=[-dot(i,x0)for i in S]
                theta=solve(Z,rhs)
                if theta is None:continue
                x=x0
                for j,t in zip(S,theta):x=plus(x,P[j],t)
                if any(dot(j,x)<0 for j in c):continue
                e=cost+dot(theta,rhs)
                assert e==sum(t*dot(r,x)for t,r in zip(x,H))
                v=e if v is None else min(v,e)
        vals.append(v)
    return vals

def check():
    q=10; mark=0
    C=Counter(); good_min=None
    prior={orbit(i)for i in (34,98,106,146,178,242,404,773)}
    masks=[m for m in range(FULL+1)if 2<=m.bit_count()<=5 and orbit(m)not in prior and
           all((G[i]&~m).bit_count()>=4 for i in bs(m))]
    assert len(masks)==52
    assert {orbit(m)for m in masks if m&B}=={orbit(10),orbit(42)}
    _,_,_,oriented,_,fail=z['orient']()
    forms=oriented+[m for o in fail for m in (o,o^FULL)]
    remains=[]
    for m,x in product(forms,masks):
        if x.bit_count()==2 and x&(2|1<<mark):continue
        if (x&~q)&~m or (q&~x)&m or (q&x)&m:continue
        C['compatible']+=1
        free=FULL^(q&x); L=bs(free);M=mat(m,x,q);H=cut(M,L)
        if pd(H):
            C['PD before pressure']+=1;continue
        if not m&(A|z['C']):
            C['componentwise']+=1;continue
        P,N=bs(free&m),bs(free&~m)
        assert P and N
        if not pd(cut(M,P,N)): 
            M=mat(m);H=cut(M,L);assert pd(cut(M,P,N))
            C['floor fallback']+=1
        w=tangent(L,B)
        rows=[(w,plus(tuple(a*t for t in tangent(L,A|z['C'])),tangent(L,1<<j),-d))
              for j in bs(A|z['C'])]
        out=prog(H,tangent(L,m),rows)
        good=True
        for v in out:
            if v is None:C['infeasible']+=1;continue
            if v<=0: good=False;continue
            C['positive donor']+=1
            good_min=v if good_min is None else min(v,good_min)
        if good:
            C['pressure excluded']+=1;continue
        assert not x&B
        remains.append((m,x))
    assert (C['compatible'],C['PD before pressure'],C['componentwise'])==(133,93,10)
    assert len(remains)==30 and {m for m,x in remains}=={436,468,500}
    assert {x for m,x in remains}=={20,132,144,148,260,272,276,384,388,400}
    print('Only previously uncovered B-omission orbits: q10 and q42.')
    print('q10 pairwise B order:',C,'remaining x fills all three B',len(remains),'min positive donor energy',good_min)
if __name__=='__main__':check()
