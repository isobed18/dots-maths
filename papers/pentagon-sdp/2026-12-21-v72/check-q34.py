#!/usr/bin/env python3
"""Exact convex vertex tests for E10 two B omissions (q34)."""
from fractions import Fraction as Q
from itertools import product
a=Q(293,500)
alpha_hi=a
B=(0,1,6,7)                         # A,C endpoint classes in A,F,D,C order
E=tuple((i,j) for t in (0,2,4) for i,j in product(range(t,t+2),range(t+2,t+4)))
idx={e:i for i,e in enumerate(E)}
u=tuple(tuple(a if m>>i&1 else 0 for i in range(4))for m in range(16))
v=(u[15],)+tuple(tuple(2-3*a if i==j else a for i in range(4))for j in range(4))
dv=tuple(tuple(x-y for x,y in zip(s,t))for i,s in enumerate(v)for t in v[:i])
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def mv(M,x):return tuple(dot(r,x)for r in M)
def P0inverse(W):
    M=[[Q(2*(i==j))for j in range(8)]+[Q(i==j)for j in B]for i in range(8)]
    for i,j in E:
        if W>>idx[i,j]&1:M[i][j]=M[j][i]=a
    z=Q(1)
    for i in range(8):
        d=M[i][i];assert d>0;z*=d
        M[i]=[t/d for t in M[i]]
        for k in range(8):
            if k!=i:
                c=M[k][i]
                if c:M[k]=[x-c*y for x,y in zip(M[k],M[i])]
    return tuple(tuple(M[i][8:])for i in B)
def permutations():
    for sw in product((0,1),repeat=5):
        yield tuple((7-(i^sw[i//2])) if sw[4] else (i^sw[i//2]) for i in range(8))
def perm_mask(W,p):
    return sum(1<<idx[tuple(sorted((p[i],p[j])))] for i,j in E if W>>idx[i,j]&1)
def six_path(W,L):
    J=[set()for _ in range(10)]
    for i,j in list(e for k,e in enumerate(E) if W>>k&1)+[(i,8) for k,i in enumerate(B) if L>>k&1]+[(i,9)for i in B]:
        J[i].add(j);J[j].add(i)
    groups={}
    for i in range(10):groups.setdefault(tuple(sorted(J[i])),[]).append(i)
    G=list(groups.values())
    n=len(G);assert n==6
    H=[{j for j in range(n) if G[j][0] in J[G[i][0]]}for i in range(n)]
    assert sorted(map(len,H))==[1,1,2,2,2,2]
    t=next(i for i in range(n) if len(H[i])==1);seq=[]
    while t is not None:
        seq.append(t);t=next((j for j in H[t] if j not in seq),None)
    assert [len(G[i])for i in seq]==[1,2,2,2,2,1]
def run():
    seen=set();worst=Q(0);mn=Q(2);vmin=Q(2);count=0;neg=[];allneg=0
    for W in range(4096):
        if W in seen:continue
        orb={perm_mask(W,p)for p in permutations()}
        seen|=orb;count+=1
        R=P0inverse(W)
        dr=tuple(mv(R,d)for d in dv)
        vr=tuple(mv(R,b)for b in v)
        ur=tuple(mv(R,b)for b in u)
        for L,l in enumerate(u):
            s=2-dot(l,ur[L]);assert s>0;mn=min(mn,s)
            for k,d in enumerate(dv):
                x=dot(l,dr[k]);q=dot(d,dr[k])+x*x/s
                worst=max(worst,q)
            for j,w in enumerate(v):
                b=2-dot(w,vr[j]);c=dot(l,vr[j])
                det=s*b-c*c
                if det<=0:
                    assert L==15 and j==0
                    allneg+=len(orb)
                    if W in (255,3855,4080):
                        kind='cut'
                    else:
                        six_path(W,L);kind='physical-path'
                    neg.append((W,L,j,len(orb),kind))
                else:
                    vmin=min(vmin,det/s)
    assert len(seen)==4096
    assert allneg==7 and [(w,k)for w,_,_,_,k in neg if k=='cut']==[(255,'cut'),(3855,'cut')]
    assert sum(n for _,_,_,n,k in neg if k=='physical-path')==4
    assert worst<Q(8,9)
    print("core orbits:",count,"; exclusions/equalities:",neg)
    print("min appended pivot:",mn,"; min positive final pivot:",vmin)
    print("max contrast:",worst,"< 8/9")
if __name__=='__main__':run()
