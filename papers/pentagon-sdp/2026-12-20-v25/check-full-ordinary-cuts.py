#!/usr/bin/env python3
"""Exact grouped cap forms for the pentagon tangent sign-wall graph."""
from itertools import product
from collections import Counter
from math import lcm

# Class order p, B, C, d, e. Each cap cut form is a lower bound on its orthant.
m=11
sizes=(1,m,3,1,1)
N,D=293,500
assert (2*D-N)**2 < 2*D**2 and 0<N<D
profiles=tuple(product(*(range(k+1) for k in sizes)))
def comp(v):
    return tuple(a-b for a,b in zip(sizes,v))
def pd(v,deleted=None):
    groups=[]
    for i,(a,b) in enumerate(zip(sizes,v)):
        for sign,n in ((0,a-b),(1,b)):
            if deleted==(i,sign): n-=1
            if n: groups.append((i,sign,n))
    s=D*lcm(*(n for i,sg,n in groups))
    def entry(i,j):
        (c,b,n),(d,e,m)=groups[i],groups[j]
        if i==j: return 2*(s//n)
        return (s//D)*N if b!=e and (c-d)%5 in (1,4) else 0
    last=len(groups)-1
    A=[[entry(i,j)-entry(i,last)-entry(last,j)+entry(last,last)
        for j in range(last)] for i in range(last)]
    prev=1
    for i in range(last):
        t=A[i][i]
        if t<=0:return False
        for j in range(i+1,last):
            for k in range(j,last):
                q,r=divmod(t*A[j][k]-A[j][i]*A[i][k],prev)
                assert r==0
                A[j][k]=A[k][j]=q
        prev=t
    return True
bad={v for v in profiles if not pd(v)}
adj={v:set() for v in bad}
for v in bad:
    for i,(k,b) in enumerate(zip(sizes,v)):
        if b==k:continue
        w=tuple(c+(j==i) for j,c in enumerate(v))
        if w in bad and not pd(v,(i,0)):
            assert not pd(w,(i,1))
            adj[v].add(w);adj[w].add(v)
unseen=set(bad); components=[]
while unseen:
    todo=[min(unseen)];vis=set()
    while todo:
        v=todo.pop()
        if v in vis:continue
        vis.add(v)
        todo.extend(adj[v]-vis)
    unseen-=vis
    components.append(vis)
edges=sum(map(len,adj.values()))//2
assert len(profiles)==384 and len(bad)==292 and edges==794
assert sorted(map(len,components))==[146,146]
assert {comp(v) for v in components[0]}==components[1]
print("Exact signed profile graph:",len(profiles),len(bad),edges,sorted(map(len,components)))
balanced={v for v in bad if v[0]==0 and v[2]==2}
minor=Counter(min(v[1],m-v[1]) for v in balanced)
print("Balanced adverse minority B census:",sorted(minor.items()))
print("Balanced B minority ≥ 5:",sorted(v for v in balanced if min(v[1],m-v[1])>=5))

assert min(b for p,b,c,d,e in bad if p+c<=1)==3
assert sorted(v for v in balanced if min(v[1],m-v[1])>=5)==[(0,5,2,0,0),(0,5,2,0,1),(0,6,2,0,0),(0,6,2,0,1)]
