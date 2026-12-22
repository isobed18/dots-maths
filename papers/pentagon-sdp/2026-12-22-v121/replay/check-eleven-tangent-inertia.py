"""Exact antipodal sign-walk screen at rational outer cap 293/500."""
import json
from functools import lru_cache
from itertools import combinations
from collections import Counter
N=11
I=tuple(range(N))
F=(1<<N)-1
SLICES=8
SCALE=500*SLICES
CAPINT=293

def pd(A):
    n=len(A)
    prev=1
    for j in range(n-1):
        p=A[j][j]
        if p<=0:return False
        for i in range(j+1,n):
            for k in range(i,n):
                q,r=divmod(p*A[i][k]-A[i][j]*A[j][k],prev)
                assert not r
                A[i][k]=A[k][i]=q
        prev=p
    return A[-1][-1]>0

def tangent(M,j=None):
    inds=[i for i in I if i!=j]
    r=inds.pop()
    return [[M[u][v]-M[u][r]-M[r][v]+M[r][r] for v in inds] for u in inds]

def graph_data(g):
    E=tuple((i,j) for i,j in combinations(I,2) if g[i]>>j&1)
    def cut(s):
        v=[(s>>i&1)^(s>>j&1) for i,j in E]
        M=[[2*SCALE*(i==j) for j in I] for i in I]
        for (i,j),w in zip(E,v):
            M[i][j]=M[j][i]=CAPINT*SLICES*w
        return v,M
    bad={}
    for s in range(1<<(N-1)):
        v,M=cut(s)
        if not pd(tangent(M)):
            bad[s]=bad[s^F]=v,M
    adj={s:tuple(i for i in I
                 if s^(1<<i) in bad and not pd(tangent(M,i)))
         for s,(v,M) in bad.items()}
    return E,bad,adj

def winding(adj):
    unseen=set(adj)
    while unseen:
        s=unseen.pop()
        T={s}; Q=[s]
        while Q:
            v=Q.pop()
            for i in adj[v]:
                u=v^(1<<i)
                if u in unseen:
                    unseen.remove(u);T.add(u);Q.append(u)
        if s^F in T:return True
    return False

def refined_check(E,bad,adj):
    # State is a cut s and a single zero coordinate i. At this crossing, use
    # the cap endpoint matching the signs of all remaining coordinates.
    bounds={}
    for s,(bits,M) in bad.items():
        for i in adj[s]:
            t=s^(1<<i)
            if (t,i) in bounds:
                bounds[s,i]=bounds[t,i]
                continue
            lo=[0]*len(E); hi=[SLICES]*len(E)
            for e,(u,v) in enumerate(E):
                if i in (u,v):continue
                b=bits[e]; original=M[u][v]
                for h in (range(SLICES-1,-1,-1) if b else range(1,SLICES+1)):
                    M[u][v]=M[v][u]=h*CAPINT
                    ok=pd(tangent(M,i))
                    M[u][v]=M[v][u]=original
                    if ok:
                        (lo if b else hi)[e]=h
                        break
            bounds[s,i]=tuple(lo),tuple(hi)
    stats=Counter()
    for s in sorted(adj):
        def walk(t,low,high,level):
            stats[level]+=1
            if t==s^F:return True
            for i in adj[t]:
                if (t^s)>>i&1:continue # never revisit a sign coordinate
                d,e=bounds[t,i]
                L=tuple(max(f,g) for f,g in zip(low,d))
                H=tuple(min(f,g) for f,g in zip(high,e))
                if all(x<y for x,y in zip(L,H)):
                    if walk(t^(1<<i),L,H,level+1):return True
            return False
        assert not walk(s,(0,)*len(E),(SLICES,)*len(E),1),s
    return stats

if __name__=="__main__":
    G=json.loads(open("eleven-parent-census.out").read().splitlines()[-1])
    assert len(G)==56
    hits=[]
    for j,g in enumerate(G,1):
        E,bad,adj=graph_data(g)
        if not winding(adj):continue
        hits.append(j)
        stats=refined_check(E,bad,adj)
        print("refinement",j,len(bad),sum(map(len,adj.values())),sorted(stats.items()))
    assert hits==[10]
    print("PASS: all 56 nonbipartite order-eleven boxes have tangent negative index at most one")
