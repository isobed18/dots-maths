"""Census of maximal triangle-free nonbipartite parents on eleven radial sites."""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
import json
N=11

def iso(G,H):
    def inv(A,i):
        return (A[i].bit_count(), tuple(sorted(A[j].bit_count() for j in range(N) if A[i]>>j&1)),
                tuple(sorted((A[i]&A[j]).bit_count() for j in range(N) if j!=i)))
    g=[inv(G,i) for i in range(N)]
    h=[inv(H,i) for i in range(N)]
    if sorted(g)!=sorted(h): return False
    cand=[tuple(j for j in range(N) if h[j]==g[i]) for i in range(N)]
    order=sorted(range(N),key=lambda i:(len(cand[i]),-g[i][0]))
    pairs=[]
    def rec(k,used):
        if k==N: return True
        i=order[k]
        for j in cand[i]:
            if used>>j&1 or any((G[i]>>x&1)!=(H[j]>>y&1) for x,y in pairs): continue
            pairs.append((i,j))
            if rec(k+1,used|1<<j): return True
            pairs.pop()
        return False
    return rec(0,0)

def parents():
    reps=defaultdict(list)
    raw=Counter()
    for k in (5,):
        C=[1<<((i-1)%k)|1<<((i+1)%k) for i in range(k)]
        allowed=[m for m in range(1<<k) if all(not (m>>i&1 and m&C[i]) for i in range(k))]
        for x in combinations_with_replacement(allowed,N-k):
            G=C.copy()+list(x)
            for j,m in enumerate(x,k):
                for i in range(k):
                    if m>>i&1: G[i]|=1<<j
            es=[(i,j) for i,j in combinations(range(k,N),2) if not G[i]&G[j]]
            def visit(k0):
                if k0==len(es):
                    if not all(G[i]&G[j] or G[i]>>j&1 for i,j in combinations(range(N),2)): return
                    raw[k]+=1
                    key=tuple(sorted(x.bit_count() for x in G))
                    a=tuple(G)
                    if not any(iso(a,b) for b in reps[key]): reps[key].append(a)
                    return
                i,j=es[k0]
                visit(k0+1)
                if G[i]&G[j]: return
                G[i]|=1<<j;G[j]|=1<<i
                visit(k0+1)
                G[i]^=1<<j;G[j]^=1<<i
            visit(0)
    return sorted(g for r in reps.values() for g in r),raw

if __name__=="__main__":
    R,raw=parents()
    for g in R:
        assert all(not(g[i]&g[j]) if g[i]>>j&1 else bool(g[i]&g[j]) for i,j in combinations(range(N),2))
    print("candidates by distinguished cycle", sorted(raw.items()))
    print("nonbipartite parents",len(R),"edges",sorted(Counter(sum(v.bit_count() for v in g)//2 for g in R).items()))
    print(json.dumps(R))
