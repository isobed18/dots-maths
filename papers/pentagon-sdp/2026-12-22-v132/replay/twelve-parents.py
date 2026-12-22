"""Exact C5-marked census of maximal triangle-free nonbipartite 12-site parents."""
from collections import Counter,defaultdict
from hashlib import sha256
from itertools import combinations,combinations_with_replacement
import json

N=12
GIDS=tuple(range(N))
ALL_PAIRS=tuple(combinations(GIDS,2))
OUT_PAIRS=tuple(combinations(range(5,N),2))
CYCLE=[(1<<((i+1)%5))|(1<<((i-1)%5)) for i in range(5)]
ALLOWED=[m for m in range(32) if not any(m>>i&1 and m&CYCLE[i] for i in range(5))]
assert len(ALLOWED)==11

def vertex_signatures(G):
    return tuple((g.bit_count(),
        tuple(sorted(G[j].bit_count() for j in GIDS if g>>j&1)),
        tuple(sorted((g&G[j]).bit_count() for j in GIDS if j!=i)))
        for i,g in enumerate(G))

def isomorphic(G,H,g,h):
    possible=tuple(tuple(j for j in GIDS if entry==h[j]) for entry in g)
    order=sorted(GIDS,key=lambda i:(len(possible[i]),-g[i][0]))
    dst=[0]*N
    def test(k,used):
        if k==N:return True
        i=order[k]
        for j in possible[i]:
            if used>>j&1:continue
            if any((G[i]>>order[l]&1)!=(H[j]>>dst[l]&1) for l in range(k)):continue
            dst[k]=j
            if test(k+1,used|1<<j):return True
        return False
    return test(0,0)

def parents():
    classes=defaultdict(list)
    profiles=marked=0
    for x in combinations_with_replacement(ALLOWED,N-5):
        profiles+=1
        G=CYCLE+list(x)
        for j,m in enumerate(x,5):
            for i in range(5):
                if m>>i&1:G[i]|=1<<j
        edges=[(i,j) for i,j in OUT_PAIRS if not G[i]&G[j]]
        P=G[:]
        for i,j in edges:P[i]|=1<<j; P[j]|=1<<i
        def completable(i):
            return all(P[i]>>j&1 or P[i]&P[j] for j in GIDS if i!=j)
        if not all(map(completable,GIDS)):continue
        def visit(d):
            nonlocal marked
            if d==len(edges):
                assert P==G
                assert all(bool(G[i]&G[j])!=bool(G[i]>>j&1) for i,j in ALL_PAIRS)
                marked+=1
                f=vertex_signatures(G)
                bucket=classes[tuple(sorted(f))]
                if not any(isomorphic(G,H,f,h) for H,h in bucket):
                    bucket.append((tuple(G),f))
                return
            i,j=edges[d]; u=1<<i; v=1<<j
            # P is the union of accepted edges and undecided candidates.
            # Excluding the decision changes only the two endpoint rows of P.
            P[i]^=v;P[j]^=u
            if completable(i) and completable(j):visit(d+1)
            P[i]^=v;P[j]^=u
            if not G[i]&G[j]:
                G[i]|=v;G[j]|=u
                visit(d+1)
                G[i]^=v;G[j]^=u
        visit(0)
    R=sorted(g for bucket in classes.values() for g,_ in bucket)
    assert all(not (g[i]>>i&1) and not g[i]>>N for g in R for i in GIDS)
    assert all((g[i]>>j&1)==(g[j]>>i&1) for g in R for i,j in ALL_PAIRS)
    assert profiles==19448 and marked==20191 and len(R)==141
    hist=Counter(sum(x.bit_count() for x in g)//2 for g in R)
    assert hist=={19:4,20:1,21:3,22:3,23:24,24:25,25:33,26:13,27:13,28:10,29:7,30:1,31:4}
    out=json.dumps(R,separators=(",",":")).encode()
    assert sha256(out).hexdigest()=="8120c098e4b6e2ce8e0c8603cc4ab183766f27cf69d13f18073bca5353d34e50"
    return R

if __name__=="__main__":
    R=parents()
    print("PASS: 19448 profiles, 20191 completions, 141 nonbipartite parents")
    print(json.dumps(R,separators=(",",":")))
