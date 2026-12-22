"""E26 exact support incompatibility and positive-rectangle obstruction."""
from itertools import combinations
import importlib
z=importlib.import_module("eleven-cut-screen")
A=(0,2,9,10);B=(1,6,7);L=(3,4,5,8);I=list(range(11))
g=(466,1541,458,532,1033,1792,1541,1541,37,234,242)
assert all((g[i]>>j)&1 for i in A for j in B)
assert all(g[i].bit_count()==4 for i in B)
assert all(g[i].bit_count()==3 for i in L)
As=[sum(1<<i for i in t) for n in (2,3,4) for t in combinations(A,n)]
Bs=[sum(1<<i for i in t) for n in (2,3) for t in combinations(B,n)]
Z=As+Bs
assert len(As)==11 and len(Bs)==4
bad=[]
for s in range(1024):
    H=z.cut(g,s)
    if not z.eliminated(z.basis(H,I)):bad.append((s,H))
cnt=0
for j,P in enumerate(Z):
    for k,Q in enumerate(Z[j:],j):
        O=P&Q;u=P&~Q;v=Q&~P
        eligible=any(
            ((s&u==u and s&v==0) or (s&u==0 and s&v==v))
            and not z.eliminated(z.basis(H,[i for i in I if not(O>>i&1)]))
            for s,H in bad
        )
        assert eligible==(j<11<=k),(P,Q,eligible)
        cnt+=eligible
assert cnt==44 and len(bad)==23
print("PASS E26: all 15 omission sets, 44 opposite-only coexisting pairs, no same-side pair")
