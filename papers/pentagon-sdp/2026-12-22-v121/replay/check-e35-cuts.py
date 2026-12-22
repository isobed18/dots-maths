#!/usr/bin/env python3
"""Exact cut and signed-budget tangent tests for the eleven-site E35 parent."""
from importlib import import_module
z = import_module("eleven-cut-screen")
G = (498,1541,234,276,1545,1541,1541,1541,1545,498,498)
A = {0,9,10}; B = {1,5,6,7}; E = {4,8}
I = list(range(11)); R = A | {2}
J = [0]*11
for X,Y in ((A,B),(B,{2}),({2},{3}),({3},E),(E,A)):
    for i in X:
        for j in Y:
            J[i] |= 1<<j
            J[j] |= 1<<i
assert tuple(J) == G

def hyper(M,h):
    u = 0
    v = next(i for i in I if h[i] != h[u])
    D = h[u]-h[v]
    W = [((i,D),(u,-(h[i]-h[v])),(v,-(h[u]-h[i])))
         for i in I if i not in (u,v)]
    # The omitted degree of freedom is constrained by both sum(x)=0 and h*x=0.
    def ip(x,y):
        r = (0,0)
        for i,a in x:
            for j,b in y:
                r = z.add(r,z.mul(M[i][j],(a*b,0)))
        return r
    return z.eliminated([[ip(x,y) for y in W] for x in W])

records = [
    (2,4,17,20,[int(i in A)-int(i==3) for i in I]),
    (4,1,5,4,[int(i in R) for i in I]),
]
counts = [0,0]; bad = 0
for s in range(1024):
    H = z.cut(G,s)
    if not z.eliminated(z.basis(H,I)):
        bad += 1
        assert sum(s>>i&1 for i in R) in (0,1,3,4)
    for k,(i,j,num,den,h) in enumerate(records):
        M = [[(2*den,0) if u==v else ((2*den,-den) if (H[u]>>v)&1 else (0,0))
              for v in I] for u in I]
        assert hyper(M,h)
        if ((s>>i)&1) == ((s>>j)&1):
            M[i][j] = M[j][i] = (-num,0)
            assert hyper(M,h)
            counts[k] += 1
assert bad == 132 and counts == [512,512]
print("E35 CUT/SIGNED CAP PASS",bad,counts)
