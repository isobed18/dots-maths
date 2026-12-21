#!/usr/bin/env python3
"""Solvers not required: exact outward tests for three E10 tangent budgets."""
from itertools import combinations, permutations, product
from collections import Counter
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
I=tuple(range(11)); ALL=(1<<11)-1
A,B,C,D,F=(0,9),(1,5,6),(2,8),(3,10),(4,7)
banks=(A,B,C,D,F)
E=[(i,j)for i in I for j in range(i+1,11)if G[i]>>j&1]
EB={ij for ij in E if set(ij)&set(B)}
assert len(E)==24 and len(EB)==12
assert all(not (G[i]&G[j]) for i,j in E)
assert all((G[i]&G[j]) for i,j in combinations(I,2) if (i,j) not in E)
bc={(min(i,j),max(i,j)) for i in B for j in C}
reflection=dict(zip([*A,*B,*C,*D,*F],[*C,*B,*A,*F,*D]))
P=[]
for P0 in product(*[tuple(permutations(H))for H in banks]):
    p={i:j for X,Y in zip(banks,P0)for i,j in zip(X,Y)}
    P.extend((p,{i:reflection[p[i]]for i in I}))
assert len(P)==192 and len({tuple(p[i]for i in I)for p in P})==192
assert all({tuple(sorted((p[i],p[j]))) for i,j in E}==set(E) for p in P)
def canonical(s):
    vals=[sum(1<<p[i]for i in I if s>>i&1) for p in P]
    return min(min(t,ALL^t) for t in vals)
def crosses(s,i,j):
    return (s>>i^s>>j)&1
def matrix(s,base,book=None,incident=586):
    M=[[2000*(i==j)for j in I]for i in I]
    for i,j in E:
        if not crosses(s,i,j):continue
        w=base if (i,j) not in EB else incident if book is None else book.get((i,j),0)
        M[i][j]=M[j][i]=w
    return [[M[i][j]-M[i][10]-M[10][j]+M[10][10]for j in range(10)] for i in range(10)]
def pivot(M):
    prev=1
    for k in range(10):
        d=M[k][k]
        if d<=0:return k
        for i in range(k+1,10):
            for j in range(i,10):
                v,r=divmod(d*M[i][j]-M[i][k]*M[j][k],prev)
                assert r==0
                M[i][j]=M[j][i]=v
        prev=d
    return None
def adverse(base,incident):
    return [s for s in range(1024) if pivot(matrix(s,base,None,incident)) is not None]
ad=adverse(586,586)
assert len(ad)==69
S=sorted({canonical(s)for s in ad})
assert S==[98,106,122,178,182,186,242,246,250,254,404,406,773,775]
assert adverse(586,466)==[242,917]
assert adverse(511,511)==[773]
assert not adverse(586,0)
count=0;bad=Counter();partial=476
for s in S:
    X=sorted(ij for ij in EB if crosses(s,*ij))
    for FF in combinations(X,min(3,len(X))):
        for zz in sorted(set(X)-set(FF)) or [None]:
            W={e:586 for e in FF}
            if zz:W[zz]=partial
            count+=1
            p=pivot(matrix(s,586,W))
            if p is None:continue
            assert p==9 and s in (404,406) and zz is not None
            assert set(W)<=bc and (s&~98)==404
            used={j for edge in W for j in edge if j in B}
            square={tuple(sorted((x,y)))for x in used for y in C}
            assert len(used)==2 and set(W)==square
            bad[s]+=1
assert count==13988 and bad=={404:12,406:4}
unsat=0
for s in S:
    X=sorted(ij for ij in EB if crosses(s,*ij))
    for k in range(min(3,len(X))+1):
        for ff in combinations(X,k):
            assert pivot(matrix(s,586,{e:586 for e in ff})) is None
            unsat+=1
assert unsat==2481
print(unsat,'unfractional budget vertices strictly positive.')
print('Uniform caps: 586/466 adverse [242,917], 511/511 adverse [773].')
print('Total budget:',len(ad),'initial masks,',len(S),'representatives;',count,'maximal templates,',dict(bad),'exceptional templates.')
