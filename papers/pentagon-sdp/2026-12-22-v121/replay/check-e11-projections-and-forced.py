from runpy import run_path
from sys import argv
q=run_path(argv[1])
g=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
n=11
one=(1<<n)-1
expect={
 0:[{1,3,7,10},{1,3,6,7,10},{1,3,5,6,7,10},{1,3,5,7,10}],
 3:[{1,4,5,6,7}],
 10:[{1,3,5,6,7},{1,3,4,5,6,7}],
}
for i,wanted in expect.items():
    V=[j for j in range(n) if j!=i]
    got=set()
    for k in range(512):
        s=sum((k>>j&1)<<v for j,v in enumerate(V))
        if not s>>1&1:
            s^=one
        if not q['eliminated'](q['basis'](q['cut'](g,s),V)):
            got.add(frozenset(j for j in V if s>>j&1))
    assert got==set(map(frozenset,wanted)),(i,got)
    print('PASS deleted',i,len(got),'oriented masks')

V=list(range(1,11))
ix=V[-1]
n=11
cap=586
P=[
 {1,3,7,10}, {1,3,6,7,10},
 {1,3,5,6,7,10}, {1,3,5,7,10},
]
def template(S, overrides):
    M=[[0]*n for _ in range(n)]
    for i in V:
        M[i][i]=2000
        for j in V:
            if i<j and (g[i]>>j&1) and (i in S)!=(j in S):
                M[i][j]=M[j][i]=cap
    for (i,j),w in overrides.items():
        M[i][j]=M[j][i]=w
    return [[(M[i][j]-M[i][ix]-M[ix][j]+M[ix][ix],0)
             for j in V[:-1]] for i in V[:-1]]
forced={(i,j):540 for i in (1,3,7) for j in (2,8)}
forced[(3,4)]=515
for S in P:
    for edge,weight in forced.items():
        assert q['eliminated'](template(S,{edge:weight})), (S,edge)
# If deletion 0 is non-PD, all six P-N core links exceed .53.
for S in P:
    for i in (1,3,7):
        for j in (2,8,9):
            assert q['eliminated'](template(S,{(i,j):530}))
# If deletion 10 is non-PD, the two links (5,9),(6,9) sum to more than .5.
V=list(range(10)); ix=V[-1]
P10=[{1,3,5,6,7},{1,3,4,5,6,7}]
for S in P10:
    for f5,f6 in ((0,0),(500,0),(0,500)):
        assert q['eliminated'](template(S,{(5,9):f5,(6,9):f6}))
print('PASS: delete0 .54/.53/.515 (64 tests); delete10 F>.5 (6 tests)')
