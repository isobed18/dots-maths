from runpy import run_path
from sys import argv
from fractions import Fraction as F
q=run_path(argv[1])
g=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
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
a,c,d=F(293,500),F(27,50),F(103,200)
p=[0,F(3,2)]; r=[0,1]; u=[0,F(1,2)]; h=[(1-a/2)/2,F(1,2)]
def box(x,l,H):
    x[:]=[max(x[0],l),min(x[1],H)]
    assert x[0]<=x[1]
for _ in range(7):
    box(r,1-a*p[1],1-c*p[0])
    box(p,F(3,2)-a*(3*r[1]+h[1])/2,F(3,2)-(3*c*r[0]+d*h[0])/2)
    box(u,F(1,2)-a*(r[1]+h[1])/2,F(1,2)-(c*r[0]+d*h[0])/2)
    box(h,(1-a*u[1])/2,(1-d*u[0])/2)
assert 2*(1-a*p[1])>F(690,1000)
assert 2*(1-a*(r[1]+h[1]))>F(890,1000)
for S in P:
    for f5,f6 in ((cap,690-cap),(690-cap,cap),(cap,cap)):
        for g5,g6 in ((cap,890-cap),(890-cap,cap),(cap,cap)):
            assert q['eliminated'](template(S,{(5,9):f5,(6,9):f6,(5,10):g5,(6,10):g6})),(S,f5,f6,g5,g6)
print('PASS: E11 deletion-0 strict if any law omits {0,9,10}; 28 + 36 endpoints')

# If deletion 0 is non-PD, all six P-N core links exceed .53.
for S in P:
    for i in (1,7):
        for j in (2,8,9):
            assert q['eliminated'](template(S,{(i,j):530}))
# If deletion 10 is non-PD, the two links (5,9),(6,9) sum to more than .5.
V=list(range(10)); ix=V[-1]
P10=[{1,3,5,6,7},{1,3,4,5,6,7}]
for S in P10:
    for f5,f6 in ((0,0),(500,0),(0,500)):
        assert q['eliminated'](template(S,{(5,9):f5,(6,9):f6}))
# For a law omitting 0,3,10, the 3-row test gives
# T=u2+u8+u9 >= 1/a - 1/2; the contact system would give T below.
c=F(53,100)
D=2-a/4
beta=c*(1+1/D)
RHS=(1+F(3,4)/D-beta)/(1-beta*a)
assert 1-beta*a>0 and RHS<F(23,20)<1/a-F(1,2)
print('PASS: E11 no law omitting {0,3,10} when deletions 0 and 10 both fail')
