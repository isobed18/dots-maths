"""Physical q50 control outside both release 83 regions, exact original capacity."""
from fractions import Fraction as F
S=(0,2,3,6,7,8,9,10)
E=(1,5,4)
G=(498,1541,106,404,1545,1541,1541,1545,1545,498,498)
P=[[F(2)*(i==j) for j in range(8)] for i in range(8)]
edges=[(i,j) for i in range(8) for j in range(i) if G[S[i]]>>S[j]&1]
weights=(0,0,100,0,100,585,400,100,0,500,100,100,230)
for (i,j),w in zip(edges,weights,strict=True):P[i][j]=P[j][i]=F(w,1000)
W=F(sum(weights),1000)
assert W==F(443,200)>F(49,25)
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def inv(A):
    n=len(A)
    V=[r[:]+[F(i==j) for j in range(n)] for i,r in enumerate(A)]
    for i in range(n):
        p=V[i][i]
        assert p>0
        V[i]=[v/p for v in V[i]]
        for j in range(n):
            if j!=i:
                z=V[j][i]
                V[j]=[a-z*b for a,b in zip(V[j],V[i])]
    return [r[n:] for r in V]
R=inv(P)
q=[sum(r) for r in R]
assert all(0<x<=F(1,2) for x in q) and sum(q)>3
cap=F(117,200)
H=[[cap*((G[s]>>e)&1) for s in S] for e in E]
p=[dot(q,b) for b in H]
r=(F(35,1000),F(1,1000),F(2,1000))
assert 2*max(r[:2])>7*min(r[:2])+8*r[2]
assert all(t>=1+d for t,d in zip(p,r))
V=[[(1+d)*x/t for x in b] for t,d,b in zip(p,r,H)]
B=[[x/t for x in b] for t,b in zip(p,H)]
assert [dot(q,u)-1 for u in V]==list(r)
T=[[2*(i==j)-dot(B[i],[dot(row,B[j]) for row in R]) for j in range(3)] for i in range(3)]
inv(T) # strict PD via exact positive Gaussian pivots
# Pressure-one calibrated raw table is SPD and its centered matrix
# annihilates q; hence actual table restored upward has same unique law.
print('W=',W,'r=',r,'Q=',sum(q),'verified')
