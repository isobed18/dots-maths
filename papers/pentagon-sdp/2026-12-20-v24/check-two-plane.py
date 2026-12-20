from fractions import Fraction as F
from itertools import combinations
m=12
a=F(29289,50000)
low=[(0,5),(4,5),(4,1),(4,2),(4,3)]
neigh=[(0,1)]*7+[(2,3)]*4+[(1,2,3)]
assert len(neigh)==m and (2-a)**2>2
links=low+[(j,6+i) for i,v in enumerate(neigh) for j in v]
def extend(y):
    x=[-a*sum(y[j] for j in v)/2 for v in neigh]
    h=(sum(x)+sum(y))/m
    z=list(y)+[t-h for t in x]
    assert sum(z)==0
    return z
def bil(u,v):
    return 2*sum(x*y for x,y in zip(u,v))+a*sum(u[i]*v[j]+u[j]*v[i] for i,j in links)
u=extend([3,2,-2,-2,1,-1]); v=extend([2,3,1,1,-1,0])
A=bil(u,u); B=bil(u,v); C=bil(v,v)
D=A*C-B*B
assert A==F(-4904383667,60000000000)
assert B==F(40438227,1000000000)
assert C==F(-58061563,625000000)
assert D==F(446868597297618367,75000000000000000000)
assert A<0 and D>0
print(A,B,C,D)
