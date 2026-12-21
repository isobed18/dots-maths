#!/usr/bin/env python3
"""Exact witness outside conditional negative type in the protected-row region."""
from fractions import Fraction as F

a = F(293,500)
L = F(6,25)
cost = a*a*L/(2*(2-a*L/2))
assert (2*(F(3,20)**2)/2-cost,
        F(11,50)**2/2-cost) == (F(55257,48242000), F(343171,120605000))
# (2−585/1000)^2>2 is the exact physical-alpha check.
assert (F(2)-F(585,1000))**2>2
A,B,C,D,E = (0,9),(1,5,6),(2,8),(3,10),(4,7)
weights = {}
def put(x,y,vals):
    assert len(vals)==len(x)*len(y)
    for (i,j),n in zip(((i,j)for i in x for j in y),vals):
        weights[tuple(sorted((i,j)))]=F(n,1000)
put(A,B,[585,585,530]*2)
put(C,B+D,[585,585,525,151,151]+[585]*5)
put(D,E,[585,20,585,585])
put(A,E,[1,236,1,1])
assert len(weights)==24 and min(weights.values())>0
assert sum(weights[tuple(sorted((i,j)))]for i in A for j in E)<L
assert all(F(3,20)<weights[tuple(sorted((i,j)))] for i in C for j in B+D)
assert sum(weights[tuple(sorted((2,j)))]for j in B+D)==F(1997,1000)<2
assert sum(weights[tuple(sorted((8,j)))]for j in B+D)==F(2925,1000)>2
assert min(weights[tuple(sorted((2,b)))]*weights[tuple(sorted((2,d)))]/2
           for b in B for d in D)-cost==F(35280171,1929680000)>0
v=[F(x,1000)for x in (-351,419,-345,73,-25,419,400,38,-345,-346,63)]
assert sum(v)==0
energy=2*sum(x*x for x in v)+2*sum(w*v[i]*v[j]for (i,j),w in weights.items())
assert energy==-F(15646651,500000000)
print("All 24 links strictly physical; exact tangent energy:", energy)

# The theorem's raw elimination forces A, F and C2 live in every global law.
# Exhaust the remaining optional sites. Normalized KKT systems have Pq_S=1.
from itertools import product
must=set(A+E+(2,))
others=sorted(set(range(11))-must)
def coeff(i,j):
    return F(2) if i==j else weights.get(tuple(sorted((i,j))),F(0))
def solve(support):
    K=[[coeff(i,j) for j in support]+[F(1)] for i in support]
    n=len(support)
    for i in range(n):
        p=next(j for j in range(i,n) if K[j][i])
        K[i],K[p]=K[p],K[i]
        x=K[i][i]
        K[i]=[t/x for t in K[i]]
        for j in range(n):
            if j!=i:
                d=K[j][i]
                K[j]=[u-d*v for u,v in zip(K[j],K[i])]
    return [row[-1] for row in K]
candidates=[]
for bits in product((0,1),repeat=len(others)):
    S=sorted(must|{i for i,b in zip(others,bits)if b})
    law=solve(S)
    if min(law)<=0:
        continue
    E0=tuple(i for i in range(11) if i not in S)
    r=tuple(sum(coeff(i,j)*b for j,b in zip(S,law))-1 for i in E0)
    if r and min(r)<0:
        continue
    candidates.append((1/sum(law),E0,r))
candidates.sort()
assert len(candidates)==3
lam, omitted, residual=candidates[0]
assert lam==F(9710922658319998930449,28898722123032885932800)
assert omitted==(1,5)
assert residual==(F(68698748704798190855,1078991406479999881161),)*2
assert candidates[1][0]>lam
print("All 64 supports checked; unique minimum omits {1,5}, both charged.")
