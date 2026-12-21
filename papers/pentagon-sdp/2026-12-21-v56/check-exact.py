#!/usr/bin/env python3
"""Exact pressure and sign-domain replay for singleton-B deletion on E13."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

A,B,C,D,F = (0,9,10), (1,5,6), (2,8), (3,), (4,7)
banks = A,B,C,D,F
edges = sorted({tuple(sorted((i,j))) for X,Y in zip(banks,banks[1:]+banks[:1])
                for i,j in product(X,Y)})
assert len(edges) == 25
a = Fraction(293,500)
delta = 2-3*a
lo = 1/a-1
exact_cap = 4*(1-lo)/(1-a*lo)
scale = 10**6
cap = (scale*exact_cap.numerator+exact_cap.denominator-1)//exact_cap.denominator
assert exact_cap == Fraction(172000,85849) and cap == 2003518
assert (scale*a,scale*delta) == (586000,242000)

keep = tuple(i for i in range(11) if i != 1)
basis = tuple((i,10) for i in keep if i != 10)
af = {tuple(sorted((i,j))) for i,j in product(A,F)}
assert len(af)==6 and af.issubset(edges)
dlo = int(scale*delta)
upper = int(scale*a)

def homogeneous_pivots(M):
    H = [[M[i][j]-M[i][l]-M[k][j]+M[k][l] for j,l in basis] for i,k in basis]
    p = 1
    for k in range(len(H)):
        d=H[k][k]
        assert d>0
        yield Fraction(d,scale*p)
        for i in range(k+1,len(H)):
            for j in range(i,len(H)):
                v,r=divmod(H[i][j]*d-H[i][k]*H[k][j],p)
                assert r==0
                H[j][i]=H[i][j]=v
        p=d

def vertices(n):
    out = set()
    for bits in product((0,upper),repeat=n):
        left = cap-sum(bits)
        if left < 0:
            continue
        out.add(bits)
        for j in range(n):
            if bits[j] == 0 and left <= upper:
                out.add(bits[:j]+(left,)+bits[j+1:])
    return sorted(out)

seen = Counter()
least = None
for bits in product((0,1),repeat=9):
    sign = dict(zip(keep,(0,)+bits))
    if len({sign[j] for j in (3,5,6)})==1:
        seen['orthant']+=1
        continue
    seen['mixed']+=1
    moving = []
    M = [[scale*2*(i==j) for j in range(11)] for i in range(11)]
    for i,j in edges:
        if 1 in (i,j):
            continue
        crosses = sign[i]!=sign[j]
        if (i,j) in af and crosses:
            moving.append((i,j))
        else:
            M[i][j]=M[j][i]=upper if crosses else (dlo if 3 in (i,j) else 0)
    for vertex in vertices(len(moving)):
        for (i,j),x in zip(moving,vertex):
            M[i][j]=M[j][i]=x
        pivot=min(homogeneous_pivots(M))
        least=pivot if least is None else min(least,pivot)
        seen['forms']+=1
assert seen['orthant']==128 and seen['mixed']==384 and least>0
print('A-F cap',exact_cap,'outward',cap)
print(dict(seen),'least positive pivot',least)

if len(sys.argv)==2:
    raw=Path(sys.argv[1]).read_bytes()
    assert sha256(raw).hexdigest()=='385588650d836325534f862a1437e80403adae2e7e16a48b170f2c3fb587a368'
    picked=Counter()
    new=[]
    for i,(q,o,h,s,W,X,Y,*_) in enumerate(json.loads(raw)):
        assert q==513
        if any(not v and not (o>>j&1) for j,v in enumerate(X[1])):
            continue
        if h not in (2,32,64):
            continue
        assert h&o==h and not o&(1537|260)
        if o&8:
            assert not o&144
            if o==106:
                new.append(i)
        picked[o&8!=0,(o&98).bit_count() if o&8 else (o&144).bit_count()]+=1
    assert new==[166,173,180,187,194,201,208,215]
    assert picked=={(False,0):19,(False,1):42,(False,2):22,
                    (True,2):8,(True,3):8}
    print('99 singleton-B rows:',dict(sorted(picked.items())),'new support IDs',new)

# Exact physical, nonvacuous example. Verify M0 positive definite by a
# positive diagonal congruence to a strictly diagonally dominant matrix.
q = Fraction
base_weights = (q(95,221),q(95,221),q(95,172),q(95,172),q(1,7))
U0 = [[q(0) for _ in range(11)] for _ in range(11)]
for X,Y,w in zip(banks,banks[1:]+banks[:1],base_weights):
    for i,j in product(X,Y):
        U0[i][j]=U0[j][i]=w
x = [q(0) for _ in range(11)]
for X,w in ((A,q(42,95)),(C,q(1,2)),(F,q(77,190))):
    for i in X:
        x[i]=w
v = [q(1) for _ in range(11)]
for X,w in ((C,q(23,20)),(B+D,q(6,5))):
    for i in X:
        v[i]=w
assert all(sum(w*y for w,y in zip(row,v)) < 2*v[i] for i,row in enumerate(U0))
assert all(2*x[i]+sum(w*y for w,y in zip(row,x)) == 1 for i,row in enumerate(U0))
assert sum(x)==q(298,95)
assert all((2-w)**2>2 for w in base_weights+(q(95,221)+q(1,100),))
assert sum(x[j]*q(1,100) for j in A+C)==q(221,9500)
print('Exact nonvacuity example at lambda 95/298')
