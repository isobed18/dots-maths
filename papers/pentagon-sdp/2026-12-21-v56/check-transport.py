#!/usr/bin/env python3
"""Exact E13 transport in the omitted-D and both-F-omitted cases."""
from itertools import product
from pathlib import Path
from hashlib import sha256
import json, sys
from fractions import Fraction as Q
from collections import Counter
A,B,C,D,F=(0,9,10),(1,5,6),(2,8),(3,),(4,7)
P=(A,B,C,D,F)
E=sorted(tuple(sorted((i,j))) for k,g in enumerate(P)
         for i in g for j in P[(k+1)%5])
assert len(E)==len(set(E))==25
I=[i for i in range(11) if i not in (6,10)]
anc={i:6 if i in B else 10 for i in I}
a=Q(293,500);delta=2-3*a;nstar=2*(2*a-1)/(1-a)
S=207000
assert (2-a)**2<2 and 2-a>0 and delta>0 and nstar==Q(172,207)
assert delta+(1-a)*nstar==a
def scale(x):
    v=x*S
    assert v.denominator==1
    return v.numerator

def matrix(s,signed,floored):
    M=[[2*S*(i==j) for j in range(11)] for i in range(11)]
    for i,j in E:
        if (s>>i^s>>j)&1: v=a
        elif i in floored or j in floored: v=delta
        else:
            b=i if i in signed else j if j in signed else -1
            if b<0:v=Q(0)
            elif 0 in (i,j):v=-signed[b]
            else:v=delta+(1-a)*signed[b]
        M[i][j]=M[j][i]=scale(v)
    return [[M[i][j]-M[i][anc[j]]-M[anc[i]][j]+M[anc[i]][anc[j]]
             for j in I] for i in I]

def pd(H,b,dep):
    old=1;best=None
    for k in range(9):
        p=H[k][k]
        assert p>0,(b,dep,k,p)
        val=Q(p,S*old)
        best=val if best is None or val<best else best
        for i in range(k+1,9):
            for j in range(i,9):
                r,t=divmod(p*H[j][i]-H[j][k]*H[i][k],old)
                assert t==0
                H[i][j]=H[j][i]=r
        old=p
    return best

for floored in (D,F):
    counts=[]
    for shape in ((),(1,),(1,5)):
        for dep in product((Q(0),nstar),repeat=len(shape)):
            vals=[(pd(matrix(s,dict(zip(shape,dep)),floored),s,dep),s)
                  for s in range(1024)]
            counts.append(len(vals))
            print('floored / signed columns / depths:',floored,shape,tuple(map(str,dep)),
                  'forms:',len(vals),'minimum pivot / mask:',*min(vals))
    assert sum(counts)==7168

if len(sys.argv)>1:
    raw=Path(sys.argv[1]).read_bytes()
    assert sha256(raw).hexdigest()=='385588650d836325534f862a1437e80403adae2e7e16a48b170f2c3fb587a368'
    rows=[(j,r[2]) for j,r in enumerate(json.loads(raw))
          if r[:2]==[513,106] and r[2] and not r[2]&~98]
    assert Counter(h for _,h in rows)=={2:8,34:8,98:8}
    print('24 outward O106 B-only rows:',rows)


    F_both=[(j,r[1],r[2]) for j,r in enumerate(json.loads(raw))
            if r[0]==513 and r[1]&144==144 and r[2] and not r[2]&~98
            and all(v>0 for i,v in enumerate(r[5][1]) if not r[1]>>i&1)]
    assert all(not o&(1537|260|8) for _,o,h in F_both)
    assert Counter((o,h) for _,o,h in F_both)=={
        (146,2):9,(178,2):9,(242,2):4,(178,34):9,(242,34):4,(242,98):4}
    print('39 both-F-omitted B-only rows; 17 with multiple charged B sites')
