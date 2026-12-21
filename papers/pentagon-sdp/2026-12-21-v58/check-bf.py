#!/usr/bin/env python3
"""Exact q1537 A-matching wall, B/F-supported companion residual."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from hashlib import sha256
from collections import Counter
import json,sys
A,B,C,D,F=(0,9,10),(1,5,6),(2,8),(3,),(4,7)
banks=(A,B,C,D,F)
E=sorted(tuple(sorted((i,j))) for k,g in enumerate(banks)
         for i in g for j in banks[(k+1)%5])
assert len(E)==len(set(E))==25
I=[i for i in range(11) if i not in (6,10)]
anc={i:6 if i in B else 10 for i in I}
a=Q(293,500);delta=2-3*a;qmin=(1-a)/(2-a*a)
limit=Q(689,1000);slope=Q(499,1000)
assert 2-a>0 and (2-a)**2<2 and delta>0
assert qmin==Q(103500,414151) and 2*qmin>slope
assert (2*a-1)/qmin==Q(17808493,25875000)<limit
S=10**6
def scaled(v):
    t=S*v;assert t.denominator==1;return t.numerator

def form(s,ds):
    ax=dict(zip(A,ds));bx=dict(zip(B,ds))
    neg={tuple(sorted((i,j))):n for i,j,n in zip(A,B,ds)}
    M=[[2*S*(i==j) for j in range(11)]for i in range(11)]
    for i,j in E:
        k=i if i in ax else j if j in ax else None
        if (s>>i^s>>j)&1:w=a
        elif (i,j) in neg:w=-neg[i,j]
        elif k is not None:w=delta+slope*ax[k]
        elif i in bx or j in bx:w=delta
        else:w=Q(0)
        M[i][j]=M[j][i]=scaled(w)
    return [[M[i][j]-M[i][anc[j]]-M[anc[i]][j]+M[anc[i]][anc[j]]
             for j in I] for i in I]

def piv(H,context):
    prev=1;best=None
    for i in range(len(H)):
        p=H[i][i]
        assert p>0,(context,i,p)
        b=Q(p,prev*S);best=b if best is None or b<best else best
        for j in range(i+1,len(H)):
            for k in range(j,len(H)):
                v,r=divmod(p*H[k][j]-H[k][i]*H[j][i],prev)
                assert r==0
                H[j][k]=H[k][j]=v
        prev=p
    return best

pivots=[]
for k in range(4):
    for ds in product((Q(0),limit),repeat=k):
        vals=[(piv(form(s,ds),(k,ds,s)),s) for s in range(1024)]
        pivots.extend(v for v,_ in vals)
        print(k,tuple(map(str,ds)),len(vals),"minimum / mask",*min(vals))
assert len(pivots)==15360
assert min(pivots)==Q(4046716351564,129718656137891)
if len(sys.argv)>1:
    raw=Path(sys.argv[1]).read_bytes()
    assert sha256(raw).hexdigest()=='9c507d7a3f49ce66252e525bda2fb931e382256f0e86c80110d4d6d4dac97668'
    data=json.loads(raw)
    assert len(data)==1214
    count=Counter(); other=Counter()
    for i,(r,o,h,s,W,X,Y,*_) in enumerate(data):
        if any(not v and not o>>j&1 for j,v in enumerate(X[1])):continue
        if any(not v and not 1537>>j&1 for j,v in enumerate(Y[1])):continue
        if bool(r&~o)!=bool(h&~1537):continue
        if h and not h&~242:count[r]+=1
        else:other[r]+=1
    assert count=={1:370,513:370,1537:370}
    assert other=={1:31,513:35,1537:31}
    print('B/F-paying and other outward rows:',sorted(count.items()),sorted(other.items()))

