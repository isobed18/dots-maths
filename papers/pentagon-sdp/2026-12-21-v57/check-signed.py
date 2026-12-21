#!/usr/bin/env python3
"""Exact q513 all multi-B-only companions, 2/3-live B/F."""
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from hashlib import sha256
from collections import Counter
from math import lcm
import json,sys
A,B,C,D,F=(0,9,10),(1,5,6),(2,8),(3,),(4,7)
parts=(A,B,C,D,F)
E=sorted(tuple(sorted((i,j))) for k,p in enumerate(parts)
         for i in p for j in parts[(k+1)%5])
I=[i for i in range(11) if i not in (6,10)]
anchor={i:6 if i in B else 10 for i in I}
a=Q(293,500);de=2-3*a
tw=2*(2*a-1)/(1-a)
xi=(1-3*a/2)/(2-3*a*a/2)
nu=2*a-1-(1-a)**2
m=2*(1-a)+nu/xi
assert de>0 and tw==Q(172,207)
assert xi==Q(60500,742453) and nu==Q(151,250000)
assert 2*xi>Q(162,1000) and m==Q(12635610403,15125000000)<Q(836,1000)
def mat(mask,bank,ds,floor):
    co=dict(zip(bank,ds))
    M=[[Q(2*(i==j)) for j in range(11)] for i in range(11)]
    for i,j in E:
        b=i if i in co else j if j in co else -1
        if (mask>>i^mask>>j)&1:v=a
        elif b<0:v=Q(0)
        elif 0 in (i,j):v=-co[b]
        else:v=de+floor*co[b]
        M[i][j]=M[j][i]=v
    sc=lcm(*(v.denominator for r in M for v in r))
    M=[[int(v*sc) for v in r]for r in M]
    return [[M[i][j]-M[i][anchor[j]]-M[anchor[i]][j]+M[anchor[i]][anchor[j]]
             for j in I]for i in I],sc
def pd(H,sc,key):
    o=1;m=None
    for k in range(9):
        p=H[k][k]
        assert p>0,(key,k,p)
        f=Q(p,o*sc)
        m=f if m is None or f<m else m
        for i in range(k+1,9):
            for j in range(i,9):
                q,r=divmod(p*H[j][i]-H[j][k]*H[i][k],o)
                assert r==0
                H[i][j]=H[j][i]=q
        o=p
    return m
for tag,scale,depth,banks in [(2,1-a,tw,[(),(1,),(1,5)]),(3,Q(162,1000),Q(836,1000),[(),(1,)])]:
    count=0
    for bank in banks:
        for ds in product((Q(0),depth),repeat=len(bank)):
            piv=[(pd(*mat(k,bank,ds,scale),(tag,k,bank,ds)),k) for k in range(1024)]
            count+=len(piv)
            print(tag,bank,tuple(map(str,ds)),len(piv),'min',*min(piv))
    assert count=={2:7168,3:3072}[tag]
if len(sys.argv)>1:
    raw=Path(sys.argv[1]).read_bytes()
    assert sha256(raw).hexdigest()=='385588650d836325534f862a1437e80403adae2e7e16a48b170f2c3fb587a368'
    R=Counter();three=[]
    for i,(q,o,h,*_) in enumerate(json.loads(raw)):
        if q!=513 or h&~98 or h.bit_count()<2:continue
        assert not o&513
        k=(242&~o).bit_count()
        assert k<=3
        R[bool(o&8),min(k,3)]+=1
        if not o&8 and k==3:three.append(i)
    assert sum(v for (d,k),v in R.items()if not d and k<=2)==113
    assert [i for i in three]==list(range(8,33))
    assert sum(v for (d,k),v in R.items()if d)==24
    print('D-active 138 (113 + 25); D-zero 24 (16 + 8).')

