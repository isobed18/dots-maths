#!/usr/bin/env python3
"""Exact A-max q2305 check for the twelve-site A4-B4-P-J2-Q pentagon."""
import hashlib,runpy,sys
from collections import Counter
from itertools import combinations,product
from math import lcm
from pathlib import Path
p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("check-base.py")
assert hashlib.sha256(p.read_bytes()).hexdigest()=="bb6f2e1c8b6f4b0cf506f1203cb946d39cd3719b52c805376a74fa7e2d4e0342"
z=runpy.run_path(str(p))
globals().update({k:z[k] for k in ("A","B","I","G","E","full","bits","mark","xedge","matrix","tangent","pd","canonical","floors","legal","orient","aggs","sign","a","F")})

q=2305
qs=set(bits(q))
bins=[tuple(i for i in g if (i in qs)==b) for g in G for b in (False,True)]
cc=Counter()
for m in orient:
    if m&q or not canonical(m,bins):continue
    gg=[tuple(i for i in g if bool(m>>i&1)==b)for g in bins for b in (False,True)]
    av=[range(len(g)+1) if g and g[0] not in B and g[0]!=11 and
        ((g[0] not in qs)==bool(m>>g[0]&1)) else range(1) for g in gg]
    for counts in product(*av):
        xs={i for g,k in zip(gg,counts)for i in g[:k]}
        if not legal(xs):continue
        zz=mark(qs&xs)
        if not all(mark(g)&~zz&(m if v>0 else m^full)for g,v in zip(aggs,sign)):continue
        if not pd(tangent(matrix(m,floors=floors(qs)|floors(xs)),bits(full^zz))):cc[m]+=1
assert cc=={14:12,142:12,1038:12,1166:12,1550:12,1678:12}

w=4+12*a-4/a
assert w==F(154047,36625)
nb=0
for m in cc:
    # Clip only the live A1,A2,A3 rows, never the omitted A0 row.
    es=[(i,j)for i,j in E if i in A[1:] and j in B and xedge(m,i,j)]
    k=int(w/a); r=w-k*a
    assert k==7 and 0<r<a and k<len(es)
    scale=lcm(500,r.denominator)
    M=matrix(m,scale) # no same-sign floors in this enlargement
    count=0
    for ff in combinations(es,k):
        for h in set(es)-set(ff):
            for i,j in es:M[i][j]=M[j][i]=int(a*scale) if (i,j) in ff else int(r*scale) if (i,j)==h else 0
            assert pd(tangent(M,I))
            count+=1
    assert count==(3960 if len(es)==12 else 72)
    nb+=count
assert nb==12096
print("q2305: 72 charts; six clipped cap pencils, 12,096 strict full tangent forms")
