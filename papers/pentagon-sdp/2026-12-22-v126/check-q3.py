#!/usr/bin/env python3
"""Exact A-terminal q3=A2 marked exclusions in the twelve-site pentagon."""
import hashlib
import json
from pathlib import Path
import runpy
import sys
from itertools import product

pin=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name("check-base.py")
assert hashlib.sha256(pin.read_bytes()).hexdigest()=="bb6f2e1c8b6f4b0cf506f1203cb946d39cd3719b52c805376a74fa7e2d4e0342"
z=runpy.run_path(str(pin))
globals().update({k:z[k]for k in ("A","B","P","J","Q","I","G","E","N","full","bits","mark","matrix",
    "tangent","pd","canonical","floors","legal","orient","aggs","sign")})
def records(q=3,source=0,target=4):
    qs=set(bits(q)); bins=[tuple(i for i in g if ((i in qs)==b) and i not in (source,target))for g in G for b in(False,True)]+[(source,),(target,)]
    for m in orient:
        if m&q or not canonical(m,bins):continue
        if not m&mark(N[source]):continue
        gg=[tuple(i for i in g if bool(m>>i&1)==b)for g in bins for b in(False,True)]
        avail=[range(len(g)+1) if g and ((g[0] not in qs)==bool(m>>g[0]&1)) else range(1)for g in gg]
        for numbers in product(*avail):
            xs={i for g,k in zip(gg,numbers)for i in g[:k]}
            if not legal(xs) or (len(xs)==2 and (source in xs or target in xs)) or source in xs and target in xs:continue
            z=mark(qs&xs);d=bits(full^z)
            if not all(mark(g)&~z&(m if s>0 else m^full)for g,s in zip(aggs,sign)):continue
            ff=floors(qs)|floors(xs)
            if pd(tangent(matrix(m,floors=ff),d)):continue
            sign0=lambda j:1 if m>>j&1 else -1
            a0=d[-1]
            def basis(fn):return tuple(fn(j)-fn(a0)for j in d[:-1])
            R=[basis(lambda j:1000*int(i==j)*sign0(j))for i in d]
            R.extend(basis(lambda j:1000*s*(j in g))for g,s in zip(aggs,sign))
            for i in I:
                def c(j,u):
                    if j==i:return 2000
                    if j not in N[i]:return 0
                    return 586 if (sign0(j)>0)==u else 242*((i,j) in ff or (j,i) in ff)
                if i not in xs or i in (source,target):R.append(basis(lambda j:c(j,True)))
                if i not in qs:R.append(basis(lambda j:-c(j,False)))
            R=sorted(set(z for z in R if any(z)))
            goal=basis(lambda j:-int(j in A))
            yield (mark(xs),m),R,goal



data=Path(sys.argv[2]) if len(sys.argv)>2 else Path(__file__).with_name("q3-cert.json")
assert hashlib.sha256(data.read_bytes()).hexdigest()=="92f82a8f5ac56223374e36b679f3ff4faf40a197c139fb630c8b87e437ba68a7"
raw={k:(R,g) for k,R,g in records()}
assert len(raw)==90
seen=set()
terms=0
minimum=None
for q,den,cert in json.loads(data.read_bytes()):
    q=tuple(q)
    assert q in raw and q not in seen and type(den)is int and den>0
    R,g=raw[q]
    assert len({i for i,_ in cert})==len(cert)
    assert all(type(i)is int and type(c)is int and 0<=i<len(R) and c>0 for i,c in cert)
    assert all(sum(c*R[i][j]for i,c in cert)==den*b for j,b in enumerate(g)),q
    seen.add(q);terms+=len(cert)
    minimum=den if minimum is None else min(minimum,den)
assert seen==set(raw) and (terms,minimum)==(627,242000)
print("A-terminal q3: 90 exact marked records, 627 positive terms, minimum denominator 242000")
