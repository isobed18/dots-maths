#!/usr/bin/env python3
from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip,json
raw=gzip.decompress(Path(__file__).with_name("marked-atlas.json.gz").read_bytes())
assert sha256(raw).hexdigest()=="9c573a0332e4295a4fd4e50ee6fd3ea5f5570b4c7430cede4497d154415e6d46"
rows=json.loads(raw)
assert len(rows)==746
seen=Counter()
for q,o,h,s,W,X,Y,*_ in rows:
    assert q in (1,513,1537) and h and not h&~o and not h&144
    if any(not v and not o>>i&1 for i,v in enumerate(X[1])): continue
    assert all(v for i,v in enumerate(Y[1]) if not 1537>>i&1)
    assert bool(q&~o)==bool(h&~1537)
    if not h&~242: kind="B/F"
    elif o==106: kind="O106 D-paying"
    elif o&260: kind="C omission"
    elif h==8:
        assert o&8 and not o&(1537|260|144)
        kind="other pure D"
    elif h&8 and h&98:
        assert o in (10,42)
        kind="other B+D"
    else:
        assert h==o and o in (520,1032)
        kind="A+D"
    seen[q,kind]+=1
for q in (1,513,1537):
    expected={"B/F":205,"O106 D-paying":16,"C omission":5 if q==513 else 4,
              "other pure D":4,"other B+D":12,"A+D":8 if q==513 else 4}
    assert {kind:n for (k,kind),n in seen.items() if k==q}==expected
    print(q,expected)
assert sum(seen.values())==740
double_paid=[]; shared_gains=[]; rest=Counter()
for k,(q,o,h,s,W,X,Y,*_) in enumerate(rows):
    if any(not v and not o>>i&1 for i,v in enumerate(X[1])): continue
    if q not in (513,1537) or (o,h) not in ((10,10),(42,10),(42,42),(520,520),(1032,1032)):
        continue
    if (o,h)==(42,42):
        assert (h&98).bit_count()==2
        double_paid.append((q,k,s))
    elif q==513 and (o,h)==(1032,1032) :
        assert (o&1537)==1024 and not (q&1024) and h&1024 and (s&98)==98
        shared_gains.append((k,s))
    else:
        rest[q]+=1
assert sorted((k,s) for q,k,s in double_paid if q==1537)==[(66,106),(81,122),(96,234),(111,250)]
assert sorted(s for q,k,s in double_paid if q==513)==[106,122,234,250]
assert shared_gains==[(742,106),(743,122),(744,234),(745,250)]
assert rest=={513:12,1537:12}
print("Double-paid rows",double_paid,"shared exact-A",shared_gains)
print("Marked rows covered by paired sign proof",dict(rest))

from fractions import Fraction as Q
a=Q(293,500); d=2-3*a
c=(2-a*a)/a
z=2*(c/a-1)/(3*a)-c
assert c==Q(414151,146500) and z==Q(19162550801,12576878500)
assert 2/(3*a*a)>1 and 1-3*a/2>0 and 1-a/2>0
margin=d*((1-3*a/2)*z+(1-a/2)*c-1+d)-a*a
assert margin==Q(4592172474147,3144219625000000)>0
print("Uniform shared-site pressure margin:",margin)

R=2*a-1; q=(1-a)/(2-a*a); t=c+z; L=(1-a/2)*t-1+a
assert 0<d<=d+2*R==a
assert t==Q(109434000,25153757)
m0=d*L-a*a
m1=(d+2*R)*L-a*a-R*a*t/(2*q)
s0=d*(1-a/2)
s1=(d+2*R)*(1-a/2)-R*a/(2*q)
assert (m0,m1)==(Q(236428020341,786054906250),Q(2729447713,8048343750))
assert (s0,s1)==(Q(85547,500000),Q(5502175801,25875000000))
assert min(m0,m1,s0,s1)>0
print("Missing-link endpoint margins:",m0,m1,"slopes:",s0,s1)
