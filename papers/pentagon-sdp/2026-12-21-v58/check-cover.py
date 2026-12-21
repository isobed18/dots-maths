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
