#!/usr/bin/env python3
"""Check the published double-A first-mark partition."""
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
import gzip
import json

raw = gzip.decompress(Path(__file__).with_name('marked-witnesses.json.gz').read_bytes())
assert sha256(raw).hexdigest() == '385588650d836325534f862a1437e80403adae2e7e16a48b170f2c3fb587a368'
rows=json.loads(raw)
groups=defaultdict(list)
A,B,C,D,F=1537,98,260,8,144
for i,(q,o,h,s,W,X,Y,*_) in enumerate(rows):
    assert q==513 and h and h&o==h
    if any(not v and not o>>j&1 for j,v in enumerate(X[1])):
        groups['vacuous'].append(i)
        continue
    assert bool(q&~o)==bool(h&~q)
    if h&F:
        groups['replaced to obtain F-exact'].append(i)
        continue
    if not h&~B:
        assert not o&(A|C)
        groups['singleton B' if h.bit_count()==1 else 'multiple B'].append(i)
    elif h&D and h&B:
        assert not (o&(A|C|F)) and o&D
        groups['B+D'].append(i)
    elif h==D:
        assert not o&(A|C|F)
        groups['only D'].append(i)
    elif h&D and h&A:
        groups['A+D'].append(i)
    else:
        groups['C or A+C'].append(i)
assert {k:len(v) for k,v in groups.items()}=={
    'vacuous':2,'replaced to obtain F-exact':129,'C or A+C':4,'A+D':7,
    'only D':16,'singleton B':99,'multiple B':162,'B+D':48}
assert groups['C or A+C']==[454,455,458,459]
assert [rows[i][1] for i in groups['C or A+C']]==[260,260,260,516]
assert rows[459][3]==246 and not rows[459][3]>>8&1
assert groups['A+D']==list(range(460,467))
assert Counter((rows[i][1],rows[i][2]) for i in groups['B+D'])=={
    (10,10):8,(42,10):8,(42,42):8,(106,10):8,(106,42):8,(106,106):8}
assert Counter(bool(rows[i][1]&D) for i in groups['multiple B'])=={False:138,True:24}
print({k:len(v) for k,v in groups.items()})
