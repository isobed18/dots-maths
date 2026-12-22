"""E32 terminal A-rich omissions and complete support-orbit ledger."""
from collections import Counter,defaultdict
from hashlib import sha256
from pathlib import Path
from runpy import run_path
src=Path(__file__).with_name('check-q5.py')
assert sha256(src.read_bytes()).hexdigest()=='4c5ae8eadf1d82e011e83f9e2fa70485fed39e0611c25e635ec7106380d7e367'
s=run_path(str(src)); A,G,CLASSES,FULL,bits,orient,cut,pd,matrix=[s[k] for k in ('A','G','CLASSES','FULL','bits','orient','cut','pd','matrix')]
O=orient()
assert Counter((m&A).bit_count() for m in O)=={2:27,3:92}
assert Counter(m&A for m in O)=={1537:92,1536:9,513:9,1025:9}
legal=[m for m in range(FULL+1) if m.bit_count()<=4 and all((G[i]&~m).bit_count()>=4 for i in bits(m))]
assert len(legal)==94
buckets=defaultdict(list)
for m in legal:
    a,b,c,d,f=(sum(bool(m>>i&1) for i in C) for C in CLASSES)
    buckets[min((a,b,c,d,f),(a,f,d,c,b))].append(m)
orb={min(v):len(v) for v in buckets.values()}
assert orb=={0:1,1:3,2:6,4:2,5:6,10:6,18:9,34:6,42:6,50:18,98:2,106:2,114:6,178:9,513:3,517:6,1537:1,1541:2}
E=[m for m in legal if m.bit_count()>=2]; assert len(E)==82
pre,sur={},{}
for q in (5,10,18,34,513,517,1537,1541):
    rows=[(o,m) for o in E for m in O if m&(o&~q)==o&~q and not(m&q)]
    pre[q]=len(rows)
    sur[q]=sum(not pd(cut(matrix(m,o,q),[bits(FULL^(o&q))])) for o,m in rows)
assert pre=={5:18,10:709,18:1178,34:1301,513:0,517:0,1537:0,1541:0}
assert sur=={5:18,10:600,18:793,34:826,513:0,517:0,1537:0,1541:0}
print('94 labeled omission sets, 18 orbits:',sorted(orb.items()))
print('119 A-oriented masks, 27 exactly two positive A signs and 92 three')
print('predecessor charts before and after exact floor screen:',pre,sur)
