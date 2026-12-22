"""Exact E10 terminal q144 marked predecessor atlas."""
from collections import Counter
from pathlib import Path
from runpy import run_path
from hashlib import sha256
v0=Path(__file__).with_name('check-order.py')
assert sha256(v0.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
v=run_path(str(v0))
A,B,C,D,F=(v[k] for k in 'ABCDF')
G,full,bs,mat,cut,pd,orient=(v[k] for k in ('G','full','bs','mat','cut','pd','orient'))
assert (A,B,C,D,F)==(513,98,260,1032,144)
def orb(o):
    a,b,c,d,f=((o&g).bit_count() for g in (A,B,C,D,F))
    return min((a,b,c,d,f),(c,b,a,f,d))
prior={orb(o) for o in (34,98,106,146,178,242,404,773)}
O=[o for o in range(full+1) if 2<=o.bit_count()<=5 and orb(o) not in prior and all((G[i]&~o).bit_count()>=4 for i in bs(o))]
assert len(O)==52
_,_,_,regular,_,bad0=orient()
assert len(regular)==63 and bad0==[406,436,438,468,470,500]
bad=bad0+[s^full for s in bad0]
C0=Counter(); live=[set(),set(),set()]
for o in O:
    if o&D==D or (o&~((1<<3)|(1<<2))).bit_count()<2: continue
    C0['supports']+=1
    for m in regular+bad:
        if ((o&~D)&~m) or ((D&~o)&m) or ((o&D)&m): continue
        C0['charts']+=1
        if pd(cut(mat(m,o,D),bs(full^(o&D)))):
            C0['PD']+=1; continue
        assert not (m&A) and not (o&A)
        if m in regular: assert m&B==B
        else: assert m&(A|C|D|F)==C|F
        if o&D:
            assert 1<=(o&B).bit_count()<=2 and not(o&(C|F))
            k=0
        else:
            assert o&F
            if m&F!=F:
                assert m in regular and (m&F).bit_count()==1 and not (m&C)
                k=1
            else: k=2
        live[k].add(m); C0[k]+=1
assert C0=={'supports':39,'charts':329,'PD':141,0:54,1:12,2:122}
assert live==[set((98,114,226,242,246,498)),set((114,226)),set((242,246,406,436,438,468,470,498,500,502))]
print('q144 terminal exact marked atlas',dict(C0),[sorted(t)for t in live])
# Full-B selected law: only q10 may have larger B mass (v92).
more=Counter(); rev=set(); exc=set()
for i in bs(B):
    for j in bs(D|F):
        o=(1<<i)|(1<<j)
        if (o&~((1<<3)|(1<<2))).bit_count()<2: continue
        for m in [s^full for s in regular]+bad:
            if ((o&~D)&~m) or ((D&~o)&m) or ((o&D)&m): continue
            more['charts']+=1
            if pd(cut(mat(m,o,D),bs(full^(o&D)))):
                more['PD']+=1; continue
            assert o&F and not(o&D) and m&(C|F)==C|F
            if m in bad:
                assert m&(A|D)==0
                exc.add(m); more['exceptional']+=1
            else:
                assert m&A==A
                rev.add(m); more['regular-reversed']+=1
assert more=={'charts':69,'PD':45,'exceptional':18,'regular-reversed':6}
assert rev=={919,949,981} and exc=={406,436,438,468,470,500}
print('full-B selection supplement',dict(more),sorted(rev),sorted(exc))
