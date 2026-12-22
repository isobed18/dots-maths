"""Selected E10 q148: two exact marked atlases with physical-cap pressure classes."""
from collections import Counter
from pathlib import Path
from hashlib import sha256
from runpy import run_path
p=Path(__file__).with_name('check-order.py')
assert sha256(p.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
v=run_path(str(p))
A,B,C,D,F=(v[k] for k in 'ABCDF')
G,full,bs,mat,cut,pd,orient=(v[k] for k in ('G','full','bs','mat','cut','pd','orient'))
q=148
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
def run(charged):
    r=Counter(); lm=[set() for j in range(5)]; higher=Counter()
    j,k=(2,1) if charged else (4,3)
    mark=(1<<j)|(1<<k)
    for o in O:
        if charged and o&B:continue
        if (o&~mark).bit_count()<2 or o&mark==mark:continue
        r['supports']+=1
        reverse=[s^full for s in regular] if (not charged and orb(o)==orb(10)) else []
        for m in regular+bad+reverse:
            if ((o&~q)&~m) or ((q&~o)&m) or ((o&q)&m):continue
            r['charts']+=1
            if m in reverse:r['reverse']+=1
            if pd(cut(mat(m,o,q),bs(full^(o&q)))):
                r['PD']+=1
                if m in reverse:r['reverse-PD']+=1
                continue
            assert m not in reverse and not(m&C)
            if not charged and orb(o)==orb(10) and m in bad:
                assert o&B and o&D and not(o&F)
                higher['exceptional']+=1
            if o&F==F:
                assert charged and o==F
                i=0
            elif o&F:
                assert not charged and o&B and not(o&(A|C|D))
                i=1
            elif m&A==A and m&D==D:
                assert not (o&(C|F))
                i=2
            elif not(m&A) or not(o&A):
                assert not(o&(C|F)) and o&D and m&B==B and (m&A).bit_count()<=1
                i=3
            else:
                assert not(o&(C|F|B)) and o&D and m&B==B and m&D==D
                assert (m&A).bit_count()==1 and (m&A)==(o&A)
                i=4
            r[i]+=1; lm[i].add(m)
    return r,[sorted(s) for s in lm],higher
for charged,expected in [(True,{'charts':157,'PD':74,2:70,'supports':23,4:6,0:4,3:3}),(False,{'charts':354,'PD':193,2:67,1:54,'supports':40,3:36,'reverse':6,'reverse-PD':6,4:4})]:
    stats,forms,higher=run(charged)
    assert stats==expected
    assert higher==({} if charged else {'exceptional':9})
    print(charged,dict(stats),forms,dict(higher))
