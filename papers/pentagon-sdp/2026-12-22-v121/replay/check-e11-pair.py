from itertools import combinations
from runpy import run_path
from sys import argv

q=run_path(argv[1])
g=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
full=list(range(11))
I=(1,2,7,8,9)
U=(0,3,10)
bad=0
exception=0
seen=set()
for s in range(1<<10):
    H=q['cut'](g,s)
    if H in seen: continue
    seen.add(H)
    if q['eliminated'](q['basis'](H,full)): continue
    bad+=1
    for i in I:
        assert q['eliminated'](q['basis'](H,[j for j in full if j!=i]))
    assert q['sign_class'](H,I)==((1,-1,1,-1,-1),-1)
    for C in combinations(U,2):
        assert q['eliminated'](q['basis'](H,[j for j in full if j not in C]))
    if not (s>>1&1):
        s^=(1<<11)-1
    if s>>0&1:
        assert s>>3&1 and s>>10&1
    if not (s>>3&1):
        assert not (s>>0&1) and not (s>>10&1)
        exception+=1
assert (bad,exception)==(17,1)
print('PASS: E11 pair-of-laws gate, 17 non-PD cut endpoints and one descending cut')
