"""Exact census and independent adjacent-basis audit for 34 generic parents."""
from collections import Counter
from pathlib import Path
from runpy import run_path
from hashlib import sha256
import json, subprocess, sys

p=Path(__file__).resolve().parent
pins={
'eleven-parent-census.py':'7f2906ec276685e0ae2c00c978ca7f52fc43d6c654ba776e1d98718d8fe89354',
'eleven-cut-screen.py':'d799f0d419b06f288bbb597ad3707e65dca65c4c4fed1b9a5b3472b8dc9d19aa',
'eleven-parent-census.out':'2cbd796aaef07802fed22aeae016f76cc2f9f8a0b7db5ac82c604f67737a75af',
'eleven-cut-screen.json':'c2f4a40f1a79a051da9f83a03d4266bf8564805ca47a5f8a9d12a4fdead5e3b9',
'check-bipartite-five-six-mixed.py':'2c340224897fdb63d451d5ee26f560c59c3406962501a72070dee39a12b4d29a'}
for name,q in pins.items(): assert sha256((p/name).read_bytes()).hexdigest()==q,name
raw=subprocess.check_output([sys.executable,'-I','-B','-S',p/'eleven-parent-census.py'])
assert raw==(p/'eleven-parent-census.out').read_bytes()
parents=json.loads(raw.splitlines()[-1])
assert len(parents)==56
assert b'[(5, 3346)]' in raw
assert sorted(Counter(sum(v.bit_count() for v in G)//2 for G in parents).items())==[(17,4),(18,2),(19,2),(20,10),(21,12),(22,10),(23,6),(24,3),(25,5),(26,2)]
z=run_path(str(p/'eleven-cut-screen.py'))
replayed=json.dumps([z['check'](g) for g in parents],sort_keys=True,indent=2).encode()
assert replayed==(p/'eleven-cut-screen.json').read_bytes()
a=z['a']; eliminated=z['eliminated']; add=z['add']; sub=z['sub']
expected=json.loads((p/'eleven-cut-screen.json').read_text())
CND={1,17,18,19,20,23,24,41,46,47,53,54,55,56}
stable={2,5,6,21,27,29,40,43,44,45,52}
single={8:3,22:8,28:0,31:2,42:10,49:3,50:2,51:3}
def info(G,mask,J):
    b=tuple(zip(J,J[1:]))
    def w(i,j):
        return (2,0) if i==j else a if (G[i]>>j)&1 and ((mask>>i)^(mask>>j))&1 else (0,0)
    return [[add(sub(w(i,j),w(i,k)),sub(w(h,k),w(h,j))) for j,k in b]for i,h in b]
for i,G in enumerate(parents,1):
    allJ=tuple(range(11)); bad=set();count=0
    eligible=tuple(j for j in allJ if G[j].bit_count()>=4)
    for mask in range(1<<10):
        if eliminated(info(G,mask,allJ)):continue
        count+=1
        for j in eligible:
            if not eliminated(info(G,mask,tuple(t for t in allJ if t!=j))):bad.add(j)
    assert (not count)==(i in CND),i
    assert sorted(bad)==expected[i-1].get('failed_deletions',[]),i
    if i in stable: assert not bad
    if i in single: assert bad=={single[i]}
    if i==48: assert bad=={2,3} and G[2]>>3&1 and G[3].bit_count()==4
assert 14==len(CND) and 11==len(stable) and 8==len(single)
print('3346 marked candidates -> 56 nonbipartite parents; 56 x 1024 adjacent-basis audit PASS')
print('Ordinary generic scopes:',len(CND),'CND,',len(stable),'all eligible stable,',len(single),'single exception, E48')
print('Remaining bespoke:',sorted(set(range(1,57))-CND-stable-set(single)-{48}))
subprocess.run([sys.executable,'-I','-B','-S',p/'check-bipartite-five-six-mixed.py'],check=True)
