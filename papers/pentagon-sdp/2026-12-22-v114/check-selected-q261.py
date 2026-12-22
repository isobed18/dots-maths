#!/usr/bin/env python3
"""Exact final E10 q261 marked support atlas.
Place alongside unmodified v90 check-order.py and weighted-261-0.json.
"""
import hashlib, json, sys
from pathlib import Path
from runpy import run_path
from collections import Counter
src=Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).with_name('check-order.py')
dep=Path(sys.argv[2])if len(sys.argv)>2 else Path(__file__).with_name('weighted-261-0.json')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
assert hashlib.sha256(dep.read_bytes()).hexdigest()=='903c2256355123cd6c78c2521a95fad2b65501ab06783d4be2893a6b2e736b95'
z=run_path(str(src))
G,I,full,A,B,C,D,F,bs,mat,cut,pd=(z[k]for k in ('G','I','full','A','B','C','D','F','bs','mat','cut','pd'))
def typ(o):
 u=tuple((g&o).bit_count()for g in (A,B,C,D,F))
 return min(u,(u[2],u[1],u[0],u[4],u[3]))
prior={typ(o)for o in (34,98,106,146,178,242,404,773)}
N=[o for o in range(full+1)if 2<=o.bit_count()<=5 and typ(o) not in prior and all((G[i]&~o).bit_count()>=4 for i in bs(o))]
assert len(N)==52
_,_,_,ori,_,fail=z['orient']()
assert len(ori)==63 and len(fail)==6
forms=ori+fail+[f^full for f in fail]
def good(q,x,m):
 return not(((x&~q)&~m)or((q&~x)&m)or(q&x&m))
def outward(q,x,m):
 return bs(full^(q&x)),mat(m,x,q)

cases={}; reps={}
t=json.loads(dep.read_bytes())
W={(o,m):w for o,m,w,_ in t['closed']}
assert len(W)==34
retired={typ(o)for o in (5,9,148,260)}
for src in (0,2):
 q=261
 atlas={(o,m)for o in N if not(o&B)and typ(o) not in retired
        and not(o.bit_count()==2 and o&((1<<src)|2))
        for m in forms if good(q,o,m)}
 pd0=0; cases[src]=set(); rem=[]
 for o,m in sorted(atlas):
  J,M=outward(q,o,m)
  if pd(cut(M,J)):pd0+=1;continue
  cases[src].add((o,m))
  if (o,m) in W:
   w=W[o,m]
   assert len(w)==11 and all(type(v)is int and v>=0 for v in w)
   assert pd(cut([[(w[i]+w[j])*M[i][j]for j in I]for i in I],J))
  else:
   rem.append((o,m))
 assert len(cases[src])==24 and len(rem)==12
 reps[src]=rem
 print('mark',src,'raw/strict/weighted/remaining',len(atlas),pd0,len(cases[src])-len(rem),len(rem),flush=True)
assert cases[0]==cases[2] and reps[0]==reps[2]
rem=reps[0]
assert Counter(o for o,m in rem)=={144:4,1032:8}
assert {m for o,m in rem if o==144}=={242,250,1274,1266}
assert {m for o,m in rem if o==1032}=={1642,1640,1610,1578,1274,1258,1146,1130}
print('both A-B and C-B leave only the pure F/D banks:',rem)
