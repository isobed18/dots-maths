#!/usr/bin/env python3
"""Exact E10 q5 selected marked support atlas through v112.
Place alongside unmodified v90 check-order.py and weighted-5-0.json.
"""
import hashlib, json, sys
from pathlib import Path
from runpy import run_path
from collections import Counter
src=Path(sys.argv[1])if len(sys.argv)>1 else Path(__file__).with_name('check-order.py')
dep=Path(sys.argv[2])if len(sys.argv)>2 else Path(__file__).with_name('weighted-5-0.json')
assert hashlib.sha256(src.read_bytes()).hexdigest()=='7667e7cba6b2ec122908afe05b0710633825170ad2b2e3ec2f031b1e6141d298'
assert hashlib.sha256(dep.read_bytes()).hexdigest()=='1bf29c6880c857f843a3f9f5b22861f4cd098bb55bf4feb2052be2d466bc8a85'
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
atlas={(o,m)for o in N if not(o&B) and not(o.bit_count()==2 and o&3) for m in forms if good(5,o,m)}
assert len(atlas)==232
nonpd=set()
for o,m in atlas:
 J,M=outward(5,o,m)
 if not pd(cut(M,J)):nonpd.add((o,m))
assert len(nonpd)==83
t=json.loads(dep.read_bytes()); closed=set()
for o,m,W,_ in t['closed']:
 assert (o,m)in nonpd and (o,m)not in closed and len(W)==11 and all(type(w)is int and w>=0 for w in W)
 J,M=outward(5,o,m)
 assert pd(cut([[(W[i]+W[j])*M[i][j]for j in I]for i in I],J))
 closed.add((o,m))
assert len(closed)==39 and nonpd-closed==set(map(tuple,t['open']))
alive={(o,m)for o,m in nonpd-closed if typ(o)not in {typ(9),typ(260)}}
assert Counter(o for o,m in alive)=={144:8,1032:8,400:4,1544:4,148:1,1033:1}
print('q5 marked: 232 raw; 149 plain PD;39 weighted PD;18 v105/v111;26 remaining')
assert typ(148)==typ(400)==typ(1033)==typ(1544)
last={(o,m)for o,m in alive if typ(o)!=typ(148)}
assert Counter(o for o,m in last)=={144:8,1032:8} and len(alive-last)==10
print('v112 removes 10; pure F2 and D2, 8 charts each')

# Order-free upgrade: after all other selected closures, only q261 can
# be a selected non-SPN law. Test the original q5 law's four possible
# omitted pairs as its earlier/equal-B companion.
pair={}
for o in (5,257,516,768):
 n=0
 for m in forms:
  if not good(261,o,m):continue
  J,M=outward(261,o,m)
  assert pd(cut(M,J)),(o,m)
  n+=1
 pair[o]=n
assert pair=={5:43,257:43,516:6,768:6}
print('q261 later, q5 earlier exact pair strict:',pair)
