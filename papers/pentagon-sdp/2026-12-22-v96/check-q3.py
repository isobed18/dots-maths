"""E16 terminal q3: strict B1 witness signs and scalar contradiction."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from runpy import run_path
from collections import Counter
p=Path(__file__).with_name('order-base.py')
assert sha256(p.read_bytes()).hexdigest()=='f1ee9637ed22459c1d2905dddbef083f34b16aeda89f1c203feab5d3ededbba0'
z=run_path(str(p));G,agg,sg,ori,sup=z['main'](16)
I=z['I'];full=z['FULL'];bits=z['bits'];wall=z['wall'];pd=z['pd']
q,b,B,C=3,2,226,1796; counts=Counter(); masks=set(); supports=set()
for x in sup:
 for m in ori:
  cm=x&q
  if (x&~q)&~m or (q&~x)&m or cm&m: continue
  if not all(k&~cm&(m if s>0 else m^full) for k,s in zip(agg,sg)): continue
  counts['compatible']+=1
  H=[[1000*(i==j) for j in I] for i in I]
  def f(i,j,o):return (o>>i&1) and not(o>>j&1) and (G[i]&~o).bit_count()==4
  for i in I:
   for j in range(i+1,11):
    if G[i]>>j&1:
     H[i][j]=H[j][i]=293 if ((m>>i)^(m>>j))&1 else 121 if any(f(i,j,o) or f(j,i,o) for o in (x,q)) else 0
  if pd(wall(H,(bits(full^cm),))):continue
  counts['nonPD']+=1
  if not(m&C) or x.bit_count()==2 and x&b:continue
  counts['filtered']+=1;masks.add(m);supports.add(x)
  assert (m&B&~q)==(B&~q) and (m&C).bit_count()==1
assert counts=={'compatible':704,'nonPD':664,'filtered':376} and (len(masks),len(supports))==(16,54)
a=F(293,500);delta=2-3*a;c=a*a/2;beta=3*c;g=2-2*a*a
J=2-c-c*c/g;L=2-a*a/J
assert min(g,J,L)>0
m1=2-a*a/L;m2=delta-a*a*c*beta/(g*J*L)
assert (m1,m2)==(F(485599475138354853,268248177803500000),F(63017924554801853,268248177803500000)) and min(m1,m2)>0
print('E16 q3 exact',counts,'masks',len(masks),'supports',len(supports),'strict gaps',m1,m2)
