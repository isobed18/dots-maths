from fractions import Fraction as Q
from itertools import product
from collections import Counter
A,B,C,D,F=(0,9,10),(1,5,6),(2,8),(3,),(4,7)
P=(A,B,C,D,F);E=sorted(tuple(sorted((i,j)))for k,g in enumerate(P)for i in g for j in P[(k+1)%5])
I=[i for i in range(11)if i not in(6,10)];J={i:6 if i in B else 10 for i in I}
S=10**6;Amax=586000;delta=242000;a=Q(293,500);H0=2*(4*a-2)/(a*a);H1=2*(1-a)/(a*a)
def test(M):
 H=[[M[i][j]-M[i][J[j]]-M[J[i]][j]+M[J[i]][J[j]]for j in I]for i in I];o=1
 for k in range(9):
  p=H[k][k]
  if p<=0:return False
  for i in range(k+1,9):
   for j in range(i,9):
    v,r=divmod(p*H[j][i]-H[j][k]*H[i][k],o);assert r==0
    H[i][j]=H[j][i]=v
  o=p
 return True

from itertools import combinations
from pathlib import Path
from hashlib import sha256
import json,sys
AF=[(i,j) for i,j in E if (i in A and j in F) or (i in F and j in A)]
cap=2003518
assert H0*10**6<cap
outer={((),0,530000,s) for s in [406,436,438,468,470,500]}
outer.add(((500000,),0,430000,500))
seen=set();forms=0;patched=0
def vertices():
 for u in range(7):
  rem=cap-u*Amax
  if rem<0:break
  for a in combinations(range(6),u):
   row=[Amax if i in a else 0 for i in range(6)]
   yield row
   if 0<rem<Amax:
    for j in range(6):
     if j not in a:
      v=row[:];v[j]=rem;yield v
for k in range(4):
 for shelves in product(((0,500000),(500000,689000)),repeat=k):
  if tuple(sorted(shelves))!=shelves:continue
  t=(H0-Q((3+k)*delta,S)-Q(998,1000)*Q(sum(z[0] for z in shelves),S))/H1
  if t<0:continue
  t=-((-t.numerator*1000)//t.denominator)*1000
  bad=[]
  for ds in product(*shelves):
   sr=dict(zip(A,ds));sc=dict(zip(B,ds));ng={tuple(sorted((i,j))):n for i,j,n in zip(A,B,ds)}
   for df in A[:k]+A[k:k+1]:
    for T in (0,t):
     for s in range(1024):
      M=[[2*S*(i==j)for j in range(11)]for i in range(11)]
      cr=lambda i,j:(s>>i^s>>j)&1
      for i,j in E:
       ar=i if i in sr else j if j in sr else -1
       bc=i if i in sc else j if j in sc else -1
       w=Amax if cr(i,j) else delta+414*T//1000 if 3 in(i,j) else -ng[i,j] if(i,j)in ng else delta+499*sr[ar]//1000 if ar>=0 else delta+414*sc[bc]//1000 if bc>=0 else 0
       M[i][j]=M[j][i]=w
      if not cr(df,3):M[df][3]=M[3][df]=-T
      forms+=1
      if not test(M):
       z=(ds,df,T,s);assert z in outer and z not in seen,z
       seen.add(z)
       assert all(cr(i,j) for i,j in AF)
       for w in vertices():
        patched+=1
        for (i,j),v in zip(AF,w):M[i][j]=M[j][i]=v
        assert test(M),(z,w)
  print('matching',k,'shelves',shelves,'D cap',t, flush=True)

assert seen==outer and patched==714
print('Uncapped lower corner tests:',forms,'AF-patched corner vertices:',patched)
if len(sys.argv)>1:
 raw=Path(sys.argv[1]).read_bytes()
 assert sha256(raw).hexdigest()=='9c507d7a3f49ce66252e525bda2fb931e382256f0e86c80110d4d6d4dac97668'
 counts=Counter()
 for r,o,h,s,W,X,Y,*_ in json.loads(raw):
  if o!=106 or not h&8:continue
  if any(not v and not o>>j&1 for j,v in enumerate(X[1])):continue
  if any(not v and not 1537>>j&1 for j,v in enumerate(Y[1])):continue
  if bool(r&~o)!=bool(h&~1537):continue
  counts[r]+=1
 assert counts=={1:12,513:12,1537:12}
 print('36 O106 D-positive outward atlas rows:',sorted(counts.items()))

