#!/usr/bin/env python3
"""Independent exact support cover for the E13 full-box argument."""
from fractions import Fraction as F
from itertools import permutations, product, combinations
from collections import Counter
from functools import cache
G=(242,1797,106,404,1545,1797,1797,1545,106,242,242)
V=tuple(range(len(G))); full=(1<<len(V))-1
A,B,C,D,L = (0,9,10),(1,5,6),(2,8),(3,),(4,7)
def mask(rs):return sum(1<<r for r in rs)
AA,BB,CC,DD,LL=map(mask,(A,B,C,D,L))
E=tuple((i,j)for i,j in combinations(V,2) if G[i]>>j&1)
bits=lambda s:tuple(i for i in V if s>>i&1)
def adjacent(groups):
 return [(x,y)for J in groups for x,y in zip(J,J[1:])]
def pform(R,J):
 P=lambda i,j:R[i][j]
 return [[P(a,c)+P(b,d)-P(a,d)-P(b,c)for c,d in J]for a,b in J]
def pd(R):
 M=[r[:]for r in R];p=1
 for i in range(len(M)):
  d=M[i][i]
  if d<=0:return False
  for j in range(i+1,len(M)):
   for k in range(j,len(M)):
    a,m=divmod(d*M[k][j]-M[i][j]*M[k][i],p)
    assert not m
    M[k][j]=M[j][k]=a
  p=d
 return True
def solve(A,b):
 P=[list(map(F,r))+[F(t)]for r,t in zip(A,b)];n=len(A)
 for i in range(n):
  k=next(j for j in range(i,n)if P[j][i]);P[i],P[k]=P[k],P[i]
  d=P[i][i];P[i]=[z/d for z in P[i]]
  for j in range(n):
   if i==j:continue
   d=P[j][i];P[j]=[u-d*v for u,v in zip(P[j],P[i])]
 return [t[-1]for t in P]
def opt(R,J):
 d=[F(0)]*len(V);d[B[0]]=1;d[A[0]]=-1
 t=solve(pform(R,J),[R[y][B[0]]-R[x][B[0]]-R[y][A[0]]+R[x][A[0]]for x,y in J])
 for (x,y),u in zip(J,t):d[x]+=u;d[y]-=u
 return d,sum(d[i]*R[i][j]*d[j]for i in V for j in V)
def cmat(s,fl=0):
 R=[[0]*len(V)for _ in V]
 for i in V:R[i][i]=1000
 for i,j in E:
  v=293 if (s>>i^s>>j)&1 else (121 if (fl>>i|fl>>j)&1 else 0)
  R[i][j]=R[j][i]=v
 return R
def orientation():
 cutPD=adjacent((V,));B_PD=adjacent((B,bits(full^BB)))
 groups=(BB,AA,AA|CC,AA|CC|DD)
 out=[];raw=[];group=Counter()
 for s in range(1<<(len(V)-1)):
  M=cmat(s)
  if pd(pform(M,cutPD)):continue
  for l in groups:assert pd(pform(M,adjacent((bits(l),bits(full^l)))))
  z,m=opt(M,B_PD)
  assert m<=0 and sum(z)==0 and sum(z[i]for i in B)==1
  sign=tuple(sum(z[i]for i in bits(l))>0 for l in groups)
  assert all(sum(z[i]for i in bits(l))!=0 for l in groups)
  group[sign]+=1
  forced={i:z[i]>=0 for i in V if pd(pform(M,adjacent((bits(full^(1<<i)),))))}
  for i,p in forced.items():assert z[i]!=0
  for w in (s,full^s):
   if not(w&BB)or (w&AA)==AA:continue
   raw.append(w)
   if all(bool(w>>i&1)==p for i,p in forced.items()):out.append(w)
 assert group=={(True,False,False,False):90} and len(out)==90
 print('oriented sign masks:',len(out))
 return sorted(out),group
def aut():
 S=[]
 def f(p,k,m):
  if k==len(V):
   S.append(tuple(p));return
  for j in V:
   if (m>>j&1)or G[j].bit_count()!=G[k].bit_count():continue
   if any((G[k]>>i^G[j]>>v)&1 for i,v in enumerate(p)):continue
   f(p+[j],k+1,m|1<<j)
 f([],0,0)
 return S
@cache
def mp(m,p):return sum(1<<p[i]for i in bits(m))
@cache
def notpd(s,common,floor):return not pd(pform(cmat(s,floor),adjacent((bits(full^common),))))
def supp():
 return [o for o in range(full+1)if o.bit_count()>=2 and all((G[i]&~o).bit_count()>=4 for i in bits(o))]

S,group=orientation()
P=aut()
keep=[p for p in P if mp(AA,p)==AA and mp(BB,p)==BB]
assert len(P)==288 and len(keep)==144
assert all(sorted(mp(s,p) for s in S)==S for p in keep)
supports=supp()
old=[o for o in supports if o&AA!=AA]
late=[q for q in supports if q&BB!=BB]
orbit=lambda o:min(mp(o,p) for p in keep)
reps=sorted({orbit(q) for q in late})
floor4=sum(1<<i for i in V if G[i].bit_count()==4)
good={}; rows18=[]
for q in reps:
    valid=[]
    for o in old:
        z=o&q; up=o&~q; down=q&~o; floor=(o|q)&floor4
        for s in S:
            if s&z or s&up!=up or s&down:continue
            if notpd(s,z,floor):valid.append((o,s))
    good[q]=len(valid)
    if q==18: rows18=valid
assert (len(supports),len(old),len(late),len(reps))==(93,88,88,26)
assert sorted(q for q in reps if not good[q])==[34,42,50,146,178]
assert len(rows18)==33 and {s for o,s in rows18}=={232}
assert not (232&G[1])
# Each row in this ledger is paired with a proved, not merely screened, sector.
ledger={
 'v30':(3,11,20,148,276,404),'q10 supplement':(10,),'q18 section':(18,),
 'v32':(144,),'v33':(5,),'v34':(9,),'v36':(260,),'v38':(261,),
 'v43':(517,),'v52':(521,),'v55':(773,),'v57':(513,),
 'v59':(1537,),'v60':(1541,),'v61':(1797,),'q1545 theorem':(1545,)
}
flat=sum(ledger.values(),())
assert len(flat)==len(set(flat))==21
assert set(flat)=={q for q in reps if good[q]}
print('terminal representatives:',reps)
print('omitted for lack of a predecessor:',sorted(q for q in reps if not good[q]))
print('certified ledger:',sorted(flat))
print('q18:',len(rows18),'prior cut rows with mask',rows18[0][1])
