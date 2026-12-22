from runpy import run_path
from pathlib import Path
v=run_path(str(Path(__file__).with_name('agg-screen.py')))
globals().update({k:v[k] for k in ('a','add','sub','eliminated','g','I','F','A','B','C','D','E','G','aggs','groups','row','cut')})
from itertools import combinations
from functools import lru_cache
from collections import Counter
from fractions import Fraction
from math import lcm
import json
bits=lambda m:tuple(i for i in I if m>>i&1)
mask=lambda L:sum(1<<i for i in L)
N={i:set(bits(g[i]))for i in I}
Ed=[(i,j)for i,j in combinations(I,2)if g[i]>>j&1]
es=[(1<<i)|(1<<j)for i,j in Ed]
assert list(groups)==[(1,-1,1,1,-1)]
sg=next(iter(groups));bad=groups[sg]
eligible=mask(row[4])
O=[o for o in range(F+1)if 2<=o.bit_count()<=4 and not o&~eligible and all((g[i]&~o).bit_count()>=4 for i in bits(o))]
def singleton_repair(o,r):
 if r.bit_count()!=1:return False
 i=r.bit_length()-1; J=[j for j in I if j!=i];color={}
 for h in J:
  if h in color:continue
  color[h]=0; comp=[h]
  for x in comp:
   for y in N[x]-{i}:
    if y not in color:color[y]=color[x]^1;comp.append(y)
    elif color[x]==color[y]:return False
  if len({color[j]for j in comp if o>>j&1})>1:return False
 return True
profiles=[]
for o in O:
 if o.bit_count()==2:profiles.append((o,o));continue
 r=o
 while r:
  profiles.append((o,r));r=(r-1)&o
print('initial',len(O),len(profiles))
profiles=sorted((o,r)for o,r in profiles if not singleton_repair(o,r));print('singleton',len(profiles))
def floors(H,o):
 return {(min(i,j),max(i,j))for i in bits(o)for j in bits(H[i]&~o)if (H[i]&~o).bit_count()==4}
@lru_cache(None)
def badform(H,f,common,m):
 J=bits(F^common);rr=J[-1]
 def c(i,j):
  return (2,0)if i==j else(0,0)if not H[i]>>j&1 else a if ((m>>i)^(m>>j))&1 else(-4,3)if (min(i,j),max(i,j))in f else (0,0)
 A=[[add(sub(c(i,j),c(i,rr)),sub(c(rr,rr),c(rr,j)))for j in J[:-1]]for i in J[:-1]]
 return not eliminated(A)
def charts(H,f,q,x,rows=False):
 o,r=q;p,s=x;common=o&p;J=bits(F^common);rr=J[-1];live=F^common
 for m0 in bad:
  for m in (m0,m0^F):
   if (o&~p)&m or (p&~o)&~m:continue
   for eta in (-1,1):
    if any(not (mask(L)&live&(m if k*eta>0 else F^m))for k,L in zip(sg,aggs)):continue
    if not badform(tuple(H),tuple(sorted(f)),common,m):continue
    if not rows:yield (m,eta);continue
    sign=lambda j:1 if m>>j&1 else -1
    def basis(fn):return tuple(fn(j)-fn(rr)for j in J[:-1])
    R=[basis(lambda k:1000*(j==k)*sign(j))for j in J]
    R.extend(basis(lambda j:1000*k*eta*(j in L))for k,L in zip(sg,aggs))
    for i in I:
     def coeff(j,upper):
      if i==j:return 2000
      if not(H[i]>>j&1):return 0
      return 586 if (sign(j)>0)==upper else 242*((min(i,j),max(i,j))in f)
     if not s>>i&1:R.append(basis(lambda j:coeff(j,True)))
     if not r>>i&1:R.append(basis(lambda j:-coeff(j,False)))
    R=sorted(set(t for t in R if any(t)))
    goal=basis(lambda k:-eta*(k in B))
    yield (m,eta),R,goal
@lru_cache(None)
def possible(q,x):
 if q==x:return True
 o,r=q;p,s=x
 if bool(r&~p)!=bool(s&~o):return False
 return any(True for _ in charts(g,floors(g,o)|floors(g,p),q,x))
def compat(q,x,ones):
 if q==x:return True
 o,r=q;p,s=x
 if not possible(*sorted((q,x))):return False
 if not r&~p and (o&p,r|s)not in ones:return False
 return True
# F=empty meaning no actual law has exactly four genuine live contacts
# at an omitted row. The alternative independent B4+star D--E3 trial gives
# inverse mass >7/2, hence only omission masks of size <=4 are allowed.
assert 3*Fraction(293,500)/2<1
state={s for s in profiles if not floors(g,s[0])}
assert len(state)==46
W={s:{e for e in es if not e&s[1] and e&s[0]!=e}for s in state}
records0,records1=json.loads(Path(__file__).with_name('f0-cert.json').read_bytes())
base=tuple(sorted(state));excluded0=set()
for q,x,records in records0:
 q,x=tuple(q),tuple(x)
 assert q in state and x in state and q<x and (q,x)not in excluded0 and not records
 excluded0.add((q,x))
 assert not any(True for _ in charts(g,set(),q,x,rows=True))
assert len(excluded0)==563
def compatible(q,x,ones):
 if q==x:return True
 o,r=q;p,s=x
 if bool(r&~p)!=bool(s&~o):return False
 if not r&~p and (o&p,r|s)not in ones:return False
 return tuple(sorted((q,x)))not in excluded0
while state:
 ns=set()
 for q in state:
  C0={t for t in state if compatible(q,t,state)}
  H=set().union(*(W[t]for t in C0))
  if all(sum(e&q[0]==1<<i for e in H if e>>i&1)>=4 for i in bits(q[0])):ns.add(q)
 if ns==state:break
 state=ns
 print('pruned',len(state),flush=True)
assert len(state)==27
avail={s:{t for t in state if compatible(s,t,state)}for s in state}
families=[];n=0
def visit(T,A):
 global n
 if T:
  n+=1
  OK=all((o&p,r|q)in T for (o,r),(p,q)in combinations(T,2)if not r&~p)
  H=set().union(*(W[t]for t in T))
  if OK and all(sum(e&o==1<<i for e in H if e>>i&1)>=4 for o,r in T for i in bits(o)):families.append(T)
 for j,s in enumerate(A):visit(T+(s,),tuple(t for t in A[j+1:]if t in avail[s]))
visit((),tuple(sorted(state)))
assert (n,len(families))==(53,24)
def familygraph(T):
 HE=set().union(*(W[t]for t in T));H=[sum(e^(1<<i)for e in HE if e>>i&1)for i in I]
 ff=set().union(*(floors(H,t[0])for t in T))
 return H,ff
seen=set();terms=rows=0
for j,records in records1:
 assert type(j)is int and 0<=j<len(families) and j not in seen;seen.add(j)
 T=families[j];q,x=T;H,ff=familygraph(T)
 source={m:(R,d)for m,R,d in charts(H,ff,q,x,rows=True)};covered=set()
 for m,den,cert in records:
  m=tuple(m);assert m in source and m not in covered;covered.add(m);R,d=source[m]
  assert type(den)is int and den>0
  assert len({i for i,c in cert})==len(cert)
  assert all(type(i)is int and type(c)is int and 0<=i<len(R) and c>0 for i,c in cert)
  assert all(sum(c*R[i][j]for i,c in cert)==den*b for j,b in enumerate(d))
  terms+=len(cert);rows+=1
 assert covered==set(source)
assert (len(seen),rows,terms)==(12,144,1056)
remaining=[T for j,T in enumerate(families)if j not in seen]
assert len(remaining)==12
# In the remaining families choose sole-paid law x.  The same-side
# deletion condition suffices even though the remaining graph need not
# be bipartite. Any negative principal direction can be centered by x,
# oriented nonnegative on all its omitted sites, and translated by x.
tests=0
for T in remaining:
 q,x=T
 assert q==(9,9)and x[1].bit_count()==1 and x[1]&mask(C)
 H,ff=familygraph(T)
 V=x[0]^x[1]
 bad0=[m for m in range(2048)if badform(tuple(H),tuple(sorted(ff)),x[1],m)]
 assert len(bad0)==32
 assert all(m&V in (0,V)for m in bad0)
 tests+=len(bad0)
assert tests==384
print("PASS F=empty: 46 initial, 563 strict pair exclusions, 27 profiles, 53 cliques, 24 families; 12 row-dual families (144 records, 1056 terms), 12 same-side singleton principal exclusions (384 bad-cut tests).")
