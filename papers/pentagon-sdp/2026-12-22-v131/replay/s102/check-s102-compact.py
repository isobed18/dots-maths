# S102 witness-family exact pressure propagation; base methods imported from v127.
from runpy import run_path
from pathlib import Path
z=run_path(str(Path(__file__).resolve().with_name("screen.py")))
globals().update({k:z[k] for k in ("a","cut","basis","eliminated","add","sub","screen","lru_cache","EDGEF","signature","sig_groups","support_trim")})
from itertools import combinations, permutations
import json, sys
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
I=tuple(range(12)); F=(1<<12)-1
g=[1010,1029,2282,788,3081,1029,1029,1029,3081,3081,1010,788]
bits=lambda m:tuple(i for i in I if m>>i&1)
E=EDGEF(g); es=[(1<<i)|(1<<j) for i,j in E]
N={i:set(bits(g[i])) for i in I}
row=screen(g); assert sig_groups(row)==[(0,[2,3,4,8,9,11])]
assert row[6]==[0,10] and row[1]==174
row[5]=[2,3,4,8,9,11];row[7]=[s for s in row[7] if signature(s,row[6])==0]
trace,profiles,_=support_trim(g,row,with_floors=True,with_singletons=True)
assert trace==[92,87]
state=set(profiles)
W={s:{e for e in es if not (e&s[1]) and (e&s[0])!=e}for s in state}
def graph(T):
 hedges=set().union(*(W[s]for s in T))
 H=[sum(e^(1<<i)for e in hedges if e>>i&1)for i in I]
 f=set()
 for o,r in T:
  for i in bits(o):
   neighbors=[j for j in bits(H[i])if not o>>j&1]
   if len(neighbors)==4:f.update((min(i,j),max(i,j))for j in neighbors)
 return H,f,hedges
def paircharts(H,f,q,x):
 o,r=q;p,s=x; J=bits(F^(o&p));rr=J[-1]
 if (o&p)&(1<<0|1<<10):return
 for m0 in row[7]:
  for m in (m0,m0^F):
   if (o&~p)&m or (p&~o)&~m:continue
   def c(i,j):return (2,0) if i==j else (0,0)if not(H[i]>>j&1) else a if ((m>>i)^(m>>j))&1 else(-4,3)if (min(i,j),max(i,j))in f else(0,0)
   A=[[add(sub(c(i,j),c(i,rr)),sub(c(rr,rr),c(rr,j)))for j in J[:-1]]for i in J[:-1]]
   if eliminated(A):continue
   R=[];sg=lambda j:1 if m>>j&1 else -1
   def basis(fn):return tuple(fn(j)-fn(rr)for j in J[:-1])
   for j in J:R.append(basis(lambda k:1000*(j==k)*sg(j)))
   goal=basis(lambda k:-sg(0)*(k==0))
   for i in I:
    def coeff(j,upper):
     if i==j:return 2000
     if not(H[i]>>j&1):return 0
     return 586 if (sg(j)>0)==upper else 242*((min(i,j),max(i,j))in f)
    if not s>>i&1:R.append(basis(lambda j:coeff(j,True)))
    if not r>>i&1:R.append(basis(lambda j:-coeff(j,False)))
   R=sorted(set(t for t in R if any(t)))
   yield m,R,goal
@lru_cache(None)
def loosepair(q,x):
 if q==x:return True
 o,r=q;p,s=x
 if bool(r&~p)!=bool(s&~o):return False
 if not r&~p and (o&p,r|s)not in state:return False
 f={(min(i,j),max(i,j))for O in (o,p)for i in bits(O)for j in N[i]-set(bits(O))if len(N[i]-set(bits(O)))==4}
 return any(True for _ in paircharts(g,f,q,x))
avail={s:{t for t in profiles if loosepair(*sorted((s,t)))}for s in profiles}
def verify(T):
 if any(t not in avail[s]for s,t in combinations(T,2)):return False
 if any((o&p,r|q) not in T for (o,r),(p,q)in combinations(T,2)if not r&~p):return False
 E0=set().union(*(W[s]for s in T))
 return all(sum(e&o==1<<i for e in E0 if e>>i&1)>=4 for o,r in T for i in bits(o))
families=[];n=0
def visit(T,A):
 global n
 if T:
  n+=1
  if verify(T):families.append(T)
 for j,s in enumerate(A):
  visit(T+(s,),tuple(t for t in A[j+1:] if t in avail[s]))
assert len(state)==87
visit((),tuple(sorted(state)))
assert (n,len(families))==(188671,82493)
print('Initial profile/family census',trace,n,len(families))


# Each complete hypothetical family induces one compulsory-floor pattern
# and an upper graph. Every proposed family happens to witness every genuine edge.
from collections import defaultdict
groups=defaultdict(list)
for T in families:
 H,f,hedges=graph(T)
 assert tuple(H)==tuple(g) and set(hedges)==set(es)
 groups[tuple(sorted(f))].append(T)
assert len(groups)==16
records=json.loads(Path(__file__).with_name('pair-cert-compact.json').read_bytes())
P=[]
def transform(m,p):return sum(1<<p[i]for i in I if m>>i&1)
for A in ((0,10),(10,0)):
 for D in ((3,11),(11,3)):
  for E0 in permutations((4,8,9)):
   p=list(I)
   for i,j in zip((0,10,3,11,4,8,9),A+D+E0):p[i]=j
   assert all(transform(g[i],p)==g[p[i]] for i in I)
   P.append(tuple(p))
assert len(P)==24
certified=set();base=set();rows=terms=0
for f,q,x,certs in records:
 f=tuple(map(tuple,f));q=tuple(q);x=tuple(x)
 assert f in groups and q in state and x in state and q<x and (f,q,x)not in base
 base.add((f,q,x))
 source={m:(R,d)for m,R,d in paircharts(g,set(f),q,x)}
 covered=set()
 for m,den,cert in certs:
  assert m in source and m not in covered;covered.add(m);R,d=source[m]
  assert type(den)is int and den>0
  assert len({i for i,c in cert})==len(cert)
  assert all(type(i)is int and type(c)is int and 0<=i<len(R) and c>0 for i,c in cert)
  assert all(sum(c*R[i][j]for i,c in cert)==den*b for j,b in enumerate(d))
  terms+=len(cert);rows+=1
 assert covered==set(source)
 for p in P:
  f1=tuple(sorted((min(p[i],p[j]),max(p[i],p[j]))for i,j in f))
  q1,x1=sorted((tuple(transform(m,p)for m in q),tuple(transform(m,p)for m in x)))
  certified.add((f1,q1,x1))
assert all(any((f,q,x)in certified for q,x in combinations(T,2))for f,Ts in groups.items()for T in Ts)
print('PASS',len(groups),'floor patterns,',len(families),'families excluded;',len(base),'verified orbit representatives and',len(certified),'pair/floor instances,',rows,'exact dual records,',terms,'positive integer terms.')
