from runpy import run_path
from pathlib import Path
v=run_path(str(Path(__file__).with_name('agg-screen.py')))
globals().update({k:v[k] for k in ('a','add','sub','eliminated','g','I','F','A','B','C','D','E','G','aggs','groups','row','cut')})
from itertools import combinations
from functools import lru_cache
from collections import Counter
from fractions import Fraction
import json,gzip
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

from itertools import permutations
P=[]
for b in permutations(B):
 for c in permutations(C):
  p=list(I)
  for i,j in zip(B+C,b+c):p[i]=j
  assert all(sum(1<<p[j]for j in bits(g[i]))==g[p[i]]for i in I)
  P.append(tuple(p))
def fperm(f,p):return tuple(sorted((min(p[i],p[j]),max(p[i],p[j]))for i,j in f))
f0={s:frozenset(floors(g,s[0]))for s in profiles}
U={frozenset()}
for f in set(f0.values()):U|={q|f for q in U}
U=sorted({min(fperm(f,p)for p in P)for f in U if not any(i==0 or j==0 for i,j in f)},key=lambda f:(len(f),f))
print('B-full floor pattern orbits',len(U),[(len(f),f)for f in U],flush=True)

# In a minimum trim in which every minimizing law fills B, no original
# four-contact pattern has an A--B edge (any omitted B has precisely
# four live neighbors A+C, including A). Conversely an A--B floor
# can only arise from omitted B, since A has seven neighbors all live
# whenever A is omitted (A omission rules out all B omissions).
assert len(U)==8 and U[0]==()
# f=0 handled separately by check-f0.py.
from collections import defaultdict
W={s:{e for e in es if not e&s[1] and e&s[0]!=e}for s in profiles}
records=json.loads(gzip.decompress(Path(__file__).with_name('Bfull-compact.json.gz').read_bytes()))
byf=defaultdict(set);terms=count=0;verified=set()
P0=[]
for pp in permutations(C):
 p=list(I)
 for i,j in zip(C,pp):p[i]=j
 assert all(sum(1<<p[j]for j in bits(g[i]))==g[p[i]]for i in I)
 P0.append(tuple(p))
def tr(m,p):return sum(1<<p[i]for i in I if m>>i&1)
for f,q,x,recs in records:
 f=tuple(map(tuple,f));q=tuple(q);x=tuple(x)
 assert f in U[1:] and q<x and q in f0 and x in f0 and f0[q]<=set(f) and f0[x]<=set(f)
 assert (f,q,x)not in verified;verified.add((f,q,x))
 # This pair must be excluded on every compatible signed chart.
 source={m:(R,d)for m,R,d in charts(g,set(f),q,x,rows=True)}
 covered=set()
 for m,den,cert in recs:
  m=tuple(m);assert m in source and m not in covered;covered.add(m);R,d=source[m]
  assert type(den)is int and den>0
  assert len({i for i,c in cert})==len(cert)
  assert all(type(i)is int and type(c)is int and 0<=i<len(R) and c>0 for i,c in cert)
  assert all(sum(c*R[i][j]for i,c in cert)==den*b for j,b in enumerate(d))
  count+=1;terms+=len(cert)
 assert covered==set(source)
 for p in P0:
  if fperm(f,p)!=f:continue
  q1,x1=sorted((tuple(tr(m,p)for m in q),tuple(tr(m,p)for m in x)))
  byf[f].add((q1,x1))
print('validated',len(verified),'orbit reps,',sum(len(v)for v in byf.values()),'pair exclusions',count,'exact records',terms,'positive multipliers',flush=True)
assert set(byf)==set(U[1:])
for k,f in enumerate(U[1:],1):
 ff=set(f);state={s for s in profiles if f0[s]<=ff}
 Fmask={1<<i|1<<j for i,j in f}
 trace=[len(state)]
 while state:
  new=set()
  for s in state:
   def compatible(t):
    if t==s:return True
    o,r=s;p,q=t
    if bool(r&~p)!=bool(q&~o):return False
    if not r&~p and (o&p,r|q)not in state:return False
    return tuple(sorted((s,t)))not in byf[f]
   C0={t for t in state if compatible(t)}
   # Each actual family containing s must witness all forced edges,
   # supply every member of the global floor pattern, and give >=4 live
   # retained neighbors for each omitted site.
   if not ff<=set().union(*(f0[t]for t in C0)):continue
   H=set().union(*(W[t]for t in C0))
   if not Fmask<=H:continue
   if not all(sum(e&s[0]==1<<i for e in H if e>>i&1)>=4 for i in bits(s[0])):continue
   new.add(s)
  if new==state:break
  state=new;trace.append(len(state))
 print('pattern',k,len(f),trace,flush=True)
 assert not state
print('PASS all seven nonempty B-full floor-pattern orbits; use check-f0.py for the remaining empty orbit')
