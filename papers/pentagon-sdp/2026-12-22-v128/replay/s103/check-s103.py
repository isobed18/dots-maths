# S103 witness-family exact pressure propagation; base methods imported from v127.
from runpy import run_path
from pathlib import Path
z=run_path(str(Path(__file__).resolve().with_name("screen.py")))
globals().update({k:z[k] for k in ("a","cut","basis","eliminated","add","sub","screen","lru_cache","EDGEF","signature","sig_groups","support_trim")})
from itertools import combinations
import json, sys
from pathlib import Path
from fractions import Fraction
from math import gcd,lcm
I=tuple(range(12)); F=(1<<12)-1
g=[1010,1029,2282,1812,2057,1029,1029,1029,2057,2057,2282,1812]
bits=lambda m:tuple(i for i in I if m>>i&1)
E=EDGEF(g); es=[(1<<i)|(1<<j) for i,j in E]
N={i:set(bits(g[i])) for i in I}
row=screen(g); assert sig_groups(row)==[(0,[0,3,11])]
assert row[6]==[2,10] and row[1]==100
row[5]=[0,3,11];row[7]=[s for s in row[7] if signature(s,row[6])==0]
trace,profiles,_=support_trim(g,row,with_floors=True,with_singletons=True)
assert trace==[84,82,19]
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
 if (o&p)&(1<<2|1<<10):return
 for m0 in row[7]:
  for m in (m0,m0^F):
   if (o&~p)&m or (p&~o)&~m:continue
   def c(i,j):return (2,0) if i==j else (0,0)if not(H[i]>>j&1) else a if ((m>>i)^(m>>j))&1 else(-4,3)if (min(i,j),max(i,j))in f else(0,0)
   A=[[add(sub(c(i,j),c(i,rr)),sub(c(rr,rr),c(rr,j)))for j in J[:-1]]for i in J[:-1]]
   if eliminated(A):continue
   R=[];sg=lambda j:1 if m>>j&1 else -1
   def basis(fn):return tuple(fn(j)-fn(rr)for j in J[:-1])
   for j in J:R.append(basis(lambda k:1000*(j==k)*sg(j)))
   goal=basis(lambda k:-sg(2)*(k==2))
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
visit((),tuple(sorted(state)))
assert (n,len(families))==(87,44)
print('Initial profile/family census',trace,n,len(families))

raw=json.loads(Path(__file__).with_name('family-cert.json').read_bytes());seen=set();terms=0;rows=0
for k,i,j,certs in raw:
 assert k not in seen and 0<=k<len(families);seen.add(k);T=families[k]
 assert 0<=i<j<len(T);H,f,_=graph(T)
 source={m:(R,d)for m,R,d in paircharts(H,f,T[i],T[j])};covered=set()
 for m,den,cert in certs:
  assert m in source and m not in covered;covered.add(m);R,d=source[m]
  assert type(den)is int and den>0
  assert len({i for i,c in cert})==len(cert)
  assert all(type(i)is int and type(c)is int and 0<=i<len(R) and c>0 for i,c in cert)
  assert all(sum(c*R[i][j]for i,c in cert)==den*b for j,b in enumerate(d))
  terms+=len(cert);rows+=1
 assert covered==set(source)
remaining=[T for k,T in enumerate(families)if k not in seen]
expected=[((13,1),(2056,2056)),((1033,1),(2056,2056)),((2053,1),(2056,2056)),((2056,2056),(3073,1))]
assert remaining==expected and len(seen)==40
print('PASS',len(seen),'families excluded',rows,'dual records',terms,'positive exact terms; survivors',remaining)

# Four survivors are the orbit of one witness family under twin swaps.
def transform(m,perm):return sum(1<<perm[i] for i in I if m>>i&1)
T=((13,1),(2056,2056))
orbit=set()
for Cswap,Dswap in ((False,False),(False,True),(True,False),(True,True)):
 perm=list(I)
 if Cswap:perm[2],perm[10]=10,2
 if Dswap:perm[3],perm[11]=11,3
 assert all(transform(g[i],perm)==g[perm[i]]for i in I)
 orbit.add(tuple(sorted((transform(o,perm),transform(r,perm))for o,r in T)))
assert orbit==set(remaining)
H,f,_=graph(T);J=bits(F^1);rr=J[-1]
assert {(i,j)for i,j in E if not H[i]>>j&1}=={(2,3)}
assert f=={(3,4),(3,8),(3,9),(3,10)}
def lower(m):
 def c(i,j):
  return (2,0) if i==j else (0,0) if not(H[i]>>j&1) else a if ((m>>i)^(m>>j))&1 else (-4,3) if (min(i,j),max(i,j))in f else (0,0)
 return [[add(sub(c(i,j),c(i,rr)),sub(c(rr,rr),c(rr,j)))for j in J[:-1]]for i in J[:-1]]
bad=[m for m in range(2048)if not eliminated(lower(m))]
assert bad==[1812,1813]
assert all(((1812>>i)^(1812>>j))&1 for i,j in E if H[i]>>j&1 and i and j)
# The analytic bank bound is 4(sqrt(2)-1)<1.658, while the physical cap <.586.
assert Fraction(2829,2000)**2>2
assert 4*(Fraction(2829,2000)-1)==Fraction(829,500)
assert Fraction(707,500)**2<2 and 2-Fraction(707,500)==Fraction(293,500)
# Input coefficients live on a bipartite cut. Negative products are minimized
# at coordinatewise-upper clipped vertices: 2 entries .586, 1 entry .486, 1 zero.
B=(1,5,6,7);cap=586;budget=1658
assert 2*cap<budget<3*cap
def pd(A):
 prev=1
 for i in range(len(A)):
  p=A[i][i]
  if p<=0:return False
  for j in range(i+1,len(A)):
   for k in range(j,len(A)):
    v,r=divmod(p*A[j][k]-A[j][i]*A[i][k],prev)
    assert r==0
    A[j][k]=A[k][j]=v
  prev=p
 return True
nv=0
for two in combinations(B,2):
 for h in B:
  if h in two:continue
  M=[[2000 if i==j else cap if H[i]>>j&1 else 0 for j in I]for i in I]
  for i in B:M[i][10]=M[10][i]=cap if i in two else budget-2*cap if i==h else 0
  A=[[M[i][j]-M[i][rr]-M[rr][j]+M[rr][rr]for j in J[:-1]]for i in J[:-1]]
  assert pd(A)
  nv+=1
assert nv==12
print("PASS final four symmetric families: A-deleted cut screen 2048 masks, 2 adverse representations, 12 rational clipped PD tangents")
