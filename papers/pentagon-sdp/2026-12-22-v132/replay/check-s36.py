"""Exact full independent-physical original-capacity comparison for S36."""
from pathlib import Path
from runpy import run_path
root=Path(__file__).resolve().parent
z=run_path(str(root/"eleven-cut-screen.py"))
a,cut,basis,eliminated,add,sub=(z[k] for k in
  ("a","cut","basis","eliminated","add","sub"))
def screen(g):
    I=list(range(12)); eligible=[i for i in I if g[i].bit_count()>=4]
    bad=[]; fail=[[]for _ in I]
    for s in range(2048):
        H=cut(g,s)
        if eliminated(basis(H,I)):continue
        bad.append(s)
        for i in I:
            if not eliminated(basis(H,[j for j in I if j!=i])):
                fail[i].append(s)
    u=[i for i in eligible if fail[i]]; stable=[i for i in I if not fail[i]]
    return [None,len(bad),None,None,eligible,u,stable,bad,None,fail]

from functools import lru_cache
from itertools import combinations
EDGEF=lambda g: [(i,j)for i,j in combinations(range(len(g)),2)if g[i]>>j&1]
def support_trim(g,row,with_floors=False,with_singletons=False,with_family=False):
    n=len(g);I=tuple(range(n)); F=(1<<n)-1
    U=sum(1<<i for i in row[5]);eligible=sum(1<<i for i in row[4])
    assert U and row[6]
    masks=[o for o in range(F+1) if o.bit_count()>=2 and not o&~eligible
        and all((g[i]&~o).bit_count()>=4 for i in I if o>>i&1)]
    old=set()
    for o in masks:
        if o.bit_count()==2:
            if o&U:old.add((o,o))
        else:
            r=o
            while r:
                if r&U:old.add((o,r))
                r=(r-1)&o
    E=EDGEF(g); es=[(1<<i)|(1<<j) for i,j in E]
    bad=tuple(row[7]); Z={m:cut(g,m)for m in bad}

    hs=sum(1<<i for i in row[6])
    d4=sum(1<<i for i in I if g[i].bit_count()==4)
    @lru_cache(None)
    def floored(m,live,f):
        J=[i for i in I if live>>i&1]
        if len(J)<2:return False
        H=Z[m]
        def coeff(i,j):
            if i==j:return (2,0)
            if H[i]>>j&1:return a
            return (-4,3) if (g[i]>>j&1 and f&((1<<i)|(1<<j))) else (0,0)
        r=J[-1]
        A=[[add(sub(coeff(i,j),coeff(i,r)),sub(coeff(r,r),coeff(r,j)))
            for j in J[:-1]]for i in J[:-1]]
        return not eliminated(A)
    @lru_cache(None)
    def pair_conf(o,p):
        u=o&~p;v=p&~o;d=o&p
        force=u|v|hs
        if force&d:return False
        f=(o|p)&d4 if with_floors else 0
        for m in bad:
            if not (((m&u)==u and not m&v)or((m&v)==v and not m&u)):continue
            J=F^d
            if force&~J:continue
            if floored(m,J,f):return True
        return False
    def compatible(s,t,ones):
        o,r=s;p,q=t
        if s==t:return True
        if bool(r&~p)!=bool(q&~o):return False
        if not r&~p and (o&p,r|q) not in ones:return False
        return pair_conf(*sorted((o,p)))

    @lru_cache(None)
    def singleton_repair(o,r):
        if r.bit_count()!=1:return False
        i=r.bit_length()-1
        J=[j for j in I if j!=i]
        rest=o&~r
        if all((m&rest in (0,rest)) or eliminated(basis(Z[m],J)) for m in bad):return True
        color={}
        bfs_ok=True
        for h in J:
            if h in color:continue
            color[h]=0; comp=[h]
            for x in comp:
                for y in J:
                    if not g[x]>>y&1:continue
                    if y not in color:color[y]=color[x]^1;comp.append(y)
                    elif color[x]==color[y]:bfs_ok=False
            if len({color[j]for j in comp if o>>j&1})>1:bfs_ok=False
        if bfs_ok:return True
        return False
    initial=sorted(old)
    if with_singletons:old={s for s in old if not singleton_repair(*s)}
    trace=[len(initial),len(old)] if len(initial)!=len(old) else [len(old)]
    while old:
        witnesses=[[t for t in old if not e&t[1] and e&t[0]!=e]for e in es]
        new=set()
        for s in sorted(old):
            o,r=s; counts=[0]*n
            for (i,j),e,W in zip(E,es,witnesses):
                if e&o in (1<<i,1<<j) and W and any(compatible(s,t,old) for t in W):
                    counts[i]+=1;counts[j]+=1
            if all(counts[i]>=4 for i in I if o>>i&1):new.add(s)
        if new==old:break
        old=new
        trace.append(len(old))

    def search_family(choices):
        S=tuple(sorted(choices)); state=set(S)
        W={s:{e for e in es if not (e&s[1]) and (e&s[0])!=e}for s in S}
        avail={s:{t for t in S if compatible(s,t,state)}for s in S}
        def projection(o, Ws):
            N={i:{e for e in Ws if e>>i&1 and e&o==1<<i}for i in I if o>>i&1}
            return N
        def canon(T):
            T=set(T)
            while True:
                if any(t not in avail[s] for s,t in combinations(T,2)):return None
                nn=set(T)
                for (o,r),(p,q) in combinations(T,2):
                    if not r&~p:nn.add((o&p,r|q))
                if not nn<=state:return None
                if nn==T:return tuple(sorted(T))
                T=nn
        seen=set(); good=[]
        def visit(T):
            T=canon(T)
            if T is None or T in seen:return
            seen.add(T)
            E0=set().union(*(W[s]for s in T))
            A=state.intersection(*(avail[s]for s in T))
            E1=set().union(*(W[s]for s in A))
            for o,r in T:
                for i,Fi in projection(o,E1).items():
                    if len(Fi)<4:return
            if all(len(Fi)>=4 for o,r in T for Fi in projection(o,E0).values()):
                good.append(T)
            for s in sorted(A-set(T)):visit(T+(s,))
        for s in S:visit((s,))
        print("families",len(good),"seen",len(seen),"forced",set.intersection(*(set(g)for g in good)) if good else None)
        from collections import Counter
        print("sizes",Counter(len(g)for g in good))
        globals()["GOOD"]=good
        return (),len(seen)
    return trace, sorted(old), search_family(old) if with_family else (None,-1)

def signature(s,A):
    h=A[0]
    return sum((((s>>h)^(s>>i))&1)<<i for i in A[1:])
def sig_groups(row):
    active=row[5];stable=row[6];assert stable
    by={}
    for i in active:
        for s in row[9][i]:
            q=signature(s,stable)
            by.setdefault(q,set()).add(i)
    if not by:return []
    return [(q,sorted(z))for q,z in sorted(by.items())]
def linked(g,U):
    return len(U)<=1 or (len(U)==2 and (g[U[0]]>>U[1]&1) and min(g[i].bit_count() for i in U)==4)



def allowed(family):
 H=[0]*N
 for i,j in E:
   e=(1<<i)|(1<<j)
   if any(not e&R and e&O!=e for O,R in family): H[i]|=1<<j;H[j]|=1<<i
 return H
def family_cuts(family):
 H=allowed(family)
 floors=set()
 for O,R in family:
  for i in range(N):
   if O>>i&1:
    live=H[i]&~O
    if live.bit_count()<4:return 'impossible',[]
    if live.bit_count()==4:
     for j in range(N):
      if live>>j&1:floors.add(tuple(sorted((i,j))))
 def raw(m,i,j):
  if i==j:return (2,0)
  if not H[i]>>j&1:return (0,0)
  if (m>>i^m>>j)&1:return a
  if tuple(sorted((i,j))) in floors:return (-4,3)
  return (0,0)
 def bad(m,l):
  rr=l[-1]
  A=[[add(sub(raw(m,i,j),raw(m,i,rr)),sub(raw(m,rr,rr),raw(m,rr,j)))for j in l[:-1]]for i in l[:-1]]
  return not eliminated(A)
 cases=[]
 for s,t in combinations(family,2):
  O,R=s;P,Q=t;u=O&~P;v=P&~O;d=O&P
  J=[i for i in range(N) if not d>>i&1]
  C=[]
  for m in BADMASKS:
   if not (((m&u)==u and not m&v)or((m&v)==v and not m&u)):continue
   if bad(m,J):C.append(m)
  cases.append((s,t,C))
 return H,floors,cases

def rows(H,floors,s,t,m):
 O,R=s;P,Q=t;d=O&P
 sg=[1 if m>>i&1 else -1 for i in range(N)]
 B=[]
 for i in range(N):
  L=[0]*N;U=[0]*N;L[i]=U[i]=1000
  for j in range(N):
   if not H[i]>>j&1:continue
   l=121 if tuple(sorted((i,j))) in floors else 0
   L[j]=l if sg[j]>0 else 293
   U[j]=293 if sg[j]>0 else l
  if not Q>>i&1:B.append([-x for x in L])
  if not R>>i&1:B.append(U)
 for i in range(N):
  vv=[0]*N;vv[i]=sg[i];B.append(vv)
  if d>>i&1:B.append([-x for x in vv])
 B.extend([[1]*N,[-1]*N])
 target=[0]*N;target[11]=-sg[11]
 return B,target




from fractions import Fraction as Fr
from math import lcm
from itertools import combinations
N=12
A=Fr(293,500);DEL=2-3*A
def mc_rows(H,floors,s,t,mask,independent):
 O,R=s;P,Q=t;E=[(i,j)for i,j in combinations(range(N),2)if H[i]>>j&1];K=len(E);L=24+5*K
 assert all(not H[i]&sum(1<<j for j in independent) for i in independent)
 bounds=[(Fr(0),Fr(0)if o>>i&1 else Fr(1,2))for o in (O,P)for i in range(N)]+[(DEL if e in floors else Fr(0),A)for e in E]+[(Fr(0),A/2)]*(4*K)
 B=[]
 def row(items,rhs,eq=False):
  v=[Fr(0)]*(L+1)
  for j,w in items.items():v[j]+=w
  v[-1]=Fr(rhs)
  den=lcm(*(x.denominator for x in v));w=tuple(int(x*den)for x in v)
  B.append(w)
  if eq:B.append(tuple(-x for x in w))
 for h,(i,j)in enumerate(E):
  k=24+h
  for which,off in enumerate([0,N]):
   for kk,v in enumerate([i,j]):
    p=24+K+4*h+which*2+kk
    lo,hi=bounds[off+v];l,u=bounds[k]
    row({p:-1,off+v:l,k:lo},lo*l)
    row({p:-1,off+v:u,k:hi},hi*u)
    row({p:1,off+v:-l,k:-hi},-hi*l)
    row({p:1,off+v:-u,k:-lo},-lo*u)
  for kk,v in enumerate([i,j]):
   qp=24+K+4*h+kk;xp=qp+2
   sg=1 if mask>>v&1 else -1;l,u=bounds[k]
   row({qp:sg,xp:-sg,N+v:l*sg,v:-l*sg},0)
   row({xp:sg,qp:-sg,N+v:-u*sg,v:u*sg},0)
 for i in range(N):
  sg=1 if mask>>i&1 else -1
  row({i:sg,N+i:-sg},0)
 for which,(Om,Rm)in enumerate([s,t]):
  off=N*which
  for i in range(N):
   v={off+i:-2}
   for h,(j,k)in enumerate(E):
    if i in (j,k):
     kk=0 if i==k else 1
     v[24+K+4*h+which*2+kk]=-1
   row(v,-1,eq=not Rm>>i&1)
   if Om>>i&1:
    neigh=[j for j in range(N)if H[i]>>j&1 and not Om>>j&1]
    row({off+j:-1 for j in neigh},-Fr(1707,1000))
    row({24+h:-1 for h,e in enumerate(E)if i in e and (e[0]in neigh or e[1]in neigh)},-2)
 row({i:1 if i<N else -1 for i in range(2*N)},0,True)
 row({i:-1 for i in range(N)},-Fr(len(independent),2))
 for i,(lo,hi)in enumerate(bounds):row({i:-1},-lo);row({i:1},hi)
 return B

import json,gzip
N=12;F=(1<<12)-1
canonical=run_path(str(root/"twelve-parents.py"))['parents']()
i,g,anchors,records=json.loads(gzip.decompress((root/"mc-family-36.json.gz").read_bytes()))
assert i==36 and tuple(g)==canonical[i-1]
assert g==[402,1541,2314,1556,2057,3328,3328,3073,613,2314,234,756]
r=screen(g);E=EDGEF(g)
assert r[6]==anchors==[2,3,8,9,11]
groups=sig_groups(r)
assert groups==[(2312,[0,1,10])]
assert len(records)==len(groups) and [(q,U) for q,U,*_ in records]==groups
total=terms=family_count=mc_total=mc_terms=0
assert 2>(2-Fr(293,500))**2 and 2>(2*Fr(1707,1000)-2)**2
for sig,U,trace,visited,record in records:
 R=r[:];R[5]=U;R[7]=[m for m in r[7] if signature(m,r[6])==sig];BADMASKS=R[7]
 GOOD=[]
 tt,left,res=support_trim(g,R,with_floors=True,with_singletons=True,with_family=True)
 assert tt==trace==[78,70] and len(left)==70 and res==((),1405) and visited==1405
 assert len(GOOD)==len(record)==42
 assert {tuple(map(tuple,x[0]))for x in record}==set(GOOD)
 for rec in record:
  assert len(rec) in (4,5) and (len(rec)==4 or rec[4]=="mc")
  profiles,first,second,certs=rec[:4]
  family=tuple(map(tuple,profiles));family_count+=1
  HFC=family_cuts(family)
  if HFC[0]=="impossible":
   assert first is None and second is None and not certs;continue
  H,floors,cases=HFC
  s,t=tuple(first),tuple(second)
  assert (s,t) in tuple(combinations(family,2))
  ms=next(M for ss,tt,M in cases if (ss,tt)==(s,t))
  O,Rs=s;P,Q=t;u=O&~P;v=P&~O
  need={m for m0 in ms for m in (m0,F^m0) if m&u==u and not m&v}
  assert len(certs)==len(need) and {x[0]for x in certs}==need
  for m,D,entries in certs:
   if len(rec)==5:
    B=mc_rows(H,floors,s,t,m,[2,4,5,6,7,9])
    T=[0]*(len(B[0])-1)+[-1]
   else:
    B,_=rows(H,floors,s,t,m);T=[0]*N;h=r[6][0];T[h]=-1 if m>>h&1 else 1
   assert isinstance(D,int) and D>0
   assert all(isinstance(j,int) and 0<=j<len(B) and isinstance(c,int) and c>0 for j,c in entries)
   assert len({j for j,c in entries})==len(entries)
   assert [sum(c*B[j][k]for j,c in entries)for k in range(len(T))]==[D*x for x in T]
   if len(rec)==5:mc_total+=1;mc_terms+=len(entries)
   else:total+=1;terms+=len(entries)
assert family_count==42 and total==182 and terms==1986 and mc_total==30 and mc_terms==2534
print("PASS S36: 42 exact complete family exclusions, 182 signed row duals, 30 joint-law product duals,",terms,"row multipliers and",mc_terms,"product multipliers")
