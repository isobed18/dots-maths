"""Exact local witness-family certificates for order-12 parents S90, S100, S105."""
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
def support_trim(g,row,with_floors=False,with_singletons=False):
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

    return trace,sorted(old),compatible,es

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
g=[914,1029,2826,1044,2057,3840,3840,3073,101,101,234,244]
I=list(range(12)); F=4095; E=EDGEF(g); es=[(1<<i)|(1<<j)for i,j in E]
canonical=run_path(str(root/"twelve-parents.py"))['parents']()
assert tuple(g)==canonical[79]
row=screen(g); [(sig,U)]=sig_groups(row)
assert row[6]==[2,5,6,8,9,11] and len(row[7])==32 and (sig,U)==(2816,[0,10])
row[5]=U; row[7]=[s for s in row[7] if signature(s,row[6])==sig]
tr,left,compat,es=support_trim(g,row,with_floors=True,with_singletons=True)
assert tr==[81,51,21] and len(left)==21
def all_same(m,O):return m&O==O or m&O==0
def pdrepair(O,R):
    J=[i for i in I if not R>>i&1]
    for m in row[7]:
        if all_same(m,O&~R):continue
        H=cut(g,m)
        if not eliminated(basis(H,J)):return False
    return True
left=[(o,r)for o,r in left if not (r.bit_count()==1 and pdrepair(o,r))]
assert len(left)==13
S=tuple(left); state=set(S)
W={s:{e for e in es if not (e&s[1]) and (e&s[0])!=e}for s in S}
avail={s:{t for t in S if compat(s,t,state)}for s in S}
def close(T):
    return all(bool(r&~p) or (o&p,r|q) in T for (o,r),(p,q) in combinations(T,2))
def okay(T):
 E0=set().union(*(W[s]for s in T))
 return all(sum(bool(e>>i&1 and e&o==1<<i)for e in E0)>=4 for o,r in T for i in I if o>>i&1)
def cliques(T, A):
 if T and close(T) and okay(T):yield tuple(T)
 for i,s in enumerate(A):
    yield from cliques(T+[s],[t for t in A[i+1:] if t in avail[s]])
def candgraph(T):
 L=set().union(*(W[s]for s in T))
 return [sum(1<<j for j in I if i!=j and ((1<<i)|(1<<j)) in L)for i in I]
def floor_eds(G,O):
 return {((1<<i)|(1<<j))for i in I if O>>i&1 and (G[i]&~O).bit_count()==4 for j in I if (G[i]&~O)>>j&1}
def form(G,m,J,floors):
 def c(i,j):
    if i==j:return (2,0)
    if not G[i]>>j&1:return (0,0)
    if ((m>>i)^(m>>j))&1:return (2,-1)
    return (-4,3) if ((1<<i)|(1<<j)) in floors else (0,0)
 z=J[-1]
 return [[add(sub(c(i,j),c(i,z)),sub(c(z,z),c(z,j)))for j in J[:-1]]for i in J[:-1]]
def canpair(G,s,t,floors):
 o,r=s;p,q=t;u=o&~p;v=p&~o;J=[i for i in I if not (o&p)>>i&1]
 for m in row[7]:
    if not (((m&u)==u and not m&v)or((m&v)==v and not m&u)):continue
    if not eliminated(form(G,m,J,floors)):return True
 return False
from collections import Counter
cnt=Counter(); remain=[]
for T in cliques([],list(S)):
 cnt['all']+=1
 G=candgraph(T)
 floors=set().union(*(floor_eds(G,o)for o,r in T))
 if not all(canpair(G,s,t,floors)for s,t in combinations(T,2)):
    cnt['eliminated']+=1;continue
 remain.append((T,G,floors))
assert cnt=={'all':48,'eliminated':8} and len(remain)==40
L=[(o,5) for o in (5,37,69,101)]
R=[(o,3072) for o in (3072,3328,3584,3840)]
double={tuple(sorted((l,r))) for l in L for r in R}
triple={tuple(sorted((l,(1025,1025),r))) for l in L for r in R}
singleton={tuple(sorted((l,(3073,1024)))) for l in L}|{tuple(sorted(((1029,1),r))) for r in R}
assert {T for T,G,f in remain}==double|triple|singleton
assert (len(double),len(triple),len(singleton))==(16,16,8)
p=[10,7,11,4,3,8,9,1,5,6,0,2]
assert len(set(p))==12
assert all(bool(g[i]>>j&1)==bool(g[p[i]]>>p[j]&1) for i in I for j in I)
print('PASS: 48 complete abstract families; 8 graph cuts eliminated; 16 double pairs, 16 triples and 8 sole-paid pairs')
