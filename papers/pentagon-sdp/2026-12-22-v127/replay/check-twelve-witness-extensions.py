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
        seen=set()
        def visit(T):
            T=canon(T)
            if T is None or T in seen:return None
            seen.add(T)
            E0=set().union(*(W[s]for s in T))
            A=state.intersection(*(avail[s]for s in T))
            E1=set().union(*(W[s]for s in A))
            jobs=[]
            for o,r in T:
                for i,Fi in projection(o,E1).items():
                    if len(Fi)<4:return None
                    if len(Fi&E0)<4:
                        jobs.append({s for s in A if W[s]&(Fi-E0)})
            if not jobs:return T
            choices=min(jobs,key=len)
            for s in sorted(choices):
                ans=visit(T+(s,))
                if ans:return ans
            return None
        for s in S:
            out=visit((s,))
            if out:return out,len(seen)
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

fixtures=[[90,[914,3077,394,1556,2057,3840,2944,1093,101,105,170,114]],[100,[1010,5,3306,788,3081,5,5,5,3081,3081,788,788]],[105,[1010,1029,2538,1556,2057,1029,1029,1029,1029,2057,2538,1556]]]
expected={
 90:(898,[3,11],[179,0],None,-1),
 100:(784,[0,2],[47,39,1,0],None,-1),
 105:(0,[0,3,11],[16,14,11],(),49),
}
for i,g in fixtures:
    row=screen(g)
    sig,U,to,good,n=expected[i]
    assert row[6] and sig_groups(row)==[(sig,U)]
    row[5]=U
    row[7]=[s for s in row[7] if signature(s,row[6])==sig]
    trace,left,(family,visits)=support_trim(g,row,with_floors=i==90,
                                with_singletons=i!=90,with_family=i==105)
    assert trace==to and family==good and visits==n
    if i!=105:assert not left
    print("PASS",i,"signature",sig,"traces",trace,"family search visited",visits)
