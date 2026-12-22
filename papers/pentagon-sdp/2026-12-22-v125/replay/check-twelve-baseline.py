"""Census and exact original-capacity certificates for 57 of 147 order-12 parents."""
from pathlib import Path
from runpy import run_path
from hashlib import sha256
root=Path(__file__).resolve().parent
c=run_path(str(root/"twelve-parents.py"))
z=run_path(str(root/"eleven-cut-screen.py"))
a,cut,basis,eliminated,sgn,divide,sub,mul=(z[k] for k in
  ("a","cut","basis","eliminated","sgn","divide","sub","mul"))

from collections import Counter
from json import dumps
def pos_int(M):
    n=len(M);prev=1
    for j in range(n-1):
        p=M[j][j]
        if p<=0:return False
        for i in range(j+1,n):
            x=M[i][j]
            for k in range(i,n):
                u,r=divmod(p*M[i][k]-x*M[j][k],prev)
                assert not r
                M[i][k]=M[k][i]=u
        prev=p
    return M[-1][-1]>0
def basis_out(H,I):
    r=I[-1]
    return [[1000*(1+(u==v))+293*((H[u]>>v&1)-(H[u]>>r&1)-(H[r]>>v&1))
        for v in I[:-1]]for u in I[:-1]]
def semidef(A):
    n=len(A);prev=(1,0)
    for j in range(n):
        p=A[j][j];sg=sgn(p)
        if sg<0:return False
        if sg==0:
            if any(A[j][k]!=(0,0) for k in range(j+1,n)):return False
            continue
        for i in range(j+1,n):
            for k in range(i,n):
                u=divide(sub(mul(p,A[i][k]),mul(A[i][j],A[j][k])),prev)
                A[i][k]=A[k][i]=u
        prev=p
    return True
def screen(g):
    I=list(range(len(g))); eligible=[i for i in I if g[i].bit_count()>=4]
    bad=[]; neg=[]; fail=[[]for _ in I];outs=0
    for s in range(1<<(len(g)-1)):
        H=cut(g,s)
        if pos_int(basis_out(H,I)):continue
        outs+=1
        if eliminated(basis(H,I)):continue
        bad.append(s)
        if not semidef(basis(H,I)):neg.append(s)
        for i in I:
            if not eliminated(basis(H,[j for j in I if j!=i])):
                fail[i].append(s)
    u=[i for i in eligible if fail[i]]; stable=[i for i in I if not fail[i]]
    typ=('CND_STRICT' if not bad else 'CND_WEAK' if not neg else
         'STABLE' if not u else 'ONE' if len(u)==1 and stable else 'RESIDUAL')
    return [typ,len(bad),len(neg),outs,eligible,u,stable,bad,neg,fail]

from functools import lru_cache
from itertools import combinations
EDGEF=lambda g: [(i,j)for i,j in combinations(range(len(g)),2)if g[i]>>j&1]
def support_trim(g,row,with_pairs=True):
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
    @lru_cache(None)
    def restricted(o):
        if not o:return bad
        J=[i for i in I if not o>>i&1]
        if len(J)<2:return ()
        return tuple(m for m in bad if not eliminated(basis(Z[m],J)))
    @lru_cache(None)
    def pair_conf(o,p):
        a=o&~p;b=p&~o
        return any(((m&a)==a and not m&b)or((m&b)==b and not m&a)
                   for m in restricted(o&p))
    def compatible(s,t,ones):
        o,r=s;p,q=t
        if s==t:return True
        if not with_pairs:return True
        if bool(r&~p)!=bool(q&~o):return False
        if not r&~p and (o&p,r|q) not in ones:return False
        return pair_conf(*sorted((o,p)))
    trace=[len(old)]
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
    return trace, sorted(old)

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

G=c['parents']()
strict={1,2,8,25,29,66,67,129,130,138,139,140}
weak={26,31}
stable={28,34,37,73,74,76,79,81,89,95,101,117,119,127,141}
one={69:3,78:2,94:2,116:0,122:10,128:5,132:3,135:2,137:0}
coupled={4:[0,7],75:[2,3],84:[5,11],104:[2,3],106:[2,11],133:[2,3]}
prop={44:[0,[2,4,11],[45,1,0]],47:[0,[1,3],[14,1,0]],68:[3584,[0,2],[14,0]],
      107:[0,[2,11],[37,0]],125:[0,[3,5],[19,0]],126:[0,[3,5],[19,0]],
      131:[0,[2,3],[37,0]],134:[0,[0,3],[21,0]],136:[0,[0,3],[7,0]]}
base=strict|weak|stable|set(one)|set(coupled)
assert len(base)==44 and len(base|set(prop))==53
seen=Counter()
for i,g in enumerate(G,1):
    row=screen(g)
    t=row[0]; seen[t]+=1
    if t!="RESIDUAL":
        assert i in ({"CND_STRICT":strict,"CND_WEAK":weak,"STABLE":stable,"ONE":set(one)}[t])
        if t=="STABLE":assert row[6] and not row[5]
        if t=="ONE":assert row[5]==[one[i]] and row[6]
    if i in coupled:
        assert t=="RESIDUAL" and row[5]==coupled[i] and row[6] and linked(g,row[5])
    if i in prop:
        assert t=="RESIDUAL" and row[6]
        sig,U,trace=prop[i]
        assert sig_groups(row)==[(sig,U)]
        rr=row[:];rr[5]=U;rr[7]=[s for s in row[7] if signature(s,row[6])==sig]
        tt,left=support_trim(g,rr)
        assert tt==trace and not left
        print("Exact retained-witness parent",i,trace,flush=True)
assert seen=={"CND_STRICT":12,"CND_WEAK":2,"STABLE":15,"ONE":9,"RESIDUAL":103}
# These older four-regular graphs are not silently promoted to larger angle boxes.
four_regular=[[114,645,3082,788,3081,897,1665,2146,3112,106,340,404],[114,1541,2186,788,3081,1409,1409,612,2152,2186,114,788],[114,1541,2186,788,3081,3201,1793,804,2248,202,114,308],[338,645,3082,788,3081,1856,2209,1346,169,2090,180,596],[338,645,3082,788,3081,3392,673,1346,169,2122,180,564],[338,1541,2186,788,3081,1856,2209,1348,169,2090,178,596],[338,1541,2186,788,3081,3840,2689,1348,169,106,178,116],[402,1541,2186,788,3081,1920,3456,101,105,2090,114,596]]
crosswalk=[[1,[[1,8],[2,5],[3,7],[9,11]],22,[2,1,0,5,11,7,3,8,10,9,4,6],[[1,10],[0,7],[5,8],[9,6]]],[2,[[1,8],[4,7]],3,[0,1,2,3,4,5,6,11,8,7,9,10],[[1,8],[4,11]]],[3,[[1,8],[2,6],[3,5],[4,7],[9,11]],20,[4,0,1,2,3,11,10,8,5,6,7,9],[[0,5],[1,10],[2,11],[3,8],[6,9]]],[4,[[3,6],[8,11]],6,[4,0,1,2,3,5,10,6,11,7,9,8],[[2,10],[11,8]]],[5,[[1,5],[2,6],[7,11],[9,10]],22,[2,1,0,4,11,8,7,9,3,10,5,6],[[1,8],[0,7],[9,6],[10,5]]],[6,[[2,5],[3,6],[7,9],[8,11]],22,[2,11,5,8,3,0,1,10,7,6,4,9],[[5,0],[8,1],[10,6],[7,9]]],[7,[],26,[0,1,2,3,4,5,6,7,8,9,10,11],[]],[8,[],31,[0,4,10,6,8,2,9,1,7,11,3,5],[]]]
for H,(_,additions,p,perm,added_in_parent) in zip(four_regular,crosswalk):
    F=H[:]
    add=[(i,j)for i,j in combinations(range(12),2)if not H[i]>>j&1 and not H[i]&H[j]]
    assert sorted(map(tuple,additions))==add and len(set(x for e in add for x in e))==2*len(add)
    for i,j in add:F[i]|=1<<j;F[j]|=1<<i
    assert sorted(perm)==list(range(12))
    assert all((F[i]>>j&1)==(G[p-1][perm[i]]>>perm[j]&1) for i,j in combinations(range(12),2))
    assert [[perm[i],perm[j]]for i,j in add]==added_in_parent
print("PASS: 57/147 ordinary parents = 44 generic + nine witness + four bipartite")
