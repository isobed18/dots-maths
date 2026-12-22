"""Finite necessary sign/residual census for the E7 ordinary SDP proof."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product
from importlib import import_module

q=import_module('eleven-cut-screen')
d=import_module('check-eleven-tangent-inertia')
G=(242,773,1034,276,1545,1793,1793,1793,234,242,244)
I=tuple(range(11)); E=1<<len(I); ALL=E-1
def mask(*ids):return sum(1<<i for i in ids)
def sites(m):return tuple(i for i in I if (m>>i)&1)
U=mask(0,8,9,10); V=mask(5,6,7); S=mask(1,4)
O=[o for o in range(E) if o.bit_count()>=2 and
   all((G[i]&~o).bit_count()>=4 for i in sites(o))]
B={s:q.cut(G,s) for s in range(E//2)}
B={s:H for s,H in B.items() if not q.eliminated(q.basis(H,I))}
assert len(O)==39 and len(B)==50

@lru_cache(None)
def badface(s,o):
    return not q.eliminated(q.basis(B[s],[i for i in I if not ((o>>i)&1)]))

def compatible(o,p):
    X,Y,Z=o&~p,p&~o,o&p
    return any((((s&X)==X and (s&Y)==0) or ((s&Y)==Y and (s&X)==0))
               and badface(s,Z) for s in B)

assert [o for o in O if compatible(o,o)]==[S]
adj={o:{p for p in O if p!=o and compatible(o,p)} for o in O}
def cliques(prev,rest):
    if prev:yield prev
    for i,o in enumerate(rest):
        yield from cliques(prev+(o,),[p for p in rest[i+1:] if p in adj[o]])

def choices(o):
    return [o] if o.bit_count()==2 else [g for g in range(1,E) if g&o==g]
protected={o:{i for i in sites(o)
    if all(len({(s>>j)&1 for j in sites(o) if i!=j})<=1
           for s in B if badface(s,1<<i))} for o in O}

def omitted_pair_ok(o,p,R):
    g,h=R[o],R[p]
    lhs=bool(g&~p);rhs=bool(h&~o)
    return lhs==rhs and (lhs or R.get(o&p)==(g|h))

@lru_cache(None)
def witness_edges(o,g):
    return tuple(sum(1<<j for j in I if G[i]>>j&1 and not
                     ((g>>i&1) or (g>>j&1) or ((o>>i&1) and (o>>j&1))))
                 for i in I)

stats=Counter(); families=[]
for L in cliques((),O):
    stats['masks']+=1
    for Lg in product(*(choices(o) for o in L)):
        stats['res choices']+=1
        R=dict(zip(L,Lg))
        if not all(omitted_pair_ok(o,p,R) for o,p in combinations(L,2)):continue
        stats['pair and average']+=1
        F=[0]*len(I)
        for o,g in R.items():
            for i,v in enumerate(witness_edges(o,g)):F[i]|=v
        if any((F[i]&~o).bit_count()<4 for o in L for i in sites(o)):continue
        stats['local trim']+=1
        if any(g.bit_count()==1 and sites(g)[0] in protected[o] for o,g in R.items()):continue
        families.append(tuple(R.items()))
assert (stats['masks'],stats['res choices'],stats['pair and average'],stats['local trim'],len(families))==(2495,74399,49823,20586,8316)

_,outer,flip=d.graph_data(G)
assert set(outer)==set(B)|{s^ALL for s in B}
comp={}
for s in sorted(flip):
    if s in comp:continue
    index=len(set(comp.values()));comp[s]=index;Q=[s]
    while Q:
        t=Q.pop()
        for i in flip[t]:
            u=t^(1<<i)
            if u not in comp:comp[u]=index;Q.append(u)
assert set(comp.values())=={0,1} and all(comp[s^ALL]!=comp[s] for s in comp)

@lru_cache(None)
def pair_dirs(o,p):
    X,Y,Z=o&~p,p&~o,o&p
    return {comp[t] for s in B if badface(s,Z) for t in (s,s^ALL)
            if t&X==0 and t&Y==Y}

@lru_cache(None)
def triple_branch(x,y,z,g,side,small):
    Z=x&y&z
    if small:
        neg=x;pos=y&z&~x
        strict=(x&~y)|pos
    else:
        pos=y;neg=x&z&~y
        strict=(y&~x)|neg
    for s in B:
        if not badface(s,Z):continue
        for t in (s,s^ALL):
            if comp[t]!=side or t&neg!=0 or t&pos!=pos:continue
            if 0<(t&g)<g:return True
            if not g&strict and badface(s,Z|g):return True
    return False

def orders(T):
    n=len(T)
    timed={(i,j):pair_dirs(T[i][0],T[j][0])
           for i,j in combinations(range(n),2) if T[i][1]&~T[j][0]}
    for perm in permutations(range(n)):
        pos=tuple(perm.index(i) for i in range(n))
        if any((0 if pos[i]>pos[j] else 1) not in v for (i,j),v in timed.items()):continue
        ok=True
        for z in range(n):
            for x,y in combinations((i for i in range(n) if i!=z),2):
                if not all(tuple(sorted(k)) in timed for k in ((x,y),(x,z),(y,z))):continue
                Oi,Gz=T[z]
                if min(pos[x],pos[y])<pos[z]<max(pos[x],pos[y]):
                    small=large=True
                else:
                    small=abs(pos[x]-pos[z])<abs(pos[y]-pos[z])
                    large=not small
                if small and triple_branch(T[x][0],T[y][0],Oi,Gz,0 if pos[x]>pos[z] else 1,True):continue
                if large and triple_branch(T[x][0],T[y][0],Oi,Gz,0 if pos[y]<pos[z] else 1,False):continue
                ok=False;break
            if not ok:break
        if ok:return True
    return False

survivors={T for T in families if orders(T)}
expect=set()
for n in (2,3):
    for vv in combinations(sites(V),n):
        p=mask(*vv)
        for k in range(2,n+1):
            for r in combinations(vv,k):
                g=mask(*r)
                for z in (0,mask(1),mask(4)):
                    expect.add(tuple(sorted(((S,S),(p|z,g)))))
assert survivors==expect and len(expect)==21
print('PASS E7 all-law census',dict(sorted(stats.items())),len(families),len(survivors))
