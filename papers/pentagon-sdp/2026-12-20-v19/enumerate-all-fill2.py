"""E12 low bridge with all minimizing laws filling site 2.
Reconstruct the integer starting boxes for the all-fill-2 comparison.
Two-omission signatures already have the full residual set under non-SPN.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations, product

G=(242,773,1162,788,1033,1793,1793,773,234,234,116)

# Exact positive-definiteness tests, at the true and rational outer caps.
a=(2,-1)
def add(x,y): return (x[0]+y[0],x[1]+y[1])
def sub(x,y): return (x[0]-y[0],x[1]-y[1])
def mul(x,y): return (x[0]*y[0]+2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def norm(x): return x[0]**2-2*x[1]**2
def divide(x,y):
    z=mul(x,(y[0],-y[1])); q=norm(y)
    p0,r0=divmod(z[0],q);p1,r1=divmod(z[1],q)
    assert not r0 and not r1
    return p0,p1
def sgn(x):
    m,n=x
    if m>=0 and n>=0: return int(bool(m or n))
    if m<=0 and n<=0: return -1
    return 1 if ((m*m>2*n*n)==(m>0)) else -1

def basis(H,sites):
    ix=sites[-1]
    return [[add((2+2*(u==v),0),mul(a,((H[u]>>v&1)-(H[u]>>ix&1)-(H[ix]>>v&1),0)))
             for v in sites[:-1]] for u in sites[:-1]]

def q_pd(M):
    n=len(M); prev=(1,0)
    for j in range(n-1):
        p=M[j][j]
        if sgn(p)<=0: return False
        for i in range(j+1,n):
            for k in range(i,n):
                u=divide(sub(mul(p,M[i][k]),mul(M[i][j],M[j][k])),prev)
                M[i][k]=M[k][i]=u
            # Row j retains the coefficients for backward substitution.
        prev=p
    return sgn(M[-1][-1])>0

def cut(g,s):
    allbits=(1<<len(g))-1
    return tuple(v&(allbits^s if s>>i&1 else s) for i,v in enumerate(g))


N=11
SIGN_ALL=(1<<N)-1
SLICES=8
SCALE=500*SLICES
CAPINT=293
def int_pd(A):
    n=len(A)
    prev=1
    for j in range(n-1):
        p=A[j][j]
        if p<=0:return False
        for i in range(j+1,n):
            for k in range(i,n):
                q,r=divmod(p*A[i][k]-A[i][j]*A[j][k],prev)
                assert not r
                A[i][k]=A[k][i]=q
        prev=p
    return A[-1][-1]>0

def tangent(M,j=None):
    inds=[i for i in I if i!=j]
    r=inds.pop()
    return [[M[u][v]-M[u][r]-M[r][v]+M[r][r] for v in inds] for u in inds]

def graph_data(g):
    E=tuple((i,j) for i,j in combinations(I,2) if g[i]>>j&1)
    def cut(s):
        v=[(s>>i&1)^(s>>j&1) for i,j in E]
        M=[[2*SCALE*(i==j) for j in I] for i in I]
        for (i,j),w in zip(E,v):
            M[i][j]=M[j][i]=CAPINT*SLICES*w
        return v,M
    bad={}
    for s in range(1<<(N-1)):
        v,M=cut(s)
        if not int_pd(tangent(M)):
            bad[s]=bad[s^SIGN_ALL]=v,M
    adj={s:tuple(i for i in I
                 if s^(1<<i) in bad and not int_pd(tangent(M,i)))
         for s,(v,M) in bad.items()}
    return E,bad,adj


# Combinatorial and Lorentz screens, followed by genuine coefficient contraction.
I=tuple(range(11)); E=1<<len(I); ALL=E-1
def sites(m):return tuple(i for i in I if (m>>i)&1)
O=[o for o in range(E) if o.bit_count()>=2 and
   not (o&(1<<2)) and all((G[i]&~o).bit_count()>=4 for i in sites(o))]
B={s:cut(G,s) for s in range(E//2)}
B={s:H for s,H in B.items() if not q_pd(basis(H,I))}
print("masks,cuts",len(O),len(B))

@lru_cache(None)
def badface(s,o):
    return not q_pd(basis(B[s],[i for i in I if not ((o>>i)&1)]))

def compatible(o,p):
    X,Y,Z=o&~p,p&~o,o&p
    return any((((s&X)==X and (s&Y)==0) or ((s&Y)==Y and (s&X)==0))
               and badface(s,Z) for s in B)

repeat=[o for o in O if compatible(o,o)]; print("repeat",repeat);assert all(o.bit_count()==2 for o in repeat)
adj={o:{p for p in O if p!=o and compatible(o,p)} for o in O}
def cliques(prev,rest):
    if prev:yield prev
    for i,o in enumerate(rest):
        yield from cliques(prev+(o,),[p for p in rest[i+1:] if p in adj[o]])

def choices(o):
    return [o] if o.bit_count()==2 else [g for g in range(1,E) if g&o==g]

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
        families.append(tuple(R.items()))
assert stats=={"masks":22835,"res choices":2781827,"pair and average":546244,"local trim":405731}
print("stats",stats)
_,out,flips=graph_data(G)
assert set(out)==set(B)|{s^ALL for s in B}
assert (len(out),sum(map(len,flips.values()))//2)==(78,146)
unseen=set(out); comps=[]
while unseen:
    s=min(unseen); unseen.remove(s); queue=[s]
    for t in queue:
        for i in flips[t]:
            v=t^(1<<i)
            if v in unseen:unseen.remove(v);queue.append(v)
    assert not any((t^ALL) in queue for t in queue)
    comps.append(len(queue))
assert comps==[39,39]


D=10000; DD=D*D; CAP=5858
ED=tuple((i,j) for i,j in combinations(I,2) if G[i]>>j&1)
N=len(ED);ID={pair:k for k,pair in enumerate(ED)}
ROWS=tuple(tuple((j,ID[tuple(sorted((i,j)))]) for j in I if G[i]>>j&1) for i in I)
assert 0<2*D-CAP and (2*D-CAP)**2<2*D**2
def contract(T,rounds=8):
    good=[0]*11
    for o,g in T:
        for i,v in enumerate(witness_edges(o,g)):good[i]|=v
    UB=[CAP if good[i]>>j&1 else 0 for i,j in ED]
    UB[ID[2,7]]=min(UB[ID[2,7]],2500)
    LB=[0]*N
    UZ=[[0 if o>>i&1 else D//2 for i in I] for o,g in T]
    LZ=[[0]*11 for _ in T]
    for rr in range(rounds):
        prev=tuple(UB),tuple(LB),tuple(map(tuple,UZ)),tuple(map(tuple,LZ))
        for a,(o,g) in enumerate(T):
            z=UZ[a];w=LZ[a]
            for i in I:
                eq=not(g>>i&1)
                up=2*D*z[i];low=2*D*w[i]
                ts=[]
                for j,k in ROWS[i]:
                    v,u=UB[k]*z[j],LB[k]*w[j]
                    up+=v;low+=u
                    ts.append((j,k,v,u))
                if up<DD or (eq and low>DD):return None
                w[i]=max(w[i],(DD-(up-2*D*z[i]))//(2*D))
                if eq:z[i]=min(z[i],(DD-sum(u for _,_,_,u in ts)+2*D-1)//(2*D))
                if w[i]>z[i]:return None
                for j,k,v,u in ts:
                    if v>0:
                        need=DD-(up-v)
                        if need>0:
                            if not z[j] or not UB[k]:return None
                            LB[k]=max(LB[k],need//z[j])
                            w[j]=max(w[j],need//UB[k])
                    if eq:
                        spend=DD-(low-u)
                        if w[j]:UB[k]=min(UB[k],(spend+w[j]-1)//w[j])
                        if LB[k]:z[j]=min(z[j],(spend+LB[k]-1)//LB[k])
                    if LB[k]>UB[k] or w[j]>z[j]:return None
        if prev==(tuple(UB),tuple(LB),tuple(map(tuple,UZ)),tuple(map(tuple,LZ))):break
    return (LB,UB,LZ,UZ)
import json
from collections import Counter
live=[(T,z) for T in families if (z:=contract(T)) is not None]
assert len(live)==18739
print("live",len(live),Counter(len(T) for T,_ in live),Counter(o for T,_ in live for o,g in T),flush=True)
with open("live-box.json","w") as f:json.dump(live,f)
