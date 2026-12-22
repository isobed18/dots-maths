from itertools import combinations, product
G=(242,773,1034,276,1545,1793,1793,1793,234,242,244)
N=11
S=1<<N
assert all(((G[i]>>j)&1)==((G[j]>>i)&1) for i in range(N) for j in range(N))
def intersection(s,i,j):
    return (G[i]>>j&1) and ((s>>i ^ s>>j)&1)
def field_m(s,i,j):
    return ((2,0) if i==j else (2,-1) if intersection(s,i,j) else (0,0))
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def minus(a,b):return (a[0]-b[0],a[1]-b[1])
def times(a,b):return(a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    det=b[0]*b[0]-2*b[1]*b[1]
    x,y=times(a,(b[0],-b[1]))
    assert x%det==y%det==0
    return (x//det,y//det)
def positive(a):
    u,v=a
    if u>=0 and v>=0:return u>0 or v>0
    if u<=0 and v<=0:return False
    return u*u>2*v*v if u>0 else 2*v*v>u*u
def pd_field(s,skip=0):
    X=[i for i in range(N) if not skip>>i&1];E=list(zip(X,X[1:]))
    A=[[plus(minus(field_m(s,i,j),field_m(s,i,k)),minus(field_m(s,h,k),field_m(s,h,j))) for j,k in E] for i,h in E]
    prev=(1,0)
    for k in range(len(E)):
        cur=A[k][k]
        if not positive(cur):return False
        for i in range(k+1,len(E)):
            for j in range(i,len(E)):
                A[i][j]=div(minus(times(cur,A[i][j]),times(A[k][i],A[k][j])),prev)
        prev=cur
    return True
from functools import lru_cache
from collections import Counter
def mask(*ids):return sum(1<<i for i in ids)
def sites(m):return tuple(i for i in range(N) if (m>>i)&1)
U=mask(0,8,9,10);V=mask(5,6,7);T=mask(0,9)
P=mask(4,8);Q=mask(1,10);R=mask(1,4)
bad=[s for s in range(S//2) if not pd_field(s)]
assert len(bad)==50
flip=[s for s in bad if (s>>0^s>>9)&1]
assert len(flip)==6
assert all(((s>>8)&1)==((s>>10)&1) and ((s>>1)&1)==((s>>4)&1)
           and ((s>>8^s>>1)&1) for s in flip)
assert all(pd_field(s,T) for s in bad)
O=[m for m in range(S) if not m&V and m.bit_count()>=2
   and all((G[i]&~m).bit_count()>=4 for i in sites(m))]
PURE=[m for m in O if not m&~U]
assert len(O)==14 and len(PURE)==11 and set(O)==set(PURE)|{P,Q,R}
@lru_cache(None)
def badface(s,m):return not pd_field(s,m)
def admissible(m,n):
    A=m&~n; B=n&~m; I=m&n
    return any((((s&A)==A and (s&B)==0) or ((s&B)==B and (s&A)==0)) and
               badface(s,I) for s in bad)
assert {m for m in O if admissible(m,m)}=={R}
for i,m in enumerate(PURE):
    assert all(not admissible(m,n) for n in PURE[i:])
for i in sites(U):
    assert all(len({(s>>j)&1 for j in sites(U) if j!=i})==1
               for s in bad if badface(s,1<<i))
def res(o):
    if o.bit_count()==2:return [o]
    assert o in PURE
    return [g for g in range(1,S) if g&o==g and g.bit_count()>=2]
@lru_cache(None)
def edges(o,r):
    return tuple(sum(1<<j for j in range(N) if ((G[i]>>j)&1) and
                     not ((r>>i)&1 or (r>>j)&1) and
                     not ((o>>i)&1 and (o>>j)&1)) for i in range(N))
C=Counter();W=set()
for n in range(1,5):
    for group in combinations(O,n):
        if not all(admissible(m,k) for m,k in combinations(group,2)):continue
        C['mask sets']+=1
        for rr in product(*(res(m) for m in group)):
            C['res choices']+=1
            choice=dict(zip(group,rr))
            def pair_ok(m,k):
                g,h=choice[m],choice[k]
                l=bool(g&~k);r=bool(h&~m)
                if l!=r:return False
                return l or choice.get(m&k)==g|h
            if not all(pair_ok(m,k) for m,k in combinations(group,2)):continue
            C['cross and average']+=1
            A=[0]*N
            for m,r in choice.items():
                for i,b in enumerate(edges(m,r)):A[i]|=b
            if any((A[i]&~m).bit_count()<4 for m in group for i in sites(m)):continue
            C['local trim']+=1
            W.add(tuple(sorted(choice.items())))
expect=set()
for u in (T,T|mask(8),T|mask(10),U):
    for include in (False,True):
        v={P:P,Q:Q,u:T}
        if include:v[R]=R
        expect.add(tuple(sorted(v.items())))
assert W==expect
print("PASS E7 no-V",len(O),len(bad),len(flip),dict(sorted(C.items())))
