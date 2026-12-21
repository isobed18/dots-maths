#!/usr/bin/env python3
"""Exact pure-opposite and 3+1 exterior sign sectors of the E10 A,C-omission wall."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
a=F(293,500);m=(1-a)/(2-a*a); L=1-3*a/2
assert a*m>L>0 and 2*a<2
def isum(seq):
    lows, highs=zip(*seq)
    return sum(lows),sum(highs)
def iprod(x,y):
    assert x[0]>=0 and y[0]>=0
    return x[0]*y[0],x[1]*y[1]
def dot(v,w):
    return sum(x*y for x,y in zip(v,w))
@lru_cache(maxsize=8192)
def inv(w):
    """Inverse of the gauge-flipped positive definite D/F core."""
    X=[w[:2],w[2:]]
    x,y=(2-dot(s,s)/2 for s in X);v=dot(*X)/2
    det=x*y-v*v
    assert det>0
    L=((y/det,v/det),(v/det,x/det))
    R=[[dot(L[i],tuple(X[k][j] for k in range(2)))/2 for j in range(2)]for i in range(2)]
    S=[[(F(1,2) if i==j else 0)+dot((X[k][i]for k in range(2)),(R[k][j]for k in range(2)))/2
        for j in range(2)]for i in range(2)]
    return tuple(tuple(L[i])+tuple(R[i])for i in range(2))+tuple(tuple(R[j][i]for j in range(2))+tuple(S[i])for i in range(2))
Z=(F(0),F(0));cap=(a,a)
def verts(q):
    one=[(L/q[j][1],L/q[j][0]) for j in range(2)]
    return (((cap,Z),tuple(a*t for t in q[0])),
            ((Z,cap),tuple(a*t for t in q[1])),
            ((cap,cap),isum(tuple(a*t for t in u)for u in q)),
            ((one[0],Z),(L,L)),((Z,one[1]),(L,L)))
def bil(G,u,v,off1,off2):
    return isum(iprod(iprod(u[i],v[j]),G[i+off1][j+off2])
                for i in range(2)for j in range(2) if u[i][1] and v[j][1])
def ib(G,u,v,i,j):
    if not any(z[1] for z in u) or not any(z[1] for z in v):
        return Z
    return bil(G,u,v,i,j)
def enclosure(box):
    P=inv(tuple(z[0]for z in box));Q=inv(tuple(z[1]for z in box))
    G=[[tuple((P[i][j],Q[i][j]))for j in range(4)]for i in range(4)]
    q=[]
    for i in range(4):
        same=range(2) if i<2 else range(2,4)
        oth=range(2,4) if i<2 else range(2)
        q.append((max(m,sum(P[i][j]for j in same)-sum(Q[i][j]for j in oth)),
                  min(F(1,2),sum(Q[i][j]for j in same)-sum(P[i][j]for j in oth))))
    for _ in range(4):
        p=q[:]
        for i in range(4):
            data=zip(box[2*i:2*i+2],p[2:]) if i<2 else zip(box[i-2::2],p[:2])
            lo,hi=isum(iprod(w,z)for w,z in data)
            q[i]=(max(q[i][0],(1-hi)/2),min(q[i][1],(1-lo)/2))
    assert all(x<=y for x,y in q)
    return G,q

def check31(box):
    G,q=enclosure(box)
    V=[verts(q[:2]),verts(q[2:])]
    dg=[[ (2-k)-a*(1-mass[0])-ib(G,v,v,k*2,k*2)[1] for v,mass in V[k]] for k in range(2)]
    if min(*dg[0],*dg[1])<=0:return None
    FF=[[a*(2-x[1]-y[1])-3*a*a/2+ib(G,v,w,0,0)[0]
         for w,y in V[0]]for v,x in V[0]]
    if min(min(x)for x in FF)<0:return None
    N=[[max(0,-(a*(2-x[1]-y[1])-3*a*a/2-ib(G,v,w,0,2)[1]))**2/dg[0][i]
        for w,y in V[1]]for i,(v,x) in enumerate(V[0])]
    P=[[max(0,a*(2-x[0]-y[0])/2-ib(G,v,w,0,2)[0])**2/dg[0][i]
        for w,y in V[1]]for i,(v,x) in enumerate(V[0])]
    # f- and f+ are independent columns. Using each maximum is exactly
    # the worst scalar Schur complement among the five-by-five choices.
    low=min(dg[1][j]-max(n[j]for n in N)-max(p[j]for p in P) for j in range(5))
    return low

def pure(box):
    G,q=enclosure(box)
    def vbank(q):
        return [(v,isum(iprod(z,w) for z,w in zip(v,q)))
                for v in product((Z,cap),repeat=2)]
    ans=[]
    for (v,p),(w,h) in product(vbank(q[:2]),vbank(q[2:])):
        # Monotone in the lower coefficient bounds since t is nonnegative.
        c=1-a*(1-p[0])-ib(G,v,v,0,0)[1]
        b=a*(4-2*p[1]-2*h[1]-3*a)-2*ib(G,v,w,0,2)[1]
        d=1-a*(1-h[0])-ib(G,w,w,2,2)[1]
        low=min(c,c+b+d)
        if d>0 and -2*d<b<0:
            low=min(low,c-b*b/(4*d))
        ans.append(low)
    return min(ans)

def run(check, name):
    stack=[(((F(0),a),)*4,0)]
    n=0;depth=0;least=None
    while stack:
        box,d=stack.pop();v=check(box)
        if v is not None and v>0:
            n+=1;depth=max(depth,d);least=v if least is None else min(v,least)
            continue
        assert d<44,(box,d,v)
        j=max(range(4),key=lambda j:box[j][1]-box[j][0])
        x,y=box[j];med=(x+y)/2
        stack.extend(((box[:j]+(s,)+box[j+1:],d+1)for s in ((x,med),(med,y))))
    print(name,n,depth,least,flush=True)
    return n,depth,least

if __name__=='__main__':
    n,depth,lo=run(pure,'pure opposite')
    assert (n,depth)==(83,19) and lo>F(9,10000)
    n,depth,lo=run(check31,'three plus one')
    assert (n,depth)==(87,19) and lo>F(1,10000)
