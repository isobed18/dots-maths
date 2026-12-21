#!/usr/bin/env python3
"""Exact raw sign sectors for E10 when C and F are omitted."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
a=Q(293,500)
L=1-a
QA=1/a-1
SW=4*(2*a-1)/a**2
Z=(Q(0),Q(0)); cap=(a,a)
def dot(x,y):return sum(u*v for u,v in zip(x,y))
@lru_cache(maxsize=16000)
def inv(w):
    """Entrywise nonnegative inverse after reversing the B signs."""
    A,B=w[:3],w[3:]
    s,t=2-dot(A,A)/2,2-dot(B,B)/2
    v=dot(A,B)/2; d=s*t-v*v
    assert d>0
    V=((t/d,v/d),(v/d,s/d))
    R=[[dot(V[i],(A[j],B[j]))/2 for j in range(3)]for i in range(2)]
    S=[[(Q(1,2) if i==j else 0)+dot((A[i],B[i]),(R[0][j],R[1][j]))/2
        for j in range(3)]for i in range(3)]
    return tuple(tuple(V[i])+tuple(R[i])for i in range(2))+tuple(tuple(R[j][i]for j in range(2))+tuple(S[i])for i in range(3))
def isadd(xs):
    l,h=Q(0),Q(0)
    for x,y in xs:l+=x;h+=y
    return l,h
def iprod(x,y):
    assert x[0]>=0 and y[0]>=0
    return x[0]*y[0],x[1]*y[1]
def bil(G,u,v,I,J):
    return isadd(iprod(iprod(u[i],v[j]),G[k][l])
                  for i,k in enumerate(I)for j,l in enumerate(J) if u[i][1] and v[j][1])
def enclosure(box):
    lo=tuple(z[0]for z in box)
    surplus=SW-sum(lo)
    if surplus<0:return
    hi=tuple(min(z[1],z[0]+surplus) for z in box)
    box=tuple(zip(lo,hi))
    U,V=inv(lo),inv(hi)
    G=[[(U[i][j],V[i][j])for j in range(5)]for i in range(5)]
    A=(0,1);B=(2,3,4)
    q=[]
    for i in range(5):
        same,oth=(A,B) if i in A else (B,A)
        l=sum(U[i][j]for j in same)-sum(V[i][j]for j in oth)
        h=sum(V[i][j]for j in same)-sum(U[i][j]for j in oth)
        q.append((max(Q(0),l,QA-Q(1,2) if i in A else (1-a)/2),min(Q(1,2),h)))
    for _ in range(5):
        if any(x>y for x,y in q) or sum(q[i][1]for i in A)<QA:return
        p=q[:]
        for i in range(5):
            data=zip(box[i*3:(i+1)*3],p[2:]) if i<2 else zip(box[i-2::3],p[:2])
            l,h=isadd(iprod(w,z)for w,z in data)
            q[i]=(max(q[i][0],(1-h)/2,QA-p[1-i][1] if i<2 else 0),min(q[i][1],(1-l)/2))
    if any(x>y for x,y in q) or sum(q[i][1]for i in A)<QA:return
    return G,q,A,B

def corners(q,pressed=False):
    n=len(q)
    for v in product((Z,cap),repeat=n):
        p=isadd(iprod(s,t)for s,t in zip(v,q))
        if not pressed or p[1]>=L:
            yield v,(max(L,p[0]),p[1]) if pressed else p
    if not pressed:return
    for i in range(n):
        for v in product((Z,cap),repeat=n-1):
            l,h=isadd(iprod(s,t)for s,t in zip(v,q[:i]+q[i+1:]))
            if l>=L:continue
            x=max(Q(0),(L-h)/q[i][1]); y=min(a,(L-l)/q[i][0])
            if x<=y:
                yield v[:i]+((x,y),)+v[i:],(L,L)

def quadratic(c,b,d):
    low=min(c,c+b+d)
    if d>0 and -2*d<b<0:low=min(low,c-b*b/(4*d))
    return low

def pure(G,q,A,B):
    ans=[]
    for (v,p),(w,h) in product(corners([q[i]for i in A]),corners([q[i]for i in B])):
        c=1-a*(1-p[0])-bil(G,v,v,A,A)[1]
        b=a*(4-2*p[1]-2*h[1]-2*a)-2*bil(G,v,w,A,B)[1]
        d=1-a*(1-h[0])-bil(G,w,w,B,B)[1]
        ans.append(min(quadratic(c,b,d),quadratic(d,b,c)))
    return min(ans)

def check31(G,q,A,B):
    O=list(corners([q[i]for i in A],True));V=list(corners([q[i]for i in B],True))
    if not O or not V:return Q(1)
    dx=[2-a*(1-x[0])-bil(G,v,v,A,A)[1]for v,x in O]
    dy=[1-a*(1-y[0])-bil(G,w,w,B,B)[1]for w,y in V]
    if min(*dx,*dy)<=0:return
    FF=min(a*(2-x[1]-y[1])-a*a+bil(G,v,w,A,A)[0] for v,x in O for w,y in O)
    if FF<0:return
    N=[[max(0,-(a*(2-x[1]-y[1])-a*a-bil(G,v,w,A,B)[1]))**2/dx[i]
        for w,y in V]for i,(v,x)in enumerate(O)]
    P=[[max(0,a*(2-x[0]-y[0])/2-bil(G,v,w,A,B)[0])**2/dx[i]
        for w,y in V]for i,(v,x)in enumerate(O)]
    return min(dy[j]-max(n[j]for n in N)-max(p[j]for p in P)for j in range(len(V)))

def run(name):
    stack=[(((Q(0),a),)*6,0)]
    em=n=depth=0; least=None
    while stack:
        box,d=stack.pop(); val=enclosure(box)
        if val is None:em+=1;continue
        G,q,A,B=val
        x=(pure(G,q,A,B),) if name=='pure' else (check31(G,q,A,B),check31(G,q,B,A))
        if all(v is not None and v>0 for v in x):
            n+=1;depth=max(depth,d);least=min(x) if least is None else min(least,*x)
            continue
        assert d<38,(name,d,box,x)
        j=max(range(6),key=lambda j:box[j][1]-box[j][0])
        lo,hi=box[j];mid=(lo+hi)/2
        stack.extend(((box[:j]+(s,)+box[j+1:],d+1)for s in ((lo,mid),(mid,hi))))
    print(name,n,em,depth,least,flush=True)
    return n,em,depth,least
if __name__=='__main__':
    import sys
    for name in (sys.argv[1:] or ('pure','31')):
        n,em,depth,lo=run(name)
        if name=='pure':assert (n,em,depth)==(3168,1593,18) and lo>Q(1,200000)
        elif name=='31':assert (n,em,depth)==(926,473,15) and lo>Q(1,10000)
        else:raise ValueError(name)
