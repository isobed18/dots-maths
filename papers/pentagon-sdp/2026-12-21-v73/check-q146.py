#!/usr/bin/env python3
"""Outward rational replay of the two signed-column bounds for E10 q146."""
from fractions import Fraction as Q
from functools import lru_cache

lo_a, a = Q(585786,10**6),Q(585787,10**6)
assert (2-a)**2 < 2 < (2-lo_a)**2
assert (2-a)**2 < 2 < (2-lo_a)**2
floor0=(1-a)/(2-lo_a*lo_a)
pmin=1/a-Q(3,2)
qCmin=max(floor0,pmin)
assert floor0>0 and pmin>0

@lru_cache(None)
def inv(w):
    W=(w[:2],w[2:])
    def core(X):
        x=2-sum(t*t for t in X[0])/2
        y=2-sum(t*t for t in X[1])/2
        c=sum(p*q for p,q in zip(*X))/2
        d=x*y-c*c
        assert d>0
        return ((y/d,c/d),(c/d,x/d))
    HA,HF=core(W),core(tuple(zip(*W)))
    A=tuple(sum(x) for x in HA);F=tuple(sum(x) for x in HF)
    Z=tuple(sum(HA[i][j]*sum(W[j])/2 for j in range(2)) for i in range(2))
    Y=tuple(sum(HF[i][j]*sum(W[k][j] for k in range(2))/2 for j in range(2)) for i in range(2))
    return A,F,Z,Y

def check(box,branch):
    l,h=zip(*box)
    # Physical contact implies sum W <= 3 alpha, contained in this relaxation.
    S=3*a
    if sum(l)>S:return None
    h=tuple(min(h[i],S-sum(l)+l[i])for i in range(4))
    al,fl,zl,yl=inv(l);ah,fh,zh,yh=inv(h)
    qA=tuple(min(Q(1,2),ah[i]-zl[i])for i in range(2))
    qF=tuple(min(Q(1,2),fh[i]-yl[i])for i in range(2))
    EA=sum(qA)+1-1/a
    if EA<0:return None
    QF=min(Q(1),sum(qF)+max(sum(h[:2]),sum(h[2:]))*EA/2)
    RD=min(2*a-1,a*(1+QF)-1)
    if RD<0:return None
    if branch=='F':
        RA=a*(1+sum(qA))-1
        lowerF=tuple(max(floor0,fl[i]-yh[i],(1-sum(h[i::2])/2)/2)for i in range(2))
        return lo_a-a*RD-a*a*sum(ah)-a*RA*max(y/q for y,q in zip(yh,lowerF))
    lowerA=tuple(max(pmin,1/a-1-qA[1-i],(1-a-sum(h[2*i:2*i+2])/2)/
                  (2-lo_a*lo_a-sum(x*x for x in l[2*i:2*i+2])/2))for i in range(2))
    return 1-a*sum(ah)-RD*max(1/(2*qCmin),*(x/q for x,q in zip(ah,lowerA)))

def run(branch):
    st=[(((Q(0),a),)*4,0)]
    yes=no=depth=0;minimum=None
    while st:
        box,d=st.pop()
        m=check(box,branch)
        if m is None:
            no+=1
        elif m>0:
            yes+=1;depth=max(depth,d)
            minimum=m if minimum is None else min(minimum,m)
        else:
            assert d<48,(box,m)
            i=max(range(4),key=lambda j:box[j][1]-box[j][0])
            L,H=box[i];M=(L+H)/2
            st.extend((box[:i]+(z,)+box[i+1:],d+1) for z in ((L,M),(M,H)))
    assert (yes,no,depth)==dict(F=(693,1,12),A=(6797,20,20))[branch]
    assert minimum>Q(1,400000 if branch=="F" else 160000)
    print(branch,yes,no,depth,minimum,float(minimum),flush=True)
if __name__=='__main__':
    for branch in ('F','A'):run(branch)
