#!/usr/bin/env python3
"""Exact exceptional balanced-law screens for the full physical m=11 proof."""
from fractions import Fraction as F
from itertools import product

A=F(293,500); s0=F(11,2)+2/(2+A)
bound=22*A-4*A*(s0-1)+8-4*(1-A)/A
assert bound==F(270177257,47356125)<F(2853,500)
scalar_q=5*A/2
g=A*A/(4-2*A*A)
assert A*scalar_q<1 and 1/A-1-g>0
assert (2/A-2*scalar_q)/g-scalar_q>3
assert (scalar_q-1+g*scalar_q)/(1/A-1-g)<F(11,10)
a=586; q=432; two=2000

def pd(M):
    M=[r[:] for r in M]
    prev=1
    for i in range(len(M)):
        t=M[i][i]
        if t<=0:return False
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                v,r=divmod(t*M[j][k]-M[j][i]*M[i][k],prev)
                assert not r
                M[j][k]=M[k][j]=v
        prev=t
    return True

def hist(n):
    for i in range(n+1):
        for j in range(n-i+1):
            for k in range(n-i-j+1):
                yield n-i-j-k,i,j,k
def banks(n,partial):
    for h in hist(n-partial):
        rows=[r for r,count in zip([(0,0),(a,0),(0,a),(a,a)],h) for _ in range(count)]
        for v in [(q,0),(0,q),(q,a),(a,q)] if partial else [None]:
            R=rows+([v] if partial else [])
            yield sum(x==a for r in R for x in r),R

def low(es):
    return (0,0,a,a),(a if es else 0,0,0,0),a if es else 0
def schur(negative_bank,positive_bank,es):
    # low R=(p-,C_outer-,C1+,C2+); B rows follow opposite R signs.
    W=[r+(0,0) for r in positive_bank]+[(0,0)+r for r in negative_bank]
    m=len(W); f,g,l=low(es)
    Z=two*two-l*l; H=two*Z
    s=m*Z+2*two*(two-l)
    u=[H-Z*sum(w[i] for w in W)-two*(two-l)*(f[i]+g[i]) for i in range(4)]
    def raw(i,j):
        G=two*(f[i]*f[j]+g[i]*g[j])-l*(f[i]*g[j]+g[i]*f[j])
        return ((two*H if i==j else 0)-Z*sum(w[i]*w[j] for w in W)-two*G)*s+u[i]*u[j]
    T=[[raw(i,j) for j in range(4)] for i in range(4)]
    return pd(T)

counts=[]
for b,es,t in product((5,6),range(2),range(2)):
    count=0
    pos=list(banks(b,t)); neg=list(banks(11-b,1-t))
    for (ip,P),(iq,Q) in product(pos,neg):
        if ip+iq!=9:continue
        assert schur(Q,P,es)
        count+=1
    counts.append(count)
assert sum(counts)==11136
print("Crossing-budget vertex permutation orbits",counts)

def direct_pd(b,es,deleted,caprows=None):
    n=17; B=range(6,17); inds=[i for i in range(n) if i!=deleted]
    f,g,l=low(es)
    M=[[two*(i==j) for j in range(n)] for i in range(n)]
    for i in range(4):
        M[i][4]=M[4][i]=f[i]
        M[i][5]=M[5][i]=g[i]
    M[4][5]=M[5][4]=l
    bankp=list(B)[:b]; bankn=list(B)[b:]
    for rows,bank in [((0,1),bankp),((2,3),bankn)]:
        for i in rows:
            for k,j in enumerate(bank):
                v=([a,a,a,242]+[0]*len(bank))[k] if caprows and i in caprows else a
                M[i][j]=M[j][i]=v
    k=inds.pop()
    return pd([[M[i][j]-M[i][k]-M[k][j]+M[k][k] for j in inds] for i in inds])
for es,i in product(range(2),range(4)):
    assert direct_pd(6,es,i)
for b,es,i in product((5,6),range(2),range(2)):
    assert direct_pd(b,es,None,(i,2))
print("All eight one-R-deletion and eight paired-row certificates are strictly PD")
