#!/usr/bin/env python3
"""Exact m=11 cap and directional gates; standard library only."""
from fractions import Fraction as F
from itertools import product
from math import comb

cap=F(1131,2000)
A=F(283,500)
assert 0<cap<A<F(3,5) and (2-cap)**2>2
def pd(M):
    M=[r[:] for r in M]
    prev=1
    for i in range(len(M)):
        t=M[i][i]
        if t<=0:
            return False
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                q,r=divmod(t*M[j][k]-M[j][i]*M[i][k],prev)
                assert not r
                M[j][k]=M[k][j]=q
        prev=t
    return True
def slice_matrix(T,w,drop):
    u=[i for i in range(len(T)) if i!=drop]
    s=w[drop]
    return [[s*s*T[i][j]-s*w[i]*T[drop][j]-s*w[j]*T[i][drop]
             +w[i]*w[j]*T[drop][drop] for j in u] for i in u]

m=11
n=m+6; p,d,e=0,1,2; C=range(3,6); B=range(6,n)
E=[(p,e),(d,e)]+[(d,j) for j in C]+list(product(B,(p,*C)))
w=[27,60,82,100,100,100]+[0]*(m-1)
counts=[0]*3; labeled=[0]*3; special=set()
for ds,es,c,b in product(range(2),range(2),range(4),range(m+1)):
    s=[0,ds,es]+[1]*c+[0]*(3-c)+[1]*b+[0]*(m-b)
    Q=[[4000*(i==j) for j in range(n)] for i in range(n)]
    for i,j in E:
        if s[i]!=s[j]:
            Q[i][j]=Q[j][i]=1131
    T=[[Q[i][j]-Q[i][-1]-Q[-1][j]+4000 for j in range(n-1)]
       for i in range(n-1)]
    assert pd(slice_matrix(T,w,5))
    k=comb(3,c)*comb(m,b)
    counts[0]+=1; labeled[0]+=k
    if pd(T): continue
    counts[1]+=1; labeled[1]+=k
    if c!=2:
        assert (b if c<2 else m-b)>=3
        continue
    counts[2]+=1; labeled[2]+=k
    if min(m-b,b)==5:
        special.add((ds,es,c,b))
assert counts==[192,130,36]
assert special=={(0,1,2,6),(0,1,2,5)}
print("Quotient, labeled and special cut census",counts,labeled,sorted(special))
a=F(3,5)
beta=F(9,91); gamma=F(30,91)
r0=a*beta/(2-a*(4*a+gamma))
assert r0==F(135,824) and a*r0<F(1,5)
r=a*F(1,10)/(1-a*(2*a+F(1,3)))
assert r==F(3,4) and a*((2*a+F(1,3)-1)*r+F(1,10))<1-a
a=A
h=a/2; alpha=h/(1-h*h); beta=h*h/(1-h*h); q=5*a/2
s=2-5*a*a-a*alpha
assert s>0
r=a*beta/s
assert q+alpha>1 and a*((q+alpha-1)*r+beta)<1-a
delta=1/a-q
rr=((1-beta*h)*delta-alpha-beta*h*(q-1))/(beta*h)
ss=a*(3*a-1)/(1-a)
assert delta>0 and 1-beta*h>0
assert rr==F(6574394026,6414247921)>1>ss==F(98767,108500)
print("PASS rational directional bounds", r0, r, rr, ss)
