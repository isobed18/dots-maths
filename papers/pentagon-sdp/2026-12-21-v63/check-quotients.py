#!/usr/bin/env python3
"""Exact Q(sqrt(2)) determinant and endpoint checks; no numerical solvers."""
from fractions import Fraction as F
from dataclasses import dataclass
@dataclass(frozen=True)
class Q:
    x:F=F(0)
    y:F=F(0)
    def __post_init__(self):
        object.__setattr__(self,"x",F(self.x))
        object.__setattr__(self,"y",F(self.y))
    def __add__(a,b):
        b=asq(b);return Q(a.x+b.x,a.y+b.y)
    __radd__=__add__
    def __neg__(a):return Q(-a.x,-a.y)
    def __sub__(a,b):return a+-asq(b)
    def __rsub__(a,b):return asq(b)+-a
    def __mul__(a,b):
        b=asq(b);return Q(a.x*b.x+2*a.y*b.y,a.x*b.y+a.y*b.x)
    __rmul__=__mul__
    def __truediv__(a,b):
        b=asq(b); d=b.x*b.x-2*b.y*b.y
        assert d!=0
        return a*Q(b.x/d,-b.y/d)
    def __bool__(a):return bool(a.x or a.y)
    def sgn(a):
        s=lambda x:(x>0)-(x<0)
        if not a.x:return s(a.y)
        if not a.y or s(a.x)==s(a.y):return s(a.x)
        return s(a.x)*s(a.x*a.x-2*a.y*a.y)
def asq(a):return a if isinstance(a,Q) else Q(F(a))
def det(M):
    T=[[asq(x)for x in row]for row in M];D=asq(1);n=len(T)
    for i in range(n):
        j=next((j for j in range(i,n)if T[j][i]),None)
        if j is None:return Q()
        if j!=i:T[i],T[j]=T[j],T[i];D=-D
        p=T[i][i];D*=p
        for j in range(i+1,n):
            a=T[j][i]/p
            for k in range(i+1,n):T[j][k]-=a*T[i][k]
    return D
def leading(M,k):return det([row[:k]for row in M[:k]])
a=Q(2,-1)
assert (a-F(586,1000)).sgn()<0
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
B=(1,5,6)
def tangent(t):
    s=404;M=[[asq(2*(i==j))for j in range(11)]for i in range(11)]
    for i in range(11):
        for j in range(i+1,11):
            if not G[i]>>j&1:continue
            if (i,j)==(5,8):w=t
            elif (i,j) in ((1,2),(1,8),(2,5)):w=a
            elif i not in B and j not in B and (s>>i^s>>j)&1:w=a
            else:w=0
            M[i][j]=M[j][i]=asq(w)
    L=[i for i in range(10)if i!=8]+[8]
    return [[M[i][j]-M[i][10]-M[10][j]+M[10][10]for j in L]for i in L]
u2,u1,u0=Q(-570,400),Q(4584,-3244),Q(-348,248)
p=lambda t:u2*t*t+u1*t+u0
S=tangent(0)
expected=[Q(4),Q(12),Q(-24,32),Q(-88,96),Q(656,-416),Q(2592,-1728),Q(8320,-5632),Q(36608,-25600),Q(128000,-90112)]
assert [leading(S,k)for k in range(1,10)]==expected
assert all(v.sgn()>0 for v in expected)
assert all(tangent(1)[i][:9]==S[i][:9]for i in range(9))
for t in (-1,0,1):
    assert det(tangent(t))==64*p(t)
assert (u2.sgn(),u1.sgn(),u0.sgn())==(-1,-1,1)
assert p(F(473,1000)).sgn()==1 and p(F(475,1000)).sgn()==-1

def b_quot(t):
    # Quotient in class-total coordinates A, B, C, D, F; eliminate F.
    t=asq(t)
    M=[[1,t,0,0,a],[t,F(2,3),t,0,0],[0,t,1,0,0],[0,0,0,1,a],[a,0,0,a,1]]
    M=[[asq(x)for x in row]for row in M]
    return [[M[i][j]-M[i][4]-M[4][j]+M[4][4]for j in range(4)]for i in range(4)]
v2,v1,v0=Q(10,-8),Q(24,-18),Q(F(-65,3),16)
b=lambda t:v2*t*t+v1*t+v0
for t in (-1,0,1):
    assert det(b_quot(t))==b(t)
lo,hi=F(464,1000),F(466,1000)
assert (v2.sgn(),v1.sgn(),v0.sgn())==(-1,-1,1)
assert b(lo).sgn()==1 and b(hi).sgn()==-1
assert all(leading(b_quot(t),k).sgn()>0 for t in (lo,hi) for k in range(1,4))

w=lambda t:11-20*t-3*t*t
assert w(F(510,1000))>0>w(F(511,1000))
assert F(56,3)-32*F(511,1000)>0
print('All three physical quotient thresholds passed exactly.')

# Equal-B-mass fixture: reflection blocks and the stationary positive law.
bb=Q(F(1,4),F(1,16))
pp=Q(F(3,16),F(1,16))
qq=Q(F(1,8),F(1,16))
assert bb.sgn()==pp.sgn()==qq.sgn()==1
assert 2*bb+2*a*pp==2*pp+a*(bb+2*qq)==2*qq+a*(2*pp+2*qq)==Q(1)
assert 8-4*a*a-asq(8)*a*a/(1-a)==Q()
assert (8-4*a*a-asq(8)*a*a/(1+a)).sgn()==1
assert a/(1-a)==Q(0,1)
print('Equal-B-mass fixture passed exactly.')
