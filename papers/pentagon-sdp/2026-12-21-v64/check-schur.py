#!/usr/bin/env python3
"""Exact interval certification of the mixed B--D inverse pairing in E10."""
from fractions import Fraction as Q
from collections import Counter
a=Q(293,500); half=Q(1,2); two=Q(2); one=Q(1); m=(1-a)/(2-a*a)
assert (2-a)**2<2 and 2-3*a>0 and 2*a<2

def add(*X):return sum(z[0]for z in X),sum(z[1]for z in X)
def mul(X,Y):
    assert min(*X,*Y)>=0
    return X[0]*Y[0],X[1]*Y[1]
def sc(c,X):
    assert c>=0
    return c*X[0],c*X[1]
def cn(c,X):return c-X[1],c-X[0]
def diff(X,Y):return X[0]-Y[1],X[1]-Y[0]
def div(X,Y):
    assert X[0]>=0 and Y[0]>0
    return X[0]/Y[1],X[1]/Y[0]
def clamp(X,l,h):return max(l,X[0]),min(h,X[1])

def bound(W):
    # Schur G on A has diagonal B_i and nonpositive off-diagonal -b.
    X=[W[:2],W[2:]]
    B=[cn(two,sc(half,add(*(mul(z,z)for z in row))))for row in X]
    b=sc(half,add(*(mul(X[0][j],X[1][j])for j in range(2))))
    D=diff(mul(*B),mul(b,b))
    assert D[0]>0
    u=[cn(one,sc(half,add(*row)))for row in X]
    qa=[clamp(div(add(mul(B[1-i],u[i]),mul(b,u[1-i])),D),m,half)for i in range(2)]
    if any(z[0]>z[1]for z in qa):return None
    qf=[clamp(sc(half,cn(one,add(*(mul(X[i][j],qa[i])for i in range(2))))),m,half)for j in range(2)]
    if any(z[0]>z[1]for z in qf):return None
    A=add(*qa);F=add(*qf)
    C=[[div(add(mul(B[1-i],X[i][j]),mul(b,X[1-i][j])),sc(two,D))for j in range(2)]for i in range(2)]
    L=add(*(z for row in C for z in row))
    rb=min(a*(1+A[1])-1,2*a-1-a*(1-a)*L[0])
    rd=min(a*(1+F[1])-1,2*a-1-a*(1-a)*L[0])
    if min(rb,rd)<0:return None
    h=min(A[1]+F[1]+L[1],2+(2*a-1)*L[1])
    base=a*(2-a)-a*a*h
    return min(base-a*rd*add(*C[i])[1]/qa[i][0]
               -a*rb*add(C[0][j],C[1][j])[1]/qf[j][0]
               -rd*rb*C[i][j][1]/(qa[i][0]*qf[j][0])
               for i in range(2)for j in range(2))

stack=[(((Q(0),a),)*4,0)]
counts=Counter();least=None
while stack:
    W,d=stack.pop(); z=bound(W)
    if z is None:counts["empty"]+=1;continue
    if z>0:
        counts["positive"]+=1
        counts["depth"]=max(counts["depth"],d)
        least=z if least is None else min(least,z)
        continue
    j=max(range(4),key=lambda i:W[i][1]-W[i][0])
    l,h=W[j];p=(l+h)/2
    assert d<40
    for X in ((l,p),(p,h)):stack.append((W[:j]+(X,)+W[j+1:],d+1))
assert counts=={'positive':1096,'depth':12}
assert least==Q(54032942453179886994752683885616861,308740684774895536285390286688318000000)
print(dict(counts),least)
