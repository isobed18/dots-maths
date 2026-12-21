#!/usr/bin/env python3
"""Exact secant census and scalar guards for the q10 supplement."""
G=(242,1797,106,404,1545,1797,1797,1545,106,242,242)
n=11; allmask=2**n-1; bits=lambda v:[i for i in range(n)if (v>>i)&1]
def tmat(s,o,LB):
    D=[i for i in range(n)if not (o>>i)&1]
    a=D.pop()
    def m(i,j):
        if i==j:return 1000
        if not G[i]>>j&1:return 0
        if (s>>i^s>>j)&1:return 293
        if any(LB>>r&1 and G[r].bit_count()==4 for r in (i,j)):return 121
        return 0
    return [[m(i,j)-m(i,a)-m(a,j)+m(a,a)for j in D] for i in D]
def pd(X):
    from fractions import Fraction as F
    T=[[F(y)for y in r]for r in X]
    for i in range(len(T)):
        d=T[i][i]
        if d<=0:return False
        for j in range(i+1,len(T)):
            for k in range(i+1,len(T)):
                T[j][k]-=T[j][i]*T[i][k]/d
    return True

def groups(s,o,parts):
    def m(i,j):
        return 1000 if i==j else 293 if (G[i]>>j&1) and (s>>i^s>>j)&1 else 0
    u=[(j,L[-1])for L in parts for j in L[:-1]]
    return [[m(i,j)-m(i,b)-m(a,j)+m(a,b)for j,b in u]for i,a in u]
from fractions import Fraction as F
def solve(M,rhs):
    Z=[list(map(F,r))+[F(y)]for r,y in zip(M,rhs)]
    for j in range(len(Z)):
        i=next(i for i in range(j,len(Z))if Z[i][j]);Z[i],Z[j]=Z[j],Z[i]
        R=[x/Z[j][j]for x in Z[j]];Z[j]=R
        for i in range(len(Z)):
            if i!=j and Z[i][j]:Z[i]=[a-Z[i][j]*b for a,b in zip(Z[i],R)]
    return [r[-1]for r in Z]
cap=F(293,500);delta=2-1/cap
bound=4*delta+4*(2+cap)*delta*delta
assert 2-3*cap==F(242,1000) and bound==F(22162028,10731125)<F(21,10)
B,A,C=98,1537,260
S=[]
seen=0
for s in range(1024):
    T=tmat(s,0,0)
    if pd(T):continue
    seen+=1
    # All four contrast walls are positive on this worst-case form.
    for m in [B,A,A|C,A|C|8]:assert pd(groups(s,0,[bits(m),bits(allmask^m)]))
    b=[int(B>>i&1)-int(B>>10&1)for i in range(10)]
    v=solve([row+[-b[i]]for i,row in enumerate(T)]+[b+[0]],[0]*10+[1])
    assert v[-1]<=0
    x=v[:10]+[-sum(v[:10])]
    assert sum(x[i]for i in bits(B))==1
    assert all(sum(x[i]for i in bits(m))<0 for m in [A,A|C,A|C|8])
    forced={i:x[i]>0 for i in range(11)if pd(tmat(s,1<<i,0))}
    assert all(x[i]!=0 for i in forced)
    for k in [s,s^allmask]:
        if k&B and k&A!=A and all(bool(k>>i&1)==o for i,o in forced.items()):S.append(k)
assert seen==90 and len(S)==90
O=[o for o in range(2048)if o.bit_count()>=2 and all((G[i]&~o).bit_count()>=4 for i in bits(o))]
assert len(O)==93
parts=[1537,98,260,8,144]
P={tuple((o&p).bit_count()for p in parts) for o in O}
assert len(P)==30 and len({min(t,(t[1],t[0],t[4],t[3],t[2]))for t in P})==17
q=10
H=[(o,s)for o in O if o&1537!=1537 for s in S if (o&~q)&s==o&~q and not(s&q&~o) and not(s&q&o) and not pd(tmat(s,q&o,q|o))]
from collections import Counter
Cw=4
eligible=[(o,s,g) for o,s in H if not(o&260 and o&144) for g in range(1,o+1) if not(g&~o) and (o.bit_count()!=2 or g==o) and (s&G[1] or s&2) and not(g&(2|Cw)) and (o&(2|Cw))!=(2|Cw)]

assert len(H)==148
assert len(eligible)==396 and Counter((bool(o&8),t)for o,t,g in eligible)==({(False,t):110 for t in (244,496,500)}|{(True,t):22 for t in (244,496,500)})
assert all(not(o&(1537|260)) and not(t&1539) and t&96==96 and (o&8 or t&144==144 and t&260) for o,t,g in eligible)
# Positive-orientation closure needs only the named fixed open inequalities.
a=F(293,500)
k=a*a/(2-a*a)
Q=2/a**2-2-k
f=2/a-a*(1+k)/2
assert Q==F(128596550801,35554449199)>0
assert f==F(371226500,121346243)>0
slack=[]
for B,C in [(a/2,a/2*(1+k)),((a/2)/(1-a/2),(a/2)*(1+k-a*f/2)/(1-a/2))]:
 p=a-(5*a-2)*B
 assert p>0 and 5*a-2>0
 slack.append(p*Q-(5*a-2)*C-a*a)
assert slack==[F(28004354947921,60673121500000),F(5624737724050201,21447948450250000)] and min(slack)>0
print('E13 q10: coarse',len(H),'witnesses',len(eligible),'direction census and exact gaps',*[str(v)for v in slack],'PASS')
