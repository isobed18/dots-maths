"""Exact sign cuts and wall constants for E32 q42."""
from itertools import combinations
from fractions import Fraction as F
from math import lcm
G=(498,1541,106,404,1545,1541,1541,1545,1545,498,498)
A={0,9,10}; B={1,6}; L={4,7,8};a=F(293,500);lim=(2+3*a)*(4-2/a)
assert lim==F(80797,36625)
def pd(A):
    M=[r[:] for r in A];last=1
    for i in range(len(M)):
        p=M[i][i]
        if p<=0:return False
        for j in range(i+1,len(M)):
            for k in range(j,len(M)):
                x,r=divmod(p*M[j][k]-M[i][j]*M[i][k],last)
                assert r==0
                M[k][j]=M[j][k]=x
        last=p
    return True
def gen(S,s,eta):
    D=lcm(a.denominator,lim.denominator,eta.denominator)
    CAP=int(a*D)
    rho=(2-eta)*D
    assert rho.denominator==1
    rho=int(rho)
    X=[i for j,i in enumerate(S) if s>>j&1]
    Y=[i for i in S if i not in X]
    P=[[0 for j in Y] for i in X];T=[]
    for ii,i in enumerate(X):
        for jj,j in enumerate(Y):
            if G[i]>>j&1:
                if (i in A and j in L) or (j in A and i in L):T.append((ii,jj))
                else:P[ii][jj]=CAP
    n=min(len(T),int(lim/a))
    frac=int((lim-a*n)*D)
    for js in combinations(range(len(T)),n):
        for j in js:
            i,k=T[j];P[i][k]=CAP
        for j in set(range(len(T)))-set(js) if n<len(T) else (-1,):
            if j>=0:
                i,k=T[j];P[i][k]=frac
            H=[[rho*rho*(i==j)-sum(p*q for p,q in zip(P[i],P[j])) for j in range(len(X))] for i in range(len(X))]
            yield pd(H)
            if j>=0:P[i][k]=0
        for j in js:
            i,k=T[j];P[i][k]=0

def verify(omitted,eta,expected):
    S=tuple(i for i in range(11) if i not in omitted)
    count=0
    for mask in range(1<<(len(S)-1)):
        for good in gen(S,mask,eta):
            count+=1
            assert good, (omitted,mask,eta)
    assert count==expected
    print('q42 raw floor',eta,'deleted',omitted,'cuts',1<<(len(S)-1),'corners',count)
verify((1,5),F(1,4),8696)
verify((5,),F(1,25),17392)
d=4*a-2
assert F(1,4)-2*d*d==F(833,62500)>0
assert 4*(2*a)**2+200<F(206)
assert 204*206<206**2 and 1-F(2*206,500)>0
