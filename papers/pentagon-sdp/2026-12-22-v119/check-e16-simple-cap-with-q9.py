"""E16 q3, q6, q11, reflected q12, q13, and double-zero q9: deletion tangents, using a single live B-row cap."""
from fractions import Fraction as F
from itertools import combinations
I=tuple(range(11))
G=(242,1797,234,1812,9,1797,1797,1797,234,234,234)
A,B,C,D,Fr=(0,),(1,5,6,7),(2,8,9,10),(3,),(4,)
S=(A,B,C,D,Fr)
assert G==tuple(sum(1<<j for j in S[k-1]+S[(k+1)%5]) for i in I for k in range(5) if i in S[k])
reflection=(3,2,1,0,4,8,9,10,5,6,7)
assert all(((G[i]>>j)&1)==((G[reflection[i]]>>reflection[j])&1) for i in I for j in I)
assert [sum(1<<reflection[i]for i in I if (q>>i)&1)for q in (3,6,11)]==[12,6,13]
def tangent(M,J):
    h,*W=J
    return [[M[i][j]+M[h][h]-M[i][h]-M[h][j]for j in W]for i in W]
def pd(M):
    d=1
    for k in range(len(M)):
        p=M[k][k]
        if p<=0:return False
        for i in range(k+1,len(M)):
            for j in range(i,len(M)):
                v,r=divmod(p*M[i][j]-M[i][k]*M[k][j],d)
                assert not r
                M[i][j]=M[j][i]=v
        d=p
    return True
a=F(293,500)
W=(4+6*a)*(2-1/a)
assert W==F(80797,36625)
N=1000*W.denominator
p=int(a*N); L=int(W*N); delta=int((2-3*a)*N)
n,r=divmod(L,p)
assert n==3 and 0<r<p
for q in (3,6,9,11):
    for k in I:
        if not(q>>k&1):continue
        J=tuple(i for i in I if i!=k)
        zero={(0,1),(2,3)} if q==9 else set()
        bankB=B[1:] if q==9 else B
        bankC=C[1:] if q==9 else C
        def edge(i,j):return (G[i]>>j)&1 and tuple(sorted((i,j))) not in zero
        def forced(i,j):
            return q>>i&1 and not(q>>j&1) and sum(edge(i,l) for l in I if not(q>>l&1))==4
        masks=pp=nv=0
        for m in range(2048):
            if m>>k&1 or not(m>>J[0]&1):continue
            masks+=1
            def cross(i,j):return ((m>>i)^(m>>j))&1
            M=[[2*N if i==j else (p if cross(i,j) else delta if forced(i,j) or forced(j,i) else 0)
                if edge(i,j) else 0 for j in I]for i in I]
            if pd(tangent(M,J)):
                pp+=1
                continue
            E=tuple((i,j)for i in bankB for j in bankC if i in J and j in J and not(q>>i&1 or q>>j&1) and cross(i,j))
            assert len(E)>n
            for cap in combinations(E,n):
                for frac in E:
                    if frac in cap:continue
                    for i,j in E:
                        M[i][j]=M[j][i]=p if (i,j) in cap else r if (i,j)==frac else 0
                    nv+=1
                    assert pd(tangent(M,J)),(q,k,m,cap,frac)
        assert masks==512
        want=(468,8856) if q in (6,9) else {0:(432,36360),1:(468,31296),3:(432,35376)}[k]
        assert (pp,nv)==want
        print(q,k,masks,pp,nv)
