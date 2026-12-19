"""Exact 14-site ordinary SDP obstruction from a common-angle C5 blow-up."""
from fractions import Fraction as F
from itertools import combinations
m=(2,3,3,3,3)
t=F(7,12)
n=len(m)
I=range(n)
short=lambda i,j: (i-j)%n in (1,n-1)
assert sum(m)==14 and (2-t)**2>2 and 0<t<1
assert all(not(short(i,j) and short(j,k) and short(i,k)) for i,j,k in combinations(I,3))
M=[[F(2,m[i]) if i==j else t*short(i,j) for j in I] for i in I]
def solve(R):
    N=len(R); L=[list(row)+[F(1)] for row in R]
    for k in range(N):
        p=L[k][k]; assert p
        L[k]=[v/p for v in L[k]]
        for j in range(N):
            if j!=k:
                v=L[j][k]; L[j]=[w-v*x for w,x in zip(L[j],L[k])]
    return [r[-1] for r in L]
q=F(10,31)
tight=[]
positive=0
for s in range(1,1<<n):
    J=tuple(i for i in I if s>>i&1)
    p=solve([[M[i][j] for j in J] for i in J])
    if not sum(p) or any(x*sum(p)<=0 for x in p):
        continue
    positive+=1
    qJ=1/sum(p)
    assert qJ>=q
    if qJ==q:tight.append(J)
assert positive==26 and tight==[(1,2,4),(1,3,4)]
r=(9,20,16,16,20)
Q=[[(F(5,8)*(i==j)+1-short(i,j))*r[i]*r[j] for j in I] for i in I]
assert all(v>=0 for row in Q for v in row)
L=[row[:] for row in Q]
pivots=[]
for k in I:
    p=L[k][k];assert p>0
    pivots.append(p)
    for i in range(k+1,n):
        for j in range(k+1,n):
            L[i][j]-=L[i][k]*L[k][j]/p
S=sum(map(sum,Q))
T=sum(F(2,m[i])*Q[i][i] for i in I)
assert (S,T)==(F(39357,8),F(37271,24))
assert sum(Q[i][j]*M[i][j] for i in I for j in I)==T
R=T/S
assert R==F(37271,118071) and q-R==F(25309,3660201)
gap=F(S,4)*(q-R)/(2-q)
assert gap==F(25309,4992)
assert (q-R)/(2-q)==F(25309,6139692)
print("14 sites; 31 exact capacity supports, 26 positive laws, two minima, five positive LDL pivots.")
print("lambda=",q," cap=",4-2*q," SDP ratio=",R," exact weighted lower gap=",gap)
