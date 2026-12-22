"""E16: raw unrestricted B-zero floor and full-DF, <=2-common-C inverse pair signs."""
from fractions import Fraction as F
I=tuple(range(11)); B=(1,5,6,7)
G=(242,1797,234,1812,9,1797,1797,1797,234,234,234)
A,C,D,Ff=(0,),(2,8,9,10),(3,),(4,)
shores=(A,B,C,D,Ff)
assert G==tuple(sum(1<<j for j in shores[(k+1)%5]+shores[k-1]) for i in I for k in range(5) if i in shores[k])
def pd(A):
    d=1
    for i in range(len(A)):
        p=A[i][i]
        assert p>0
        for j in range(i+1,len(A)):
            for k in range(j,len(A)):
                a,b=divmod(p*A[j][k]-A[j][i]*A[i][k],d)
                assert b==0
                A[j][k]=A[k][j]=a
        d=p
def get(A,i,j):return 0 if i is None or j is None else A[i][j]
basis=[(i,7) for i in B[:-1]]+[(i,None) for i in I if i not in B]
for m in range(1024):
    W=[[1805 if i==j else 586 if (G[i]>>j)&1 and ((m>>i)^(m>>j))&1 else 0 for j in I] for i in I]
    pd([[get(W,i,j)-get(W,i,t)-get(W,s,j)+get(W,s,t) for j,t in basis]for i,s in basis])
print('1024 strict raw B=0 forms with floor 195/1000 (no total constraint)')
a=F(293,500); rho=2/(4-a*a); E=a**3/(4-a*a); d=5*a-2; t=F(3,2)
assert 4*a+a*a<4
AAb=(4*a-5*a*a)/2; ACb=(4*a-6*a*a)/2
W=[];P=[];AA=[];AC=[]
for m,c in enumerate(map(F,('0','.037','.052'))):
    H=a*t/2+rho*a*a
    assert m*c<1
    if m:W.append(-E+c*(2-m*(a*d/2+rho*a*a)))
    P.append(a*(t-d)/2-E-c*m*H)
    AC.append(ACb-E-c*m*H)
    AA.append(AAb-c*m*a*t-2*m*c*c)
assert min(W+P+AA+AC)>0
print('weak, strong, AA, AC',min(W),min(P),min(AA),min(AC))
