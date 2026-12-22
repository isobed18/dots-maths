"""E15 q1025/q1029 small D-F: exact B-zero wall and inverse-pair bounds."""
from fractions import Fraction as F
B=(1,5,6,7); I=range(11)
# Authoritative cyclic graph, generated independently from its five shores.
C=(2,8,9);A=(0,10);D=(3,);E=(4,)
groups=(A,B,C,D,E)
edges=set()
for j in range(5):
    for u in groups[j]:
        for v in groups[(j+1)%5]:
            edges.update(((u,v),(v,u)))
G=tuple(sum(1<<j for j in I if (i,j) in edges) for i in I)
assert G==(242,1797,234,788,1033,1797,1797,1797,234,234,242)
basis=[(i,7) for i in B[:-1]]+[(i,None) for i in I if i not in B]
def positive(Q):
    d=1
    for i in range(len(Q)):
        p=Q[i][i]
        assert p>0
        for j in range(i+1,len(Q)):
            for k in range(j,len(Q)):
                y,r=divmod(p*Q[j][k]-Q[j][i]*Q[i][k],d)
                assert r==0
                Q[j][k]=Q[k][j]=y
        d=p
def sub(P,i,j):
    return 0 if i is None or j is None else P[i][j]
for m in range(1024):
    M=[[2000 if i==j else 586 if (i,j) in edges and ((m>>i^m>>j)&1) else 0 for j in I]for i in I]
    positive([[sub(M,i,j)-sub(M,i,t)-sub(M,s,j)+sub(M,s,t) for j,t in basis] for i,s in basis])
a=F(293,500);gmax=F(243,1000)
assert (4+gmax)**2>18  # gmax > 3 sqrt(2) - 4
rho=2/(4-gmax*gmax);e=gmax*a*a/(4-gmax*gmax)
assert a*a+6*a<4
d=5*a-2;theta=F(7,5)
d0=2-3*a*a/2;e0=2-a*a;det=d0*e0-a*a
V=3*a**5/det
U=5*a*a/2+a**4*(F(9,4)*e0+d0)/det
BB=(4*a-5*a*a)/2-V-V*U/(2-U)
assert det>0 and 0<V<U<2
assert BB==F(1876752928966273,22517216842300000)>0
AA=[];AC=[]
for m,c in enumerate(map(lambda j:F(j,1000),(0,14,20,33))):
    assert m*c<1
    if m:
        assert -e+c*(2-m*(a*d/2+rho*a*a))>0
    assert a*(theta-d)/2-e-c*m*(a*theta/2+rho*a*a)>0
    AA.append((4*a-5*a*a)/2-c*m*a*theta-2*m*c*c)
    AC.append((4*a-6*a*a)/2-e-c*m*(a*theta/2+rho*a*a))
assert min(AA)==F(564391,2500000)>0
assert min(AC)==F(176710910923,2814965000000)>0
print("E15 raw B-zero 1024/1024, AA",min(AA),"AC",min(AC),"BB",BB)
