from fractions import Fraction as Q
from itertools import combinations, product

B=(1,5,6,7); C=(2,8,9); b=B[0]; D,F,A0,A1=3,4,0,10
cap, budget, scale=586,2210,1000
assert 2+12*Q(cap,scale)-4/Q(cap,scale)<Q(budget,scale)
edges=list(product(B[1:],C))
k,r=divmod(budget,cap)
assert len(edges)==9 and (k,r)==(3,452)
def cuts():
    for size in range(k+1):
        for chosen in combinations(range(len(edges)),size):
            yield [(i,cap) for i in chosen]
    for chosen in combinations(range(len(edges)),k):
        for i in range(len(edges)):
            if i not in chosen:
                yield [(j,cap) for j in chosen]+[(i,r)]
def pivots(A):
    prev=1
    for i in range(len(A)):
        p=A[i][i]
        assert p>0
        yield Q(p,prev*scale)
        for j in range(i+1,len(A)):
            for k in range(i+1,len(A)):
                v=p*A[j][k]-A[j][i]*A[i][k]
                assert v%prev==0
                A[j][k]=v//prev
        prev=p
active=[j for j in range(11) if j!=A0]
anchor=active.pop()
for fpositive in (False,True):
    out=[]
    for C0 in cuts():
        M=[[2*scale*(i==j) for j in range(11)] for i in range(11)]
        for i,j in (*product((b,),C),*product(B,(A1,)),*product(C,(D,)),(F,A1 if fpositive else D)):
            M[i][j]=M[j][i]=cap
        for e,w in C0:
            i,j=edges[e]; M[i][j]=M[j][i]=w
        P=[[M[i][j]-M[i][anchor]-M[anchor][j]+M[anchor][anchor] for j in active] for i in active]
        out.append(min(pivots(P)))
    assert len(out)==634
    print(f"Fpositive={fpositive}: {len(out)} strict tangent PD, minimum pivot {min(out)}")
