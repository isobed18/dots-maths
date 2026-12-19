#!/usr/bin/env python3
"""Exact rational regression for the analytic three-nonsingleton comparison."""
from fractions import Fraction as F
from itertools import combinations, product

CAP = F(577,985)
assert (2-CAP)**2 == 2-F(1,985**2)
def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))
def ldl(M):
    N=[row[:] for row in M]
    n=len(N)
    for i in range(n):
        assert all(N[i][j]==N[j][i] for j in range(n))
        q=N[i][i]
        assert q>=0,(i,q)
        if not q:
            assert all(N[i][j]==0 for j in range(i+1,n))
            continue
        for j in range(i+1,n):
            for h in range(j,n):
                N[j][h]=N[h][j]=N[j][h]-N[i][j]*N[i][h]/q

def gram(m,k,l,x,y,same,marked):
    base=[]
    for n2,(value,j) in enumerate(((x,0),(y,0 if same else m-1))):
        base.append([value if i==j else CAP*F(((i+n2)%3)+2,4) for i in range(m)])
    U=[[value*min(F(1),2/sum(row)) if sum(row) else value for value in row]
       for row in base]
    R=[1-sum(row)/2 for row in U]
    D=[2-dot(row,row)/2 for row in U]
    assert all(0<=r<1 for r in R) and min(D)>1
    eps=[r*r/d for r,d in zip(R,D)]
    S=max(F(k,2)+eps[0],F(l,2)+eps[1])
    t=1/(F(m,2)+S)
    s=1/S
    assert s<=1
    for j,sz in enumerate((k,l)):
        v=R[j]/D[j]
        w=[(1-a*v)/2 for a in U[j]]
        assert min(w)>0 and v>=0
        assert sum(w)+v+F(sz,2)==F(m,2)+F(sz,2)+eps[j]
        assert all(2*b+a*v==1 for a,b in zip(U[j],w))
        assert 2*v+dot(w,U[j])==1
        if sum(base[j])>2:
            assert v==0  # these altered unpaid entries have no trial mass
    W=[[F(0)]*4 for _ in range(4)]  # A, P, Q, B
    W[0][0],W[3][3]=F(2,k)-s,F(2,l)-s
    W[1][1],W[2][2]=D[0]-s*R[0]**2,D[1]-s*R[1]**2
    W[0][1]=W[1][0]=-s*R[0]
    W[1][2]=W[2][1]=-dot(U[0],U[1])/2-s*R[0]*R[1]
    W[2][3]=W[3][2]=-s*R[1]
    assert min(W[1][1],W[2][2])>0
    for i,j in ((0,1),(1,2),(2,3)):
        assert W[i][i]>=0 and W[j][j]>=0 and W[i][i]*W[j][j]>=W[i][j]**2
    # Rational chordal completion obtained by taking the unspecified residual
    # covariances across a one-site separator to be the product over variance.
    for gap in (2,3):
        for i in range(4-gap):
            j=i+gap
            W[i][j]=W[j][i]=W[i][j-1]*W[j-1][j]/W[j-1][j-1]
    ldl(W)
    raw=[[F(0)]*m,U[0],U[1],[F(0)]*m]
    loads=[1-sum(row)/2 for row in raw]
    Q=[[F(2*(i==j))-t for j in range(m)] for i in range(m)]
    for i in range(m):
        Q[i]+=[row[i]-t for row in raw]
    for i in range(4):
        Q.append([z-t for z in raw[i]]+
                 [W[i][j]+dot(raw[i],raw[j])/2+s*loads[i]*loads[j]-t for j in range(4)])
    ldl(Q)
    classes=list(range(m))+[m]*k+[m+1,m+2]+[m+3]*l
    colors=[0]*m+[1]*k+[2,3]+[4]*l
    n=len(classes)
    H=[[Q[a][b]+(2*(i==j)-F(2,k if a==m else l) if a==b and a in (m,m+3) else 0)
        for j,b in enumerate(classes)] for i,a in enumerate(classes)]
    AB_raw=Q[m][m+3]+t
    assert AB_raw<=1
    L=len(marked)
    if L:
        response=1-F(1,k)-F(1,l)+F(L,k*l)
        assert response>0
        deficit=max([F(0)]+[AB_raw-b for _,_,b in marked])
        scale=deficit/response
        if L>=2:
            assert response>=F(1,2) and scale<=2
        else:
            assert scale**2*(1-F(1,k))*(1-F(1,l))<=4
        for i in range(k):
            for j in range(l):
                d=scale*sum((F(i==a)-F(1,k))*(F(j==b)-F(1,l)) for a,b,_ in marked)
                H[m+i][m+k+2+j]-=d
                H[m+k+2+j][m+i]-=d
    ldl(H)
    required=[(i,m+k+j,base[j][i]) for j in range(2) for i in range(m)]
    required += [(m+i,m+k+2+j,b) for i,j,b in marked]
    assert all(H[i][j]<=b-t for i,j,b in required)
    assert all(H[i][i]==2-t for i in range(n))
    assert all(H[i][j]==-t for i,j in combinations(range(n),2)
               if (colors[i]-colors[j])%5 in (0,1,4))
    return any(sum(row)>2 for row in base)

def main():
    n=0
    clipped=0
    for m,k,l in ((2,2,2),(2,2,5),(2,5,2),(3,4,7),(5,3,3),(6,2,4),(8,4,4)):
        for x,y,same in product((F(0),CAP/2,CAP), (F(0),CAP/2,CAP), (False,True)):
            for matching in ([],[(0,0,F(0))],[(i,i,CAP*F(i,4)) for i in range(min(k,l))]):
                clipped+=gram(m,k,l,x,y,same,matching)
                n+=1
    assert clipped>0
    print("PASS",n,"exact rational Gram regressions;",clipped,"clipped; all long and selected pairs checked")

if __name__=="__main__":
    main()
