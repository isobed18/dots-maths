"""Exact fine-Gram replay for all-order admissible rectangular zero payment."""
from fractions import Fraction as F
from itertools import product

CAP=F(577,985)
assert (2-CAP)**2==2-F(1,985**2) and CAP<F(3,5)

def clip(q):
    return [v*min(F(1),2/sum(q)) for v in q] if sum(q) else q[:]
def DR(q):
    return 2-sum(x*x for x in q)/2, 1-sum(q)/2
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def psd(M):
    Q=[list(map(F,row)) for row in M]
    for i in range(len(Q)):
        d=Q[i][i]
        assert d>=0
        if d==0:
            assert all(not Q[i][j] for j in range(i+1,len(Q)))
            continue
        for j in range(i+1,len(Q)):
            for k in range(j,len(Q)):
                Q[j][k]-=Q[i][j]*Q[i][k]/d
    return True
def coeff(M,z):
    a,b,c=M
    assert a>0
    det=a*c-b*b
    assert det>=0
    if det==0:
        assert z[1]*a==z[0]*b
        return [z[0]/a, F(0)]
    return [(c*z[0]-b*z[1])/det,(a*z[1]-b*z[0])/det]
def block(S,i,j,z):
    S[i][j]=S[j][i]=z

def check(m,k,l,r,h,U0,V0,known_zero):
    assert max(k,l)>=r+h or known_zero
    assert all(F(0)<=w<=F(7,12)<CAP for w in U0+V0)
    U,V=clip(U0),clip(V0)
    D,R=DR(U); E,T=DR(V)
    candidates=[(F(k,2)+R*R/D, 'P'),(F(l,2)+T*T/E,'Q')]
    if known_zero:
        candidates.append((F(r+h,2),'zero'))
    S,selected=max(candidates)
    t=1/(F(m,2)+S); s=1/S
    assert 0<s<=F(2,r+h)
    n=m+k+2+l
    p,q=m+k,m+k+1
    Ashore=list(range(m,p)); Bshore=list(range(q+1,n))
    M=[[F(2*(i==j)) for j in range(n)] for i in range(n)]
    for i in range(m):
        block(M,i,p,U0[i]); block(M,i,q,V0[i])
    for i in Ashore:
        block(M,i,q,F(1,3))
    for j in Bshore:
        block(M,j,p,F(1,3))
    for i,j in product(Ashore,Bshore):
        block(M,i,j,F(0) if known_zero and i<m+r and j<q+1+h else F((i+2*j)%4,8))
    law=[F(0)]*n
    if selected=='zero':
        for i in list(range(m))+Ashore[:r]+Bshore[:h]: law[i]=t/2
    else:
        raw,inp,D0,R0,shore,source=(U,U0,D,R,Ashore,p) if selected=='P' else (V,V0,E,T,Bshore,q)
        assert sum(raw)<=2
        if sum(inp)>2:
            assert R0==0
        law[source]=t*R0/D0
        for i in shore: law[i]=t/2
        for i in range(m): law[i]=t*(1-raw[i]*R0/D0)/2
    assert min(law)>=0 and sum(law)==1
    assert sum(law[i]*M[i][j]*law[j] for i in range(n) for j in range(n))<=t

    a,b=F(2,r)-s,F(2,h)-s
    hp,hq=D-s*R*R,E-s*T*T
    core=[[F(0) for j in range(4)] for i in range(4)] # means A0,B0,P,Q
    for i,w in enumerate([a,b,hp,hq]): core[i][i]=w
    block(core,0,1,-s)
    block(core,0,2,-s*R)
    block(core,0,3,s*s*T/b)
    block(core,1,2,b*R)
    block(core,1,3,-s*T)
    block(core,2,3,-dot(U,V)/2-s*R*T)
    psd(core)
    C={}
    for i in Ashore:
        ca=coeff((a,-s*R,hp),(F(2,r)*(i<m+r)-s,-s*R))
        C[i]=[ca[0],F(0),ca[1],F(0)]
    for j in Bshore:
        cb=coeff((b,-s*T,hq),(F(2,h)*(j<q+1+h)-s,-s*T))
        C[j]=[F(0),cb[0],F(0),cb[1]]
    C[p]=[F(0),F(0),F(1),F(0)]; C[q]=[F(0),F(0),F(0),F(1)]
    raw_to_j={i:[F(0)]*m for i in range(m,n)}
    raw_to_j[p]=U; raw_to_j[q]=V
    K=[[F(0) for j in range(n)] for i in range(n)]
    for i in range(m):
        K[i][i]=F(2)
        for j in range(m,n): block(K,i,j,raw_to_j[j][i])
    for i in range(m,n):
        for j in range(i,n):
            z=sum(C[i][u]*core[u][v]*C[j][v] for u in range(4) for v in range(4))
            if (i in Ashore and j in Ashore) or (i in Bshore and j in Bshore):
                z=2*(i==j)-s
            u=[x-t for x in raw_to_j[i]]; v=[x-t for x in raw_to_j[j]]
            block(K,i,j,z+dot(u,v)/2+s*sum(u)*sum(v)/4+t)
    psd([[K[i][j]-t for j in range(n)] for i in range(n)])
    cls=[0]*m+[1]*k+[2,3]+[4]*l
    for i in range(n):
        assert K[i][i]==2
        for j in range(i+1,n):
            if (cls[j]-cls[i])%5 in (0,1,4): assert K[i][j]==0
    assert all(K[i][p]<=U0[i] and K[i][q]<=V0[i] for i in range(m))
    assert all(K[i][j]==0<=M[i][j] for i,j in product(Ashore[:r],Bshore[:h]))
    return K,t,Ashore,Bshore

def pay(K,t,A,B):
    p,q=len(A),len(B)
    if not p or not q: return 0
    z=K[A[0]][B[0]]
    assert all(K[i][j]==z for i,j in product(A,B))
    if z<=0: return 0
    assert z*z*p*q<=4
    N=[[max(0,min((i+1)*q,(j+1)*p)-max(i*q,j*p)) for j in range(q)] for i in range(p)]
    assert all(sum(row)==q for row in N)
    assert all(sum(row[j] for row in N)==p for j in range(q))
    for r,i in enumerate(A):
        for h,j in enumerate(B):
            block(K,i,j,z*N[r][h])
    assert all(K[A[i]][B[j]]==0 for i,j in product(range(p),range(q)) if not N[i][j])
    return sum(x==0 for row in N for x in row)

count=marked=0
for m,k,l,r,h,case in product((2,4),(3,4,5),(3,4,5),(1,2),(1,2),range(3)):
    values=[[F(0)]*m,[F(7,12)]*m,[F(i%4,8) for i in range(m)]]
    U,V=values[case],values[(case+1)%3]
    K,t,A,B=check(m,k,l,r,h,U,V,True)
    marked+=pay(K,t,A[:r],B[h:])
    marked+=pay(K,t,A[r:],B[:h])
    marked+=pay(K,t,A[r:],B[h:])
    assert all(K[i][j]==0 for i,j in product(A[:r],B[:h]))
    psd([[z-t for z in row] for row in K])
    count+=1
print('PASS',count,'exact mixed fine Grams with',marked,'zero contrast-paid entries across all three other subrectangles')
