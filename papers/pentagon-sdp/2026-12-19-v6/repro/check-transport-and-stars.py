#!/usr/bin/env python3
"""Exact full Gram regressions for stars and transport in a pentagon rectangle."""
from fractions import Fraction as F
from itertools import combinations, product

CAP = F(7,12)
assert (2-CAP)**2 > 2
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

def gram(m,k,l,x,y,same,mode):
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
    w=Q[m][m+3]+t
    assert w<=s<=F(2,max(k,l))
    def put(C):
        assert all(not sum(row) for row in C)
        assert all(not sum(C[i][j] for i in range(k)) for j in range(l))
        for i in range(k):
            for j in range(l):
                H[m+i][m+k+2+j]+=C[i][j]
                H[m+k+2+j][m+i]+=C[i][j]
    if mode=="transport":
        Z=[[max(0,min((i+1)*l,(j+1)*k)-max(i*l,j*k))
            for j in range(l)] for i in range(k)]
        assert [sum(row) for row in Z]==[l]*k
        assert [sum(Z[i][j] for i in range(k)) for j in range(l)]==[k]*l
        marked=[(i,j,F(0)) for i in range(k) for j in range(l) if not Z[i][j]]
        assert marked
        if w>0: put([[w*(entry-1) for entry in row] for row in Z])
    elif mode=="weighted-row":
        # A fully marked row with positive, unequal paid caps; other rows free.
        assert max(k,l)>=5
        U=[F(1)+F(1,4)*(2*j-(l-1))/(l-1) for j in range(l)]
        assert min(U)>0 and sum(U)==l
        Z=[U]+[[(k-u)/(k-1) for u in U] for i in range(k-1)]
        marked=[(0,j,max(F(0),w)*u) for j,u in enumerate(U)]
        assert all(0<=value<=CAP for _,_,value in marked)
        if w>0: put([[w*(entry-1) for entry in row] for row in Z])
    else:
        h=mode
        assert 1<=h<l
        row=k-1
        targets=set(range(h))
        marked=[(row,j,CAP*F(j,2*l)) for j in sorted(targets)]
        delta=max(F(0),max(w-b for _,_,b in marked))
        den=(1-F(1,k))*(1-F(h,l))
        assert h*delta**2/den<=4
        put([[-delta/den*(F(i==row)-F(1,k))*(F(j in targets)-F(h,l))
              for j in range(l)] for i in range(k)])
    ldl(H)
    required=[(i,m+k+j,base[j][i]) for j in range(2) for i in range(m)]
    required += [(m+i,m+k+2+j,b) for i,j,b in marked]
    assert all(H[i][j]<=b-t for i,j,b in required)
    assert all(H[i][i]==2-t for i in range(n))
    assert all(H[i][j]==-t for i,j in combinations(range(n),2)
               if (colors[i]-colors[j])%5 in (0,1,4))
    return any(sum(row)>2 for row in base)

def full_row(m,k,l,case):
    # Fine order J,A,P,Q,B; distinguished row i is first A site.
    n=m+k+l+2
    P,Q=m+k,m+k+1
    B=list(range(Q+1,n))
    A=list(range(m,m+k))
    u=[CAP*F((j%2)+2,3) for j in range(m)]
    v=[CAP*F(((j+1)%2)+2,3) for j in range(m)]
    b=[CAP*F(j,2*l) for j in range(l)]
    if case=="zero-star": b=[F(0)]*l
    if case=="positive-duplicate":
        b=[F(1,8*l)]*l
        v=[F(1,8*m)]*m
        theta=F(1,2)
        assert theta*sum(b)+(1-theta)*sum(v)<=(2-CAP)*theta*(1-theta)
    if case=="zero-q": v=[F(0)]*m
    def clip(x):
        sm=sum(x)
        return [a*min(F(1),2/sm) if sm else a for a in x]
    def law(x):
        r=1-sum(x)/2
        d=2-dot(x,x)/2
        return r,d,r*r/d
    up=clip(u)
    uq=clip(v)
    rb,db,eb=law(clip(b))
    rp,dp,ep=law(up)
    if case=="both-saturated":
        assert sum(u)>=2 and sum(v)>=2
        S=max(F(k,2),F(l,2)+eb)
        t=1/(F(m,2)+S)
        s=1/S
        g=clip(b)
        W=[[2*(i==j)-s for j in range(k+l+2)] for i in range(k+l+2)]
        for i in range(1,k):
            for j in range(l):
                W[i][k+2+j]=W[k+2+j][i]=(-s)*(g[j]-s)/(2-s)
        for j in range(l):
            W[0][k+2+j]=W[k+2+j][0]=g[j]-s
        for i in (k,k+1):
            for j in [*range(k),*range(k+2,k+l+2)]:
                W[i][j]=W[j][i]=F(0)
        for i,j in product((k,k+1),repeat=2):
            W[i][j]=2*(i==j)-dot((up,uq)[i-k],(up,uq)[j-k])/2
        ldl(W)
        rows=[[F(0)]*m for i in range(k)]+[up,uq]+[[F(0)]*m for j in range(l)]
        R=[1-sum(row)/2 for row in rows]
        H=[[2*(i==j)-t for j in range(m)]+[row[i]-t for row in rows] for i in range(m)]
        H += [[a-t for a in rows[i]]+[W[i][j]+dot(rows[i],rows[j])/2+s*R[i]*R[j]-t
                                    for j in range(k+l+2)] for i in range(k+l+2)]
    else:
        S=F(k,2)+ep
        if case in ("zero-star","zero-q","positive-duplicate"): S=max(S,F(l+1,2))
        else: assert k>=l+1
        t=1/(F(m,2)+S)
        assert t<=F(2,m+l+1)
        block=list(range(m))+A+[P]
        H=[[F(0)]*n for _ in range(n)]
        for i in block:
            for j in block:
                f=up[j] if i==P and j<m else up[i] if j==P and i<m else 0
                H[i][j]=2*(i==j)+f-t
        overlap=[*range(m),m]
        for i in B:
            for j in B: H[i][j]=2*(i==j)-t
            for j in overlap: H[i][j]=H[j][i]=-t
        for i in [*A[1:],P]:
            x=[H[i][j] for j in overlap]
            # <x,(2I-tJ)^(-1)(-t1)> across the common separator.
            f=-t*sum(x)/(2-(m+1)*t)
            for j in B: H[i][j]=H[j][i]=f
        for i in range(n):
            if i!=Q: H[Q][i]=H[i][Q]=H[m][i]
        H[Q][Q]=2-t
    ldl(H)
    colors=[0]*m+[1]*k+[2,3]+[4]*l
    assert all(H[i][i]==2-t for i in range(n))
    assert all(H[i][j]==-t for i,j in combinations(range(n),2)
               if (colors[i]-colors[j])%5 in (0,1,4))
    assert all(H[P][j]<=u[j]-t and H[Q][j]<=v[j]-t for j in range(m))
    assert all(H[m][j]<=a-t for j,a in zip(B,b))

def joint_row(m,k,l,kind,delta):
    n=m+k+l+2
    P,Q=m+k,m+k+1
    A=list(range(m,m+k))
    i=A[0]
    B=list(range(Q+1,n))
    def new_input(d,j):
        return ([F(0)]*d if j==0 else [CAP]*d if j==1 else
                [min(CAP,F(2,d))]*d if j==2 else
                [CAP*F((3*a+1)%7,6) for a in range(d)] if j==3 else
                [CAP if a==0 else F(0) for a in range(d)])
    choices=((0,0,0),(1,1,1),(2,2,2),(3,4,0),(3,4,1),(1,4,2),
             (4,1,3),(1,0,1),(4,3,1),(0,3,4),(2,0,4),(0,2,4))
    ia,ib,ic=choices[kind]
    rows=[new_input(m,ia),new_input(m,ib),new_input(l,ic)]
    def clip(v):
        total=sum(v)
        return [min(F(1),2/total)*a if total else a for a in v]
    x,y,zr=map(clip,rows)
    r,u,v=[1-sum(row)/2 for row in (x,y,zr)]
    dx,dy,dz=[2-dot(row,row)/2 for row in (x,y,zr)]
    w=min(delta,dy*v/u,dz*u/v) if u*v else F(0)
    det=dz*dy-w*w
    iz,qz=(dy*v-w*u)/det,(dz*u-w*v)/det
    assert min(iz,qz)>=0
    assert w<=delta and (w==delta or iz*qz==0)
    assert (x==rows[0] or r==0) and (y==rows[1] or qz==0) and (zr==rows[2] or iz==0)
    T0=F(k,2)+r*r/dx
    T1=F(l,2)+v*iz+u*qz
    t=1/(F(m,2)+max(T0,T1))
    s=1/max(T0,T1)
    # Check both exact supported laws on the original fine input, rather than
    # just the trial values computed from clipped rows.
    trial0=A+list(range(m))+[P]
    mass0=[F(1,2)]*k+[(1-co*r/dx)/2 for co in x]+[r/dx]
    trial1=list(range(m))+B+[i,Q]
    mass1=[(1-co*qz)/2 for co in y]+[(1-co*iz)/2 for co in zr]+[iz,qz]
    obsP={(j,P):a for j,a in enumerate(rows[0])}
    obsQ={(j,Q):a for j,a in enumerate(rows[1])}
    obsB={(i,j):a for j,a in zip(B,rows[2])}
    pairs={**obsP,**obsQ,**obsB,(i,Q):delta}
    for inds,mass,uS in ((trial0,mass0,T0),(trial1,mass1,T1)):
        total=sum(mass)
        assert min(mass)>=0 and total==F(m,2)+uS
        energy=2*sum(a*a for a in mass)
        energy+=2*sum(mass[g]*mass[h]*pairs.get(tuple(sorted((inds[g],inds[h]))),0)
                      for g,h in combinations(range(len(inds)),2))
        assert energy==total and 1/total>=t
    uJ={j:[F(0)]*m for j in range(m,n)}
    uJ[P]=x
    uJ[Q]=y
    R={j:1-sum(a)/2 for j,a in uJ.items()}
    def corr(a,b,raw):
        return raw-dot(uJ[a],uJ[b])/2-s*R[a]*R[b]
    raw={(a,b):F(0) for a,b in combinations(range(m,n),2)}
    raw.update({(a,a):F(2) for a in range(m,n)})
    raw.update({(i,b):a for b,a in zip(B,zr)})
    raw[i,Q]=w
    W={}
    def value(a,b):return W.get(tuple(sorted((a,b))))
    def write(a,b,value2):
        pair=tuple(sorted((a,b)))
        if pair in W: assert W[pair]==value2
        W[pair]=value2
    def add(clique):
        prev=sorted({a for pair in W for a in pair})
        common=[a for a in clique if a in prev]
        new=[a for a in clique if a not in prev]
        for p,a in enumerate(clique):
            for b in clique[p:]:
                write(a,b,corr(a,b,raw[tuple(sorted((a,b)))]))
        ldl([[value(a,b) for b in clique] for a in clique])
        if not prev: return
        assert len(common)==2
        c,d=common
        lo,mid,hi=value(c,c),value(c,d),value(d,d)
        det0=lo*hi-mid*mid
        assert lo>0 and det0>=0
        for a in new:
            for b in prev:
                if b in common: continue
                p,q=value(a,c),value(a,d)
                u0,v0=value(b,c),value(b,d)
                if det0:
                    f=(p*(hi*u0-mid*v0)+q*(lo*v0-mid*u0))/det0
                else:
                    assert q*lo==p*mid and v0*lo==u0*mid
                    f=p*u0/lo
                write(a,b,f)
    add([i,P,Q]);add(A+[P]);add([i,Q]+B)
    outside=list(range(m,n))
    ldl([[value(a,b) for b in outside] for a in outside])
    H=[[2*(a==b)-t for b in range(m)]+[uJ[b][a]-t for b in outside] for a in range(m)]
    H += [[co-t for co in uJ[a]]+[value(a,b)+dot(uJ[a],uJ[b])/2+s*R[a]*R[b]-t
                                    for b in outside] for a in outside]
    ldl(H)
    colors=[0]*m+[1]*k+[2,3]+[4]*l
    assert all(H[a][a]==2-t for a in range(n))
    assert all(H[a][b]==-t for a,b in combinations(range(n),2)
               if (colors[a]-colors[b])%5 in (0,1,4))
    assert all(H[a][b]<=c-t for (a,b),c in pairs.items())
    return w<delta

def main():
    count={"transport":0,"star":0,"weighted-row":0}
    clipped=0
    for m,k,l in ((2,2,2),(2,2,5),(2,5,2),(3,4,7),(5,3,3),(6,2,4),(8,4,4)):
        modes=["transport"]+list(range(1,(l-1 if k>=l else l-2)+1))
        if max(k,l)>=5: modes+=["weighted-row"]
        for x,y,same in product((F(0),CAP/2,CAP),(F(0),CAP/2,CAP),(False,True)):
            for mode in modes:
                clipped+=gram(m,k,l,x,y,same,mode)
                count["star" if isinstance(mode,int) else mode]+=1
    # Fixed-coarse sharpness example when source shore 2, target shore 3.
    k,l,h=2,3,2
    w=F(2,max(k,l))
    assert h*w*w/((1-F(1,k))*(1-F(h,l)))==F(16,3)>4
    assert clipped>0
    print("PASS",sum(count.values()),"exact fine Grams:",count,"clipped cases:",clipped)
    nfull=0
    for m,k,l in ((5,2,3),(5,3,2),(6,4,4),(8,7,5),(10,4,8)):
        for case in ("both-saturated","zero-star","zero-q","positive-duplicate")+(("larger-source",) if k>l else ()):
            full_row(m,k,l,case)
            nfull+=1
    print("PASS", nfull, "exact fine Grams for simpler full-row subcases")
    n=lowered=0
    for m,k,l in ((2,2,2),(3,2,5),(5,3,2),(5,4,4),(7,2,4),(9,7,3)):
        for kind,delta in product(range(12),(F(0),CAP/2,CAP)):
            lowered+=joint_row(m,k,l,kind,delta)
            n+=1
    assert lowered>0
    print("PASS",n,"exact joint full-row Grams; clipped iQ contact in",lowered,"cases")

if __name__=="__main__":
    main()
