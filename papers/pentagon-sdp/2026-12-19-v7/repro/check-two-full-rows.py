#!/usr/bin/env python3
"""Exact rational tests for the coupled two-full-row comparison."""
from fractions import Fraction as F
from itertools import combinations, product
CAP=F(7,12)
assert (2-CAP)**2>2

def dot(x,y): return sum((a*b for a,b in zip(x,y)),F(0))

def solve(M,b):
    n=len(b)
    H=[list(row)+[z] for row,z in zip(M,b)]
    piv=[]
    for j in range(n):
        p=next((i for i in range(len(piv),n) if H[i][j]),None)
        if p is None: continue
        r=len(piv)
        H[r],H[p]=H[p],H[r]
        d=H[r][j]
        H[r]=[x/d for x in H[r]]
        for i in range(n):
            if i!=r and H[i][j]:
                v=H[i][j]
                H[i]=[x-v*y for x,y in zip(H[i],H[r])]
        piv.append(j)
    if any(H[i][-1] for i in range(len(piv),n)): return None
    out=[F(0)]*n
    for i,j in enumerate(piv):out[j]=H[i][-1]
    assert [dot(row,out) for row in M]==list(b)
    return out

def ldl(M):
    H=[list(row) for row in M]
    n=len(H)
    for i in range(n):
        z=H[i][i]
        assert z>=0
        if not z:
            assert all(H[i][j]==0 for j in range(i+1,n))
            continue
        for j in range(i+1,n):
            for k in range(j,n):
                H[j][k]=H[k][j]=H[j][k]-H[i][j]*H[i][k]/z

def sample(n,code):
    if code==0:return [F(0)]*n
    if code==1:return [CAP]*n
    if code==2:return [min(CAP,F(2,n))]*n
    if code==3:return [CAP*F((3*i+1)%7,6) for i in range(n)]
    if code==4:return [CAP if i%2 else F(0) for i in range(n)]
    return [CAP if i%2==0 else F(0) for i in range(n)]

def right_law(T):
    H=[[2*int(i==j)-dot(T[i],T[j])/2 for j in range(3)] for i in range(3)]
    # Actual a1–Q and a2–Q contacts, not inflated. They are set outside.
    return H

def gram(m,k,l,codes,delta):
    n=m+k+l+2; P,Q=m+k,m+k+1
    A=list(range(m,P)); B=list(range(Q+1,n)); J=list(range(m)); I=A[:2]
    allsites=J+A+[P,Q]+B; core=J+B; tails=I+[Q]
    inpP,inpQ,B1,B2=[sample(d,c) for d,c in zip((m,m,l,l),codes)]
    rows=[[F(0)]*m+B1,[F(0)]*m+B2,inpQ+[F(0)]*l]
    H=right_law(rows)
    H[0][2]=H[2][0]=delta[0];H[1][2]=H[2][1]=delta[1]
    R=[1-sum(row)/2 for row in rows]
    feasible=[]
    caps=[[F(0),F(0),delta[0]],[F(0),F(0),delta[1]],[delta[0],delta[1],F(0)]]
    for cnt in range(4):
        for active in combinations(range(3),cnt):
            v=solve([[H[i][j] for j in active] for i in active],[R[i] for i in active])
            if v is None or any(x<0 for x in v):continue
            q=[F(0)]*3
            for i,x in zip(active,v):q[i]=x
            c=[(1-sum(rows[i][j]*q[i] for i in range(3)))/2 for j in range(len(core))]
            if min(c)<=0 or max(q)>F(1,2):continue
            g=[2*q[i]+dot(rows[i],c)+dot(caps[i],q) for i in range(3)]
            if any(z<1 or (q[i]>0 and z!=1) for i,z in enumerate(g)):continue
            feasible.append((sum(q)+sum(c),q,c))
    assert feasible
    total,q,corelaw=max(feasible)
    kept=[]
    for i in range(3):
        tailonly=dot(caps[i],q)
        contacts=dot(rows[i],corelaw)
        sigma=(1-tailonly)/contacts if q[i]==0 else F(1)
        assert 0<sigma<=1
        kept.append([sigma*a for a in rows[i]])
    lowered=sum(u!=v for u,v in zip(kept,rows))
    assert all(2*q[i]+dot(kept[i],corelaw)+dot(caps[i],q)==1 for i in range(3))
    pR=inpP
    if sum(pR)>2:pR=[2*a/sum(inpP) for a in pR]
    rp=1-sum(pR)/2;dp=2-dot(pR,pR)/2
    totalL=F(m+k,2)+rp*rp/dp
    t=1/max(totalL,total)
    s=t/(1-m*t/2)
    # Explicit normalized trial energy receipts on the input, including trimming.
    original={}
    def key(a,b):return tuple(sorted((a,b)))
    def rawput(a,b,c):original[key(a,b)]=c
    for j in J:rawput(j,P,inpP[j])
    for a,vec in zip(tails,rows):
        for j,z in zip(core,vec):rawput(a,j,z)
    for a,w in zip(I,delta):rawput(a,Q,w)
    lawL=[(1-u*rp/dp)/2 for u in pR]+[F(1,2)]*k+[rp/dp]
    for verts,law,den in ((J+A+[P],lawL,totalL),(core+tails,corelaw+q,total)):
        assert all(a>=0 for a in law) and sum(law)==den
        e=2*sum(a*a for a in law)+2*sum(law[i]*law[j]*original.get(key(verts[i],verts[j]),F(0))
                                        for i,j in combinations(range(len(verts)),2))
        assert e==den
    raw={}
    for i in allsites:raw[i,i]=F(2)
    for a,vec in zip(tails,kept):
        for j,z in zip(core,vec):
            if a!=j:raw[key(a,j)]=z
    for j,v in zip(J,pR):raw[key(j,P)]=v
    for a,w in zip(I,delta):raw[key(a,Q)]=w
    out=[*A,P,Q,*B]
    u={i:[raw.get(key(i,j),F(0)) for j in J] for i in out}
    const={i:1-sum(v)/2 for i,v in u.items()}
    W={}
    def gl(cl):
        base=sorted({a for p in W for a in p})
        over=[a for a in cl if a in base]
        new=[a for a in cl if a not in base]
        old={p:W[p] for p in W}
        for a,b in combinations(cl,2):
            p=key(a,b);z=raw.get(p,F(0))-dot(u[a],u[b])/2-s*const[a]*const[b]
            assert p not in W or W[p]==z
            W[p]=z
        for a in cl:
            z=2-dot(u[a],u[a])/2-s*const[a]**2
            assert (a,a) not in W or W[a,a]==z
            W[a,a]=z
        ldl([[W[key(a,b)] for b in cl] for a in cl])
        for a in new:
            if not over: continue
            v=solve([[W[key(i,j)] for j in over] for i in over],[W[key(a,i)] for i in over])
            assert v is not None
            for b in base:
                if b not in over:W[key(a,b)]=dot(v,[old[key(b,i)] for i in over])
    gl(I+[P,Q]);gl(A+[P]);gl(B+I+[Q])
    ldl([[W[key(a,b)] for b in out] for a in out])
    K=[[2*(i==j)-t for j in J]+[u[a][i]-t for a in out] for i in J]
    K += [[c-t for c in u[a]]+[W[key(a,b)]+dot(u[a],u[b])/2+s*const[a]*const[b]-t
                                  for b in out] for a in out]
    ldl(K)
    tags=[0]*m+[1]*k+[2,3]+[4]*l
    assert all(K[i][i]==2-t for i in range(n))
    assert all(K[i][j]==-t for i,j in combinations(range(n),2) if (tags[i]-tags[j])%5 in (0,1,4))
    assert all(K[i][j]<=value-t for (i,j),value in original.items())
    return lowered,(total>=totalL)

def balanced(m,code):
    # Fine order J,A,P,Q,B; unmodified raw matrix on every short pair.
    n=m+6; tags=[0]*m+[1,1,2,3,4,4]
    J=list(range(m)); A=[m,m+1]; P=m+2;Q=m+3;B=[m+4,m+5]
    core=J+B; tails=A+[P,Q]
    M=[[F(2*(i==j)) if (tags[i]-tags[j])%5 in (0,1,4) else
        (CAP if code==0 else F(0) if code==1 else CAP*F((min(i,j)*7+max(i,j)+code)%5,4))
        for j in range(n)] for i in range(n)]
    L=[[M[i][j]-sum(M[i][z]*M[j][z] for z in core)/2 for j in tails] for i in tails]
    R=[1-sum(M[i][z] for z in core)/2 for i in tails]
    candidates=[]
    for qn in range(5):
        for supp in combinations(range(4),qn):
            sol=solve([[L[i][j] for j in supp] for i in supp],[R[i] for i in supp])
            if sol is None or min(sol,default=F(0))<0:continue
            x=[F(0)]*n
            for i,v in zip(supp,sol):x[tails[i]]=v
            for j in core:x[j]=(1-sum(M[j][i]*x[i] for i in tails))/2
            if min(x)<0:continue
            mx=[dot(row,x) for row in M]
            if any(v<1 or (x[i]>0 and v!=1) for i,v in enumerate(mx)):continue
            candidates.append((sum(x),x,mx))
    assert candidates
    total,x,mx=max(candidates)
    scale=[F(1) if x[i] else 1/mx[i] for i in range(n)]
    Z=[[M[i][j]*scale[i]*scale[j] if i!=j else F(2) for j in range(n)] for i in range(n)]
    assert all(dot(row,x)==1 for row in Z)
    assert sum(x[i]*dot(row,x) for i,row in enumerate(M))==total
    ldl(Z)
    t=1/total
    ldl([[v-t for v in row] for row in Z])
    assert all(Z[i][j]<=M[i][j] for i,j in combinations(range(n),2))
    return any(f<1 for f in scale)

def main():
    n=lowered=right=0
    inputs=((0,0,0,0),(1,1,1,1),(3,1,4,5),(2,3,1,1),(1,0,1,0),(4,2,3,0),
            (5,3,4,1),(1,1,1,3),(0,2,0,3),(2,0,4,4),(4,5,4,2))
    for (m,k,l),codes,delta in product(((2,3,2),(3,3,3),(5,2,4),(5,4,2),(6,4,5),(8,3,7)),inputs,
                                      ((F(0),F(0)),(CAP,F(0)),(F(0),CAP),(CAP,CAP))):
        lo,active=gram(m,k,l,codes,delta)
        n+=1;lowered+=bool(lo);right+=bool(active)
    print("PASS",n,"exact fine Grams;",lowered,"with inactive-tail edits;",right,"with right trial selected")
    extra=[balanced(m,code) for m,code in product((2,3,4,5,7,10),range(13))]
    print("PASS",len(extra),"exact balanced all-short Grams;",sum(extra),"with edits")

if __name__=="__main__":main()
