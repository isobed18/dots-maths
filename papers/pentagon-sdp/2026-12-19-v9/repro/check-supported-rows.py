#!/usr/bin/env python3
"""Exact rational tests for the many supported rows and weighted thin flanks."""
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
    h=len(T)
    H=[[2*int(i==j)-dot(T[i],T[j])/2 for j in range(h)] for i in range(h)]
    # Actual a1–Q and a2–Q contacts, not inflated. They are set outside.
    return H

def gram(m,k,l,r,codes,delta):
    h=r+1
    n=m+k+l+2; P,Q=m+k,m+k+1
    A=list(range(m,P)); B=list(range(Q+1,n)); J=list(range(m)); I=A[:r]
    allsites=J+A+[P,Q]+B; core=J+B; tails=I+[Q]
    inpP,inpQ,*zr=[sample(d,c) for d,c in zip([m,m]+[l]*r,codes)]
    rows=[[F(0)]*m+row for row in zr]+[inpQ+[F(0)]*l]
    H=right_law(rows)
    for j in range(r): H[r][j]=H[j][r]=delta[j]
    R=[1-sum(row)/2 for row in rows]
    feasible=[]
    caps=[[F(0)]*r+[delta[j]] for j in range(r)]+[list(delta)+[F(0)]]
    for cnt in range(h+1):
        for active in combinations(range(h),cnt):
            v=solve([[H[i][j] for j in active] for i in active],[R[i] for i in active])
            if v is None or any(x<0 for x in v):continue
            q=[F(0)]*h
            for i,x in zip(active,v):q[i]=x
            c=[(1-sum(rows[i][j]*q[i] for i in range(h)))/2 for j in range(len(core))]
            if min(c)<=0 or max(q)>F(1,2):continue
            g=[2*q[i]+dot(rows[i],c)+dot(caps[i],q) for i in range(h)]
            if any(z<1 or (q[i]>0 and z!=1) for i,z in enumerate(g)):continue
            feasible.append((sum(q)+sum(c),q,c))
    assert feasible
    total,q,corelaw=max(feasible)
    kept=[]
    for i in range(h):
        tailonly=dot(caps[i],q)
        contacts=dot(rows[i],corelaw)
        sigma=(1-tailonly)/contacts if q[i]==0 else F(1)
        assert 0<sigma<=1
        kept.append([sigma*a for a in rows[i]])
    lowered=sum(u!=v for u,v in zip(kept,rows))
    assert all(2*q[i]+dot(kept[i],corelaw)+dot(caps[i],q)==1 for i in range(h))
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

def full_gram(m,k,l,code,thin=False):
    # Fine order J,A,P,Q,B; unmodified raw matrix on every short pair.
    n=m+k+l+2; tags=[0]*m+[1]*k+[2,3]+[4]*l
    J=list(range(m)); A=list(range(m,m+k)); P=m+k;Q=m+k+1;B=list(range(Q+1,n))
    core=J+B; tails=A+[P,Q]
    M=[[F(2*(i==j)) if (tags[i]-tags[j])%5 in (0,1,4) else
        (CAP if code==0 else F(0) if code==1 else CAP*F((min(i,j)*7+max(i,j)+code)%5,4))
        for j in range(n)] for i in range(n)]
    if thin:
        assert k==2
        for j in B:
            xis=[P]+A; tot=sum(M[i][j] for i in xis)
            fac=min(F(1),(2*CAP)/tot) if tot else F(1)
            for i in xis: M[i][j]=M[j][i]=M[i][j]*fac
        assert all(sum(M[i][j] for i in tails)<=2*CAP for j in core)
        assert sum(M[i][Q]**2 for i in A)<=(2-2*CAP)**2
    L=[[M[i][j]-sum(M[i][z]*M[j][z] for z in core)/2 for j in tails] for i in tails]
    R=[1-sum(M[i][z] for z in core)/2 for i in tails]
    candidates=[]
    for qn in range(len(tails)+1):
        for supp in combinations(range(len(tails)),qn):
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


def guards():
    for r in range(3,201):
        for a in (F(2,r+1),F(2,r+2)):
            assert (2-r*a)*(2-a)-r*a*a==4-2*(r+1)*a>=0
            n=2-a-a*a/(2-a)
            assert n>r*a*a/2
            assert 4-3*a >= 2*(1-a/2)**2+a*a/(2-a)
            for j in range(r+1):
                for c in (F(0),F(1)):
                    assert (c-j*a/2)**2+j*a*a/2<=n
                if a==F(2,r+2):
                    assert j*(j+1)*a*a/2<n
        assert 2*a+(r+1)*a*a/(2-(F(r)+F(1,2))*a)<2

def main():
    global CAP
    guards()
    two=three=edits=right=0
    for r in range(3,7):
        for big in (False,True):
            CAP=F(2,r+1 if big else r+2)
            cases=((4,r+2,4),(5,r,r+3)) if big else ((4,r+1,3),(3,r,r+2))
            for (m,k,l),j in product(cases,range(9)):
                codes=[(j*(i+1)+i*i)%6 for i in range(r+2)]
                if j in (0,1):codes=[j]*(r+2)
                w=[CAP*F((j+2*i)%4,3) for i in range(r)]
                if j==1:w=[CAP]*r
                lowered,active=gram(m,k,l,r,codes,w)
                two+=1;edits+=bool(lowered);right+=bool(active)
        CAP=F(2,r+2)
        for l,j in product((2,r,r+1),range(4)):
            full_gram(3,r,l,j);three+=1
    # Test the physical-cap mixed star bound with a rational cap strictly below a.
    CAP=F(585786437,10**9)
    assert (2-CAP)**2>2
    mixed=0
    for (m,k,l),j in product(((4,4,3),(6,3,5)),range(9)):
        w=[F(1,3)]*3 if j%2 else [CAP,F(0),F(0)]
        assert sum(z*z for z in w)<=(2-3*CAP)*(2-CAP)
        gram(m,k,l,3,[(j+2*i)%6 for i in range(5)],w);mixed+=1
    for m,k,j in product((2,5),(4,5),range(5)):
        gram(m,k,2,3,[(3*j+i*i)%6 for i in range(5)],[CAP]*3);mixed+=1
    # Use 7/12 in the thin-flank inputs to stay strictly below the physical cap.
    CAP=F(7,12)
    four=0
    for m,l,j in product((2,4,7),(2,4,9,14),range(6)):
        full_gram(m,2,l,j,thin=True);four+=1
    print("PASS scalar guards for 198 row counts.")
    print("PASS",two,"glued fine Grams;",edits,"with contact edits;",right,"right trials selected.")
    print("PASS",mixed,"three-row physical-cap mixed-star fine Grams.")
    print("PASS",three,"small-flank and",four,"weighted thin-flank all-short shifted Grams.")

if __name__=="__main__": main()
