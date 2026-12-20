"""Scout verified rational row contradictions in an outer contact box."""
import gzip,json,sys
from itertools import combinations
from collections import Counter
G=(242,773,1162,788,1033,1793,1793,773,234,234,116)
n=11; C=10**6
E=[(i,j) for i,j in combinations(range(n),2) if (G[i]>>j)&1]
direct=[(e,j,i) for e,(i,j) in enumerate(E)]+[(e,i,j) for e,(i,j) in enumerate(E)]
def rows(T,W,X,clauses=(),pairmc=True):
    m=len(T); ne=len(E); nd=len(direct); off=m*n+ne; k=off+m*nd
    A=[]; b=[]
    bit=lambda x,i:(x>>i)&1
    def add(row,q):
        r={}
        for i,c in row:
            if c:r[i]=r.get(i,0)+c
        A.append({i:c for i,c in r.items() if c});b.append(q)
    def le(x,l,u):
        add([(x,C)],u)
        if l:add([(x,-C)],-l)
    def pl(z,ax,ay,Ax,Ay,loX,hiX,loY,hiY):
        # x is a linear form ax, y is a linear form ay; z is their product.
        # Scale every linear coefficient by the common integer C and all RHS outwards.
        for u,v,sg in [(loX,loY,1),(hiX,hiY,1),(hiX,loY,-1),(loX,hiY,-1)]:
            # z >= u*y+v*x-u*v for sg=+1; reverse for sg=-1.
            add([(j,sg*v*c) for j,c in ax]+[(j,sg*u*c) for j,c in ay]+[(j,-sg*C*c) for j,c in z],(sg*u*v+C-1)//C)
    for a in range(m):
        L,U=X[a]
        for j in range(n):
            le(a*n+j,L[j],U[j])
        contacts=[[(a*n+i,2*C)] for i in range(n)]
        for h,(e,j,i) in enumerate(direct):
            t=off+a*nd+h
            le(t,(W[0][e]*L[j])//C,(W[1][e]*U[j]+C-1)//C)
            pl([(t,1)],[(m*n+e,1)],[(a*n+j,1)],None,None,W[0][e],W[1][e],L[j],U[j])
            contacts[i].append((t,C))
        for i,row in enumerate(contacts):
            add([(j,-v) for j,v in row],-C)
            if not bit(T[a][1],i):add(row,C)
    for e,(l,u) in enumerate(zip(*W)):le(m*n+e,l,u)
    for a,b0 in combinations(range(m),2):
        Y,YU=X[a];Z,ZU=X[b0]
        w=[(a*n+i,C) for i in range(n)]+[(b0*n+i,-C)for i in range(n)]
        add(w,0);add([(i,-x)for i,x in w],0)
        ts=next((tail for i,j,*tail in clauses if (i,j)==(a,b0)),[[]])
        chart=ts[0]
        if len(ts)>1:
            bud=ts[1];t=sum(c*u for c,u in zip(bud,W[1]))
            add([(m*n+e,-c)for e,c in enumerate(bud)],C-t//C)
        signs=[]
        for j in range(n):
            sign={bit(s,j) for s in chart}
            signs.append(next(iter(sign)) if len(sign)==1 else None)
            if sign=={1}:add([(a*n+j,C),(b0*n+j,-C)],0)
            if sign=={0}:add([(b0*n+j,C),(a*n+j,-C)],0)
        if pairmc:
            for h,(e,j,i) in enumerate(direct):
                l=Z[j]-YU[j];u=ZU[j]-Y[j]
                if signs[j]==1:l=max(l,0)
                if signs[j]==0:u=min(u,0)
                pl([(off+b0*nd+h,1),(off+a*nd+h,-1)],[(m*n+e,1)],[(b0*n+j,1),(a*n+j,-1)],None,None,W[0][e],W[1][e],l,u)
    return A,b,k

def child(K,row):
    T,(W,X),S=row
    A,b,n=rows(T,W,X,S)
    yy=[0]*n; B=0
    used=set()
    for i,w in K:
        assert i not in used and 0<=i<len(A) and isinstance(w,int) and w>0
        used.add(i);B+=w*b[i]
        for j,v in A[i].items():yy[j]+=w*v
    return yy,B

def deletion(src, dst, records):
    data=json.load(open(src)); removed=set()
    for i,Y,gap in records:
        assert i not in removed and 0<=i<len(data)
        yy,B=child(Y,data[i])
        z=sum(min(0,v)for v in yy)-B
        assert z==gap and gap>0
        removed.add(i)
    out=[row for i,row in enumerate(data) if i not in removed]
    json.dump(out,open(dst,'w'))
    return len(out)

def tighten(src, dst, records):
    data=json.load(open(src));out=[]
    assert len(records)==len(data)
    for row,bounds in zip(data,records):
        T,(W0,X0),S=row; m=len(T)
        W=[x[:]for x in W0];X=[[l[:],u[:]]for l,u in X0]
        for j,sense,q,Y in bounds:
            assert 0<=j<11*m+len(E) and sense in (1,-1)
            yy,B=child(Y,row)
            B-=sum(min(0,x)for i,x in enumerate(yy)if i!=j)
            v=yy[j]; assert v*sense<0
            d=j-11*m
            box,k=(W,d) if d>=0 else (X[j//11],j%11)
            if sense==1:
                assert q==B*C//v and q>=box[0][k]
                box[0][k]=q
            else:
                assert q==(B*C+v-1)//v and q<=box[1][k]
                box[1][k]=q
        assert all(a<=b for B in [W]+X for a,b in zip(*B))
        out.append([T,[W,X]])
    json.dump(out,open(dst,'w'))
    return len(out)

if __name__=='__main__':
    cert=json.load(gzip.open('rational-certificates.json.gz','rt'))
    stage=sys.argv[1]
    if stage=='main':
        assert deletion('refine-1.json.clauses.json','refine-1.json.clauses.json.left.json',cert['main'])==153
        print('77 exact LP exclusions')
    elif stage=='tight0':
        assert tighten('triples.json','triple-weights.json',cert['bound0'])==3
        print('exact directed bounds for three triple families')
    elif stage=='tight1':
        assert tighten('triple-weights.json.clauses.json','triple-step-1.json',cert['bound1'])==1
        print('exact directed bounds for one triple family')
    elif stage=='final':
        assert deletion('triple-step-1.json.clauses.json','unresolved.json',cert['final'])==0
        print('final exact exclusion, no all-fill-2 family survives')
    else:raise ValueError(stage)
