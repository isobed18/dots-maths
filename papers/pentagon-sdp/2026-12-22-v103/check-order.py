"""Exact outward cut census for the eleven-site E10 A2 B3 C2 D2 F2 parent."""
from fractions import Fraction as Q
from itertools import combinations
from collections import Counter
from json import dumps
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
I=tuple(range(11)); full=(1<<11)-1
A=1+512;B=2+32+64;C=4+256;D=8+1024;F=16+128
groups=(A,B,C,D,F)
def bs(m):return tuple(i for i in I if m>>i&1)
for k,C0 in enumerate(groups):
    assert all(G[i]==(groups[k-1]|groups[(k+1)%5])for i in bs(C0))
E=tuple((i,j)for i,j in combinations(I,2)if G[i]>>j&1)
def pd(H):
    H=[row[:]for row in H];d=1
    for i,row in enumerate(H):
        p=row[i]
        if p<=0:return False
        for j in range(i+1,len(H)):
            for k in range(i+1,len(H)):
                v,r=divmod(p*H[j][k]-H[j][i]*row[k],d);assert r==0
                H[j][k]=v
        d=p
    return True
def cut(M,*blocks):
    H=[(j,S[-1])for S in blocks for j in S[:-1]]
    return [[M[i][j]-M[u][j]-M[i][v]+M[u][v]for j,v in H]for i,u in H]
def mat(m,x=0,q=0):
    R=[[1000*(i==j)for j in I]for i in I]
    def f(o,i,j):return (o>>i&1) and not(o>>j&1) and (G[i]&~o).bit_count()==4
    for i,j in E:
        if ((m>>i)^(m>>j))&1:w=293
        else:w=121 if any(f(o,i,j)or f(o,j,i)for o in (x,q))else 0
        R[i][j]=R[j][i]=w
    return R
def solve(H,b):
    X=[list(map(Q,r))+[Q(s)]for r,s in zip(H,b)];n=len(H)
    for i in range(n):
        j=next((j for j in range(i,n)if X[j][i]),None)
        if j is None:return None
        X[i],X[j]=X[j],X[i]
        p=X[i][i];X[i]=[u/p for u in X[i]]
        for k in range(i+1,n):
            t=X[k][i];X[k]=[s-t*u for s,u in zip(X[k],X[i])]
    v=[Q(0)]*n
    for i in range(n-1,-1,-1):v[i]=X[i][-1]-sum(v[j]*X[i][j]for j in range(i+1,n))
    return v
def wall(M,b):return pd(cut(M,bs(b),bs(full^b)))
def orient():
    sections=(B,B|A,B|C,B|A|C,A,C,D,F,D|F,A|D,C|F)
    unsafe=Counter();d_signs=Counter();adv=0;out=[];double=[];fail=[]
    for m in range(1024):
        M=mat(m); H=cut(M,I)
        if pd(H):continue
        adv+=1
        for g in sections:
            if not wall(M,g):unsafe[g]+=1
        if not wall(M,B):fail.append(m);continue
        u=[(B>>i&1)-(B>>10&1)for i in I[:-1]]
        t=solve([r+[-u[i]]for i,r in enumerate(H)]+[u+[0]],[0]*10+[1])
        assert t is not None and t[-1]<=0
        d=t[:10]+[-sum(t[:10])]
        forced={i:d[i]>0 for i in I if pd(cut(M,tuple(j for j in I if i!=j)))}
        assert all(d[i] for i in forced)
        opts=[s for s in (m,m^full) if s&B and all(bool(s>>i&1)==p for i,p in forced.items())]
        if len(opts)!=1:double.append((m,opts))
        for s in opts:
            out.append(s);d_signs[s&B]+=1
    return adv,unsafe,d_signs,out,double,fail
if __name__=='__main__':
    adv,unsafe,d_signs,out,double,fail=orient()
    print('adverse pairs',adv,'bad aggregate sections',unsafe)
    print('histogram B bits',d_signs,'oriented',len(out),'ambiguous',double,'B-order failures',fail)

def terminal_q42():
    adv,unsafe,hist,ori,double,fail=orient()
    assert adv==69 and not double and len(ori)==63
    assert hist=={98:30,34:11,66:11,96:11}
    assert fail==[406,436,438,468,470,500]
    walls=0
    for m in fail:
        M=mat(m)
        assert all((m&g)==v for g,v in ((A,0),(C,C),(D,0),(F,F)))
        for i in bs(full^B):
            assert pd(cut(M,bs(B),tuple(j for j in bs(full^B) if j!=i)))
            walls+=1
    assert walls==48
    def typ(o):
        u=tuple((o&g).bit_count() for g in groups)
        return min(u,(u[2],u[1],u[0],u[4],u[3]))
    closed={typ(i) for i in (242,98,773,404,106,178,34,146)}
    legal=[o for o in range(full+1) if 2<=o.bit_count()<=5 and all((G[i]&~o).bit_count()>=4 for i in bs(o))]
    assert len(legal)==77 and len(set(map(typ,legal)))==17
    openm=[o for o in legal if typ(o) not in closed]
    assert len(openm)==52 and len(set(map(typ,openm)))==9
    q=42
    n=0
    for m in [s for u in fail for s in (u,u^full) if (s&B).bit_count()<=1]:
        for x in openm:
            if (x&~q)&~m or ((q&~x)&m) or (q&x&m):continue
            assert pd(cut(mat(m,x,q),bs(full^(q&x))))
            n+=1
    assert n==28
    print('E10: 69 adverse pairs; 63 oriented, six neutral; 48 strict non-B walls; 28/28 q42 exceptional charts PD')
if __name__=='__main__':terminal_q42()
