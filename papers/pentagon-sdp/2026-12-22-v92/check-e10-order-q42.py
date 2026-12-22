"""Exact E10 lexicographic order and B-maximal q42 uniqueness certificates."""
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

def anchored_pivot(M,live):
    """Independent first-index-anchored rational LDL."""
    r=live[0]
    H=[[Q(M[i][j]-M[i][r]-M[r][j]+M[r][r])for j in live[1:]]for i in live[1:]]
    p=[]
    for i,row in enumerate(H):
        y=row[i]
        assert y>0
        p.append(y)
        for j in range(i+1,len(H)):
            t=H[j][i]/y
            for k in range(i+1,len(H)):H[j][k]-=t*row[k]
    return min(p)
def orbit(m):
    q=tuple((m&g).bit_count()for g in groups)
    return min(q,(q[2],q[1],q[0],q[4],q[3]))
def check():
    adv,unsafe,sgn,oriented,double,fail=orient()
    assert adv==69 and len(oriented)==len(set(oriented))==63 and not double
    assert fail==[406,436,438,468,470,500]
    assert sgn=={98:30,34:11,66:11,96:11}
    neutral=0
    for m in fail:
        assert (m&(A|C|D|F))==(C|F)
        M=mat(m)
        for k in bs(full^B):
            assert pd(cut(M,bs(B&~(1<<k)),bs(full&~(B|(1<<k)))))
            neutral+=1
    assert neutral==48
    # A true normalized law has Qcapacity >=1.5+2/(1+a)>2.5,
    # by the isolated-B-triple and full D-F pair trial. Every live mass <= .5.
    cap=Q(293,500)
    assert Q(3,2)+2/(1+cap)>Q(5,2)
    legal=[o for o in range(full+1)if 2<=o.bit_count()<=5 and
           all((G[i]&~o).bit_count()>=4 for i in bs(o))]
    code={orbit(o):min(m for m in legal if orbit(m)==orbit(o))for o in legal}
    assert len(legal)==77 and sorted(code.values())==[5,9,10,34,42,98,106,144,146,148,178,242,260,261,276,404,773]
    closed={orbit(q)for q in (34,98,106,146,178,242,404,773)}
    assert len(closed)==8 and sum(orbit(o)not in closed for o in legal)==52
    q=42
    assert bs(q)==(1,3,5)
    piv=[]
    for b in fail:
        for m in (b,b^full):
            if (m&B).bit_count()!=1:continue
            for x in legal:
                if orbit(x)in closed or (x&~q)&~m or (q&~x)&m or (q&x)&m:continue
                live=bs(full^(q&x))
                M=mat(m,x,q)
                assert pd(cut(M,live))
                piv.append((m,x,anchored_pivot(M,live)))
    assert len(piv)==28 and {m for m,_,_ in piv}=={468}
    assert min(t[2]for t in piv)==Q(135257351514000,4555421425757)
    print('adverse/regular/B-neutral',adv,len(oriented),len(fail),'strict neutral walls',neutral)
    print('legal labels/orbits',len(legal),len(code),'closed orbit reps',sorted(code[o]for o in closed))
    print('q42 strict full-floor charts',len(piv),'minimum first-anchor pivot',min(t[2]for t in piv))
if __name__=='__main__':check()
