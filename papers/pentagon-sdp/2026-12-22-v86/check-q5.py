"""Exact, standard-library replay for the E32 q5 terminal support screen."""
from fractions import Fraction
from itertools import combinations

G=(498,1541,106,404,1545,1541,1541,1545,1545,498,498)
CLASSES=((0,9,10),(1,5,6),(2,),(3,),(4,7,8))
I=tuple(range(11))
FULL=(1<<11)-1
A=1537
Q=(1<<0)|(1<<2)
EDGES=[(i,j) for i,j in combinations(I,2) if (G[i]>>j)&1]
for k,block in enumerate(CLASSES):
    for i in block:
        assert G[i]==sum(1<<j for j in CLASSES[(k-1)%5]+CLASSES[(k+1)%5])
assert Fraction(2)-Fraction(293,500)>0
assert (2-Fraction(293,500))**2<2  # physical cap strictly below the replay cap

def bits(mask):
    return tuple(i for i in I if (mask>>i)&1)

def matrix(mask, earlier=0, terminal=0):
    M=[[1000*(i==j) for j in I] for i in I]
    def floor(i,j,o):
        return (o>>i)&1 and not (o>>j)&1 and (G[i]&~o).bit_count()==4
    for i,j in EDGES:
        if ((mask>>i)^(mask>>j))&1:
            w=293
        elif any(floor(i,j,o) or floor(j,i,o) for o in (earlier,terminal)):
            w=121  # 500(2 - 3a)
        else:
            w=0
        M[i][j]=M[j][i]=w
    return M

def cut(M,blocks):
    basis=[(i,b[-1]) for b in blocks for i in b[:-1]]
    return [[M[i][j]-M[i][s]-M[r][j]+M[r][s]
             for j,s in basis] for i,r in basis]

def pd(M):
    M=[r[:] for r in M]
    p=1
    for k in range(len(M)):
        d=M[k][k]
        if d<=0:
            return False
        for i in range(k+1,len(M)):
            for j in range(i,len(M)):
                v,e=divmod(d*M[i][j]-M[i][k]*M[k][j],p)
                assert not e
                M[j][i]=M[i][j]=v
        p=d
    return True

def solve(M,b):
    R=[list(map(Fraction,row))+[Fraction(v)] for row,v in zip(M,b)]
    for i in range(len(R)):
        j=next(j for j in range(i,len(R)) if R[j][i])
        R[i],R[j]=R[j],R[i]
        p=R[i][i]
        R[i]=[v/p for v in R[i]]
        for j in range(len(R)):
            if j!=i and R[j][i]:
                p=R[j][i]
                R[j]=[v-p*w for v,w in zip(R[j],R[i])]
    return [r[-1] for r in R]

def orient():
    oriented=[]
    adverse=0
    groups=(A,A|4,A|8,A|12)
    a=[int((A>>i)&1)-int((A>>10)&1) for i in I[:-1]]
    for mask in range(1024):
        M=matrix(mask)
        H=cut(M,[I])
        if pd(H):
            continue
        adverse+=1
        # Each omitted aggregate is a hyperplane in the total-zero tangent.
        assert all(pd(cut(M,[bits(b),bits(FULL^b)])) for b in groups)
        x=solve([r+[-a[i]] for i,r in enumerate(H)]+[a+[0]],[0]*10+[1])
        assert x[-1]<=0  # objective of the normalized minimum
        d=x[:10]+[-sum(x[:10])]
        assert all(sum(d[i] for i in bits(b))>0 for b in groups)
        forced={}
        for i in I:
            if pd(cut(M,[tuple(j for j in I if i!=j)])):
                assert d[i]!=0
                forced[i]=d[i]>0
        choices=[m for m in (mask,FULL^mask) if m&A and
                 all(bool((m>>i)&1)==pos for i,pos in forced.items())]
        assert len(choices)==1
        oriented.extend(choices)
    assert adverse==119 and len(set(oriented))==119
    return oriented

def screen(oriented):
    earlier=[o for o in range(FULL+1) if 2<=o.bit_count() and
             all((G[i]&~o).bit_count()>=4 for i in bits(o))]
    assert len(earlier)==89
    out=[]
    for o in earlier:
        pos=o&~Q
        neg=Q&~o
        common=o&Q
        for m in oriented:
            if (m&pos)!=pos or m&(neg|common):
                continue
            if not pd(cut(matrix(m,o,Q),[bits(FULL^common)])):
                out.append((o,m,common))
    expected=[5,9,513,516,517,520,521,1025,1028,1029,1032,1033,
              1536,1537,1540,1541,1544,1545]
    assert sorted(o for o,_,_ in out)==expected
    assert {m for _,m,_ in out}=={1544}
    assert not (1544&G[0])
    return sorted(out)

if __name__=='__main__':
    print('Adverse complementary pairs and oriented masks: 119, 119')
    print('Surviving (predecessor omission mask, sign mask, common omissions):')
    print(screen(orient()))
    print('All 18 possible predecessor charts protect the omitted A row.')
