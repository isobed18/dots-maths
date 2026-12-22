"""Exact q34 terminal bridge pressure/ellipsoid screen using pinned v74 primitives."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from runpy import run_path
from collections import Counter, defaultdict
from hashlib import sha256
v74=Path(__file__).with_name('check-q5-v74.py')
assert sha256(v74.read_bytes()).hexdigest()=='4c5ae8eadf1d82e011e83f9e2fa70485fed39e0611c25e635ec7106380d7e367'
z=run_path(str(v74))
bits, FULL, G=z['bits'],z['FULL'],z['G']
a,d=F(293,500),F(43,125)
Q=34
A={0,9,10}; B0={6}; F0={4,7,8}; Y=B0|F0
B=B0|{1,5}; FF=F0
# x in one of these patterns proves SPN by an already unconditional orbit theorem.
# Tuple is (omitted B count, omitted C, omitted D, omitted F count), up to reversal.
closed={(0,0,0,3),(0,1,0,2),(0,1,0,3),(1,0,0,2),(1,0,0,3),(2,0,0,2)}
# A linear form on full coordinates, restricted to the last-index-anchored total-zero basis.
def tangent(row,I):return [row[i]-row[I[-1]] for i in I[:-1]]
def dot(u,v):return sum(a*b for a,b in zip(u,v))
def conj(u):return tuple(-x for x in u)
def solve(A,b):
    M=[list(map(F,row))+[F(y)] for row,y in zip(A,b)]; n=len(M)
    for i in range(n):
        j=next((j for j in range(i,n)if M[j][i]),None)
        if j is None:return None
        M[i],M[j]=M[j],M[i]
        p=M[i][i];M[i]=[x/p for x in M[i]]
        for j in range(n):
            if j!=i and M[j][i]:
                t=M[j][i];M[j]=[x-t*y for x,y in zip(M[j],M[i])]
    return tuple(u[-1] for u in M)
def lower(H,A,rows):
    n=len(A)
    # Feasible active-set affine-stationary points include the global minimum.
    best=None
    for k in range(len(rows)+1):
        for active in combinations(rows,k):
            L=[A,*active]
            B=[list(H[i])+[-v[i]for v in L]for i in range(n)]
            B.extend([list(v)+[F(0)]*len(L)for v in L])
            x=solve(B,[0]*n+[1]+[0]*k)
            if x is None:continue
            x=x[:n]
            if any(dot(v,x)<0 for v in rows):continue
            f=sum(dot(w,x)*x_i for w,x_i in zip(H,x))
            best=f if best is None else min(best,f)
    return best

def bridges():
    charts=[]; stats=Counter(); survivors=defaultdict(list)
    orient=z['orient']()
    assert len(z['screen'](orient))==18
    assert Counter(m&1537 for m in orient)=={1537:92,1536:9,513:9,1025:9}
    masks=[o for o in range(FULL+1) if 2<=o.bit_count()<=4
           and all((G[i]&~o).bit_count()>=4 for i in bits(o))]
    assert len(masks)==82
    cover=Counter()
    minimum=None
    names=set()
    for o in masks:
        O=set(bits(o))
        if not O&Y:continue
        assert O.isdisjoint(A)
        typ=(len(O&B),int(2 in O),int(3 in O),len(O&FF))
        typ=min(typ,typ[::-1])
        pos=o&~Q;neg=Q&~o;common=o&Q; I=bits(FULL^common)
        for mask in orient:
            if mask&pos!=pos or mask&(neg|common):continue
            M=z['matrix'](mask,o,Q)
            H=z['cut'](M,[I])
            if z['pd'](H):continue
            if typ in closed:
                cover['previous unconditional orbit']+=1;continue
            assert o.bit_count()==2
            if O&{1,0}:
                cover['one marked endpoint omitted: SM3.2']+=1;continue
            names.add(o)
            charts.append((o,mask)); bs=[]
            if O&B0:bs.append(tuple(sorted(A|{2})))
            if O&F0:bs.append(tuple(sorted(A|{3})))
            # Nonzero q-to-x bridge pressure loss forces one strictly negative
            # neighbor (so merely all-positive assigned masks are impossible).
            if any(all(mask>>i&1 for i in J) for J in bs):
                stats['componentwise']+=1;continue
            # H may have same-sign floors; independently check strict curvature at fixed A.
            if not z['pd'](z['cut'](M,[tuple(i for i in I if i in A),tuple(i for i in I if i not in A)])):
                M=z['matrix'](mask)
                H=z['cut'](M,[I])
                assert z['pd'](z['cut'](M,[tuple(i for i in I if i in A),tuple(i for i in I if i not in A)]))
                stats['base fallback']+=1
            aform=tangent([int(i in A)for i in range(11)],I)
            sets=[[tangent([d*(i==j)-a*(i in J) for i in range(11)],I) for j in J]for J in bs]
            good=True
            for Q0 in product(*sets):
                result=lower(H,aform,Q0)
                if result is None:
                    stats['infeasible donor charts']+=1;continue
                stats['feasible donor charts']+=1
                minimum=result if minimum is None else min(minimum,result)
                if result<=0:good=False
            if good:stats['pressure + sign-cut ellipsoid']+=1
            else:survivors[o].append(mask)
    assert names=={20,48,72,80,96,132,144,160,192,260,272,288,320,384}
    assert cover=={'one marked endpoint omitted: SM3.2':16,'previous unconditional orbit':36}
    assert len(charts)==96 and stats['componentwise']==45 and stats['pressure + sign-cut ellipsoid']==51
    assert stats['feasible donor charts']==240 and not survivors
    assert minimum==F(19126092253371261013,82316560993260500)>0
    assert (2+3*a)*(4-2/a)==F(80797,36625)<F(47,20)
    assert 4-2*d*d/F(39,500)==F(4708,4875)>0
    print('bridge chart dispositions before final screen:',dict(cover))
    print('input',len(charts),'dispositions',dict(stats),'minimum scaled cut energy',minimum)
    print('all harmful live-bridge omissions excluded')
if __name__=='__main__':bridges()
