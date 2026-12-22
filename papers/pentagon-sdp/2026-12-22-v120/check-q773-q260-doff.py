"""E15: disallow full-B D-off companion of actual q5/q261/q773 and q260."""
from fractions import Fraction as F
from itertools import combinations
I=tuple(range(11))
G=(242,1797,234,788,1033,1797,1797,1797,234,234,242)
B=(1,5,6,7); C=(2,8,9)
a=F(293,500); W=2+15*a-4/a
assert W<F(496,125)
N=500*W.denominator; pin=int(a*N); delta=int((2-3*a)*N); n,r=divmod(int(W*N),pin)
assert n==6 and 0<r<pin
def pd(M,J):
    h,*J=J
    A=[[M[i][j]-M[i][h]-M[h][j]+M[h][h]for j in J]for i in J]
    d=1
    for i in range(len(A)):
        p=A[i][i]
        if p<=0:return False
        for j in range(i+1,len(A)):
            for k in range(j,len(A)):
                v,x=divmod(p*A[j][k]-A[j][i]*A[i][k],d)
                assert not x
                A[j][k]=A[k][j]=v
        d=p
    return True
for case in (0,1,2):
    same=case!=0
    J=tuple(i for i in I if i!=0 or not same)
    nv=nr=nc=0
    for m in range(2048):
        if m>>3&1 or not m>>2&1:continue # dD<0 and dC2>0 in y-q
        if same:
            if m&1 or bool(m>>10&1)!=(case==1):continue
        elif not m&1 or m>>10&1:continue
        nr+=1
        def cross(i,j):return ((m>>i)^(m>>j))&1
        M=[[2*N if i==j else (pin if cross(i,j) else delta if 3 in (i,j) else 0)
            if G[i]>>j&1 else 0 for j in I]for i in I]
        if pd(M,J):continue
        nc+=1
        E=tuple((i,j)for i in B for j in C if cross(i,j))
        assert len(E)>n
        for cap in combinations(E,n):
            for frac in E:
                if frac in cap:continue
                for i,j in E:M[i][j]=M[j][i]=pin if (i,j) in cap else r if (i,j)==frac else 0
                nv+=1
                assert pd(M,J),(case,m,cap,frac)
    print(case,nr,nc,nv)

# q260: rename y's missing A as A0, and q's missing Cs as C2,C8.
# With d=y-q we have d_C>0 in aggregate by pressure Q_C(y)>=1/a-.5>.5>=Q_C(q).
# Hence d_B<0 by the independently established strict opposite aggregate order.
# The two residual banks with all B signs nonnegative are inadmissible.
assert 1/a-F(1,2)>F(1,2)
for upper in (False,True):
    J=I; nv=nr=nc=0; skipped=[]
    for m in range(2048):
        if m&9 or not m>>2&1 or not m>>8&1 or bool(m>>10&1)!=upper:continue
        nr+=1
        def cross(i,j):return ((m>>i)^(m>>j))&1
        M=[[2*N if i==j else (pin if cross(i,j) else delta if 3 in (i,j) else 0)
            if G[i]>>j&1 else 0 for j in I]for i in I]
        if pd(M,J): continue
        nc+=1
        if all(m>>b&1 for b in B):
            skipped.append(m);continue
        E=tuple((i,j)for i in B for j in C if cross(i,j))
        assert len(E)>n
        for cap in combinations(E,n):
            for frac in E:
                if frac in cap:continue
                for i,j in E:M[i][j]=M[j][i]=pin if (i,j) in cap else r if (i,j)==frac else 0
                nv+=1
                assert pd(M,J),(upper,m,cap,frac)
    want=(64,12,13216,[]) if upper else (64,12,13104,[486,502])
    assert (nr,nc,nv,skipped)==want
    print('q260',upper,nr,nc,nv,skipped)
