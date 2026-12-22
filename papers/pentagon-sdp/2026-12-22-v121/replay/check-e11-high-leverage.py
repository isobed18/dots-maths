from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from collections import Counter

a=F(293,500)
c=F(27,50)
c9=F(53,100)
d=F(103,200)
kappa=F(431,500)
P=(F(3,2)*c*a-F(3,2)*c9*a*F(3,4)/4)/(1-F(3,2)*c*c-F(3,4)*c9*c9)
r=c*P+a
k=(c9*P-a*F(3,4)/2)/2
p=(c*r+c9*k)/2
uc=(1-c9*F(87,250))/2
D3=2-a*a/2
D9=2-a*F(3,4)/2
K=a*(1+1/D3)
C=a*a/(2*D3)
Pa=(K*a+C)/(1-K*a*(1+1/D9))
assert 1-K*a*(1+1/D9)>0
assert a*Pa*(2-D9)<a*D9 and (2-a*a)*p>a*a
assert uc/(p+a*k)<kappa and uc/(p+a*(c*P+a)/2)<kappa
assert (uc-a*F(103,250))/(p+a*d*p/2)<kappa

def dot(v,w):return sum(x*y for x,y in zip(v,w))
def geom(A,b,dim):
    out=set()
    for ix in combinations(range(len(b)),dim):
        M=[list(map(F,A[i]))+[F(b[i])] for i in ix]
        for j in range(dim):
            k=next((k for k in range(j,dim) if M[k][j]),None)
            if k is None:break
            M[j],M[k]=M[k],M[j]
            v=M[j][j]
            if v!=1:M[j]=[z/v for z in M[j]]
            for i in range(dim):
                if i!=j and M[i][j]:
                    v=M[i][j];M[i]=[w-v*z for w,z in zip(M[i],M[j])]
        else:
            x=tuple(z[-1] for z in M)
            if all(dot(row,x)<=t for row,t in zip(A,b)):out.add(x)
    return sorted(out)

I=(0,2,6)
J=(1,7,8)
ones=(F(1),)*9
def capsolve(f,g,b):
    D=[F(2)]*9
    R=list(b)
    for i,j,t in [(3,2,a),(4,8,f),(5,8,g)]:
        D[j]-=t*t/2
        R[j]-=t*b[i]/2
    U=sum(1/D[i] for i in I)
    V=sum(1/D[i] for i in J)
    P0=sum(R[i]/D[i] for i in I)
    Q0=sum(R[i]/D[i] for i in J)
    den=1-a*a*U*V
    assert den>0
    PP=(P0-a*U*Q0)/den
    QQ=(Q0-a*V*P0)/den
    x=[F(0)]*9
    for i in I:x[i]=(R[i]-a*QQ)/D[i]
    for i in J:x[i]=(R[i]-a*PP)/D[i]
    for i,j,t in [(3,2,a),(4,8,f),(5,8,g)]:
        x[i]=(b[i]-t*x[j])/2
    return x

@lru_cache(None)
def capdata(f,g):
    u=capsolve(f,g,ones)
    return u,sum(u)

Fmat=((1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1),(1,-1))
Wmat=((1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
      (F(103,250),F(1,2),F(1,2)),(F(-1,2),F(-1,2),F(-1,2)),
      (0,0,1),(0,0,-1))
def rupper(Fmin,Qmax):
    D=max(2-a*Fmin/2,2-Qmax/2)
    b=c+c9/D
    den=1-F(3,2)*a*b
    assert den>0
    p=(F(3,2)-a/4-F(3,2)*a*(1+(1-Fmin/2)/D))/den
    return min(F(383,500),1-c*p)

@lru_cache(None)
def rowverts(rmax,lo,hi):
    return geom(Wmat,(a,0,a,0,a,0,1-a*F(87,250),a*rmax-1,hi,-lo),3)
@lru_cache(None)
def rowval(f,g,w0):
    h,g5,g6=w0
    w=(0,a,0,h,g5,g6,0,a,0)
    y=capsolve(f,g,w)
    u,U=capdata(f,g)
    return dot(w,y),dot(w,u),U

theta=[F(0),F(1),F(1,2),F(3,4),F(1,4),F(7,8),F(5,8),F(3,8),F(1,8)]
roots=[(F(0),F(3,8),F(1,4),a,F(0),a,0)]
count=Counter()
worst=F(0)
maxdepth=0
while roots:
    fl,fh,gl,gh,wl,wh,depth=roots.pop()
    FF=geom(Fmat,(fh,-fl,gh,-gl,F(3,4),F(-1,2),F(0)),2)
    if not FF:continue
    Fmin=min(f+g for f,g in FF)
    Qmax=max(f*f+g*g for f,g in FF)
    RR=rupper(Fmin,Qmax)
    WW=rowverts(RR,wl,wh)
    if not WW:
        count['empty']+=1
        continue
    y0=sum(f for f,g in FF)/len(FF)
    y1=sum(g for f,g in FF)/len(FF)
    uu,U0=capdata(y0,y1)
    Ulo=min(U0+2*(y0-f)*uu[4]*uu[8]+2*(y1-g)*uu[5]*uu[8] for f,g in FF)
    vals=[rowval(f,g,w) for f,g in FF for w in WW]
    for t in theta:
        x=t/kappa
        M=max(e+x*(p-1)+x*x*(U-Ulo)/4 for e,p,U in vals)
        if M<2:
            count[str(t)]+=1
            worst=max(worst,M)
            maxdepth=max(maxdepth,depth)
            break
    else:
        assert depth<20,(fl,fh,gl,gh,wl,wh,depth,min(max(e+(t/kappa)*(p-1)+(t/kappa)**2*(U-Ulo)/4 for e,p,U in vals) for t in theta))
        # Split the widest active parameter, emphasize row allocation.
        j=max(range(3),key=lambda j:(fh-fl,gh-gl,(wh-wl)/2)[j])
        box=[fl,fh,gl,gh,wl,wh]
        i=2*j
        mid=(box[i]+box[i+1])/2
        assert box[i]<mid<box[i+1]
        L=box[:];L[i+1]=mid
        H=box[:];H[i]=mid
        roots.append((*L,depth+1))
        roots.append((*H,depth+1))
assert isinstance(worst,F) and worst<2 and count
print('PASS E11 high low-sum pendants:',sorted(count.items()),'max depth',maxdepth)
print('exact largest bound',worst)
print('float informational',float(worst))

D=2-F(3,8)*a
B=c+c9/D
den=1-F(3,2)*a*B
assert den>0
p0=(F(3,2)-a/4-F(3,2)*a*(1+F(5,8)/D))/den
assert 1-c*p0<F(661,1000)
WW=rowverts(F(661,1000),F(0),a)
FF=[(F(3,4)-a,a),(a,a),(a,F(3,4)-a)]
mx=max(rowval(f,g,w)[0] for f,g in FF for w in WW)
assert len(WW)==6 and isinstance(mx,F) and mx<2
print('PASS E11 high high-sum pendants:',len(WW)*len(FF),'exact vertices')
print('exact high-sum bound',mx)
