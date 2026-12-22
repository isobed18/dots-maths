"""Exact rational envelope for q240 negative-eta, small-Q r-balanced 3-vs-1 ray."""
from fractions import Fraction as F
from math import isqrt
a=F(293,500)
D0=2-a*a
S0=2-3*a*a-a**4/D0
assert D0>0 and S0>0
# Uniform cross cancellation at both endpoints, linear in p.
def cross_margin(p):
    cross=a*(4-5*a)/2-2*a**4*(1-p)/(D0*S0)
    Rmax=a*(2+(p+a*(1-p)/8)/D0)-1
    return cross-a*Rmax
assert min(map(cross_margin,(1-a,F(1))))>0
print('Cross margins:',*[str(cross_margin(p)) for p in (1-a,F(1))])
# h>=1/3, full positive-column norm is strictly below 1 in this chamber.
assert 2*a*a+a*a/D0+(a**3/D0)**2/S0<1
# bsum0 lies above 4 beta, since beta <= (2-2 p-a)_+/3 <= a/3.
assert 2*(1-a/D0)>4*a/3
def sqrt_upper(x):
    # Exact rational upper sqrt at grid 1e-9 (not floating point).
    n=10**9
    root=isqrt((x.numerator*n*n)//x.denominator)
    return F(root+1,n)
def nmax(t,b):
    # b<=each coordinate<=a, total <=t; greedily concentrate increments.
    assert b<a
    assert t>=4*b
    if t>=4*a:return 2*a*a
    k=(t-4*b)//(a-b)
    rem=t-4*b-k*(a-b)
    return (k*a*a+(b+rem)**2+(3-k)*b*b)/2
def lower(box):
    (p0,p1),(d0,d1),(c0,c1),(h0,h1)=box
    beta=max(F(0),2-a-2*sqrt_upper(2*p1*p1/d0+F(1,16)))*max(F(0),F(1,3)-h1)
    bsum=2*(1-c0*p0/d1)
    upper=nmax(bsum,beta)+c1*c1/d0+(a*(1-p0)*c1/d0)**2/S0
    return F(2,3)+3*h0*h0-upper
# cover complete independent ranges, no Q-J, A-Q correlation assumptions.
root=((1-a,F(1)),(D0,F(2)),(F(0),a),(F(0),F(1,3)))
width=[hi-lo for lo,hi in root]
stack=[(root,0)]
n=0; leaves=0; maxdepth=0; margin=F(1)
while stack:
    box,depth=stack.pop(); n+=1; gap=lower(box)
    if gap>0:
        leaves+=1; margin=min(margin,gap); maxdepth=max(maxdepth,depth)
        continue
    # choose coordinate maximizing worst lower bound after subdivision; exact.
    opts=[]
    for i,(lo,hi) in enumerate(box):
        mid=(lo+hi)/2
        b1=box[:i]+((lo,mid),)+box[i+1:]
        b2=box[:i]+((mid,hi),)+box[i+1:]
        opts.append(((hi-lo)/width[i],min(lower(b1),lower(b2)),i,b1,b2))
    _,_,_,b1,b2=max(opts)
    assert depth<64
    stack += [(b1,depth+1),(b2,depth+1)]
    if n%10000==0: print(n,leaves,len(stack),depth,flush=True)
assert n==2*leaves-1
print('PASS',n,'nodes',leaves,'leaves',maxdepth,'maxdepth','least bound',margin,'approx',float(margin))
