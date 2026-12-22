from fractions import Fraction as F
from runpy import run_path
from sys import argv

q=run_path(argv[1])
g=(242,773,1162,788,1033,1537,1537,773,1162,234,372)
E=[(i,j) for i in range(11) for j in range(i+1,11) if g[i]>>j&1]
spokes=((2,10),(8,10))
A=293
assert (1000-A)**2<2*500**2

def pd(i,s,x,y,drop=None):
    V=[j for j in range(11) if j!=i]
    k=V[-1]
    B=[[0]*11 for _ in range(11)]
    for j in V:
        B[j][j]=1000
    for u,v in E:
        if u!=i and v!=i and (s>>u^s>>v)&1:
            B[u][v]=B[v][u]=285 if (u,v)==drop else A
    for (u,v),t in zip(spokes,(x,y)):
        B[u][v]=B[v][u]=t
    return q['eliminated']([[(B[u][v]-B[u][k]-B[k][v]+B[k][k],0)
                             for v in V[:-1]] for u in V[:-1]])

wide=((0,0),(A,0),(A,564-A),(564-A,A),(0,A))
high=((0,133),(0,A),(A,A),(A,0),(133,0))
for i,Vtx in [(0,wide),(3,high)]:
    K=[j for j in range(11) if j!=i]
    for s in range(512):
        m=sum((s>>j&1)<<k for j,k in enumerate(K))
        for x,y in Vtx:
            assert pd(i,m,x,y),(i,m,x,y)
    print('PASS deletion',i,512*len(Vtx),'exact vertices')

m=sum(1<<i for i in (1,4,5,6,7))
for e in [(0,i) for i in (1,4,5,6,7)]+[(5,9),(6,9)]:
    assert pd(3,m,121,0,e) and pd(3,m,0,121,e)
a,b,c=F(293,500),F(133,500),F(57,100)
v=2-2*a-b
L=(3*a+b-2)/(2*v)
p=1-a*(1+2*L/(3*c)+2*L/(2*c))
gap=c*(p+F(3,2)-L)-1
assert 2-3*a==F(121,500) and v==F(281,500) and L==F(6,281)
assert gap==F(814269,14050000)>F(1,25)
print('PASS 14 forced-link checks; gap',gap)
