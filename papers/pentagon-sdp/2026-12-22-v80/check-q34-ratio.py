from fractions import Fraction as F
from itertools import product
a=F(293,500); Q=F(1507,500); p=1/a-F(3,2); X=(0,1,2,4)
E=tuple(product(range(3),range(6,9)))+tuple((i,3) for i in range(3))+tuple((5,j)for j in range(6,9))+((3,4),(4,5))
masks=[]
for A,B,D,G in product(range(4),range(2),range(2),range(4)):
 masks.append((1<<A)-1+8*B+32*D+64*((1<<G)-1))
def matr(mask):
 ee=[(i,j)for i,j in E if ((mask>>i)^(mask>>j))&1]
 n=9+len(ee); L=[]; R=[]; nam=[]
 def add(row,rhs,tag):L.append(row);R.append(rhs);nam.append(tag)
 row=[F(-1)]*9+[F(0)]*(n-9);add(row,-Q,'mass')
 row=[F(-(i in X))for i in range(n)];add(row,-1/a,'pressure')
 for i in range(9):
  rr=[F(0)]*n;rr[i]=-2
  for h,j in E:
   if i==h:rr[j]=-a
   if i==j:rr[h]=-a
  add(rr,-1,'all-cap'+str(i))
  z=[F(0)]*n;z[i]=2;de=0
  for h,(j,k) in enumerate(ee):
   if i==j:z[k]=a;z[9+h]=F(1,2);de+=1
   if i==k:z[j]=a;z[9+h]=F(1,2);de+=1
  add(z,1+de*a/2,'cut-pressure'+str(i))
 for i in X:
  r=[F(0)]*n;r[i]=-1;add(r,-p,'low'+str(i))
 return L,R,n,nam,ee
def verify(mask,record,D=10**8):
 A,b,n,_,_=matr(mask)
 v=[F(int(i>=9))for i in range(n)]; res=F(0)
 for i,z in record:
  assert z>=0
  y=F(z,D)
  res+=y*b[i]
  for j in range(n):v[j]-=y*A[i][j]
 return res+sum(max(0,x)*(F(1,2) if j<9 else a)for j,x in enumerate(v))
SHELF={
448:[(0,400000000),(15,200000000),(17,200000000),(19,200000000)],
200:[(0,400000000),(9,200000000),(15,200000000),(17,200000000)],
456:[(0,400000000),(1,68800000),(9,200000000),(15,200000000),(17,200000000),(19,200000000)],
232:[(0,344845886),(3,66611249),(5,66611249),(7,66611249),(9,133388751),(11,66611249),(13,133388751),(15,113871655),(17,113871655),(19,66611249)],
488:[(0,351600000),(1,48400000),(3,200000000),(5,200000000),(7,200000000),(11,162435528),(13,128206390)],
457:[(0,336808712),(1,60311351),(5,188099431),(7,188099431),(11,198560031),(13,157943756),(15,11900569),(17,11900569),(19,11900569)],
35:[(0,317345894),(1,82654106),(3,200000000),(5,200000000),(11,58454106),(13,141545894)],
43:[(0,303129336),(1,96870664),(3,200000000),(5,200000000),(7,116993556),(9,83006444),(11,116993556),(13,117285556)],
7:[(0,351600000),(1,48400000),(3,200000000),(5,200000000),(7,200000000)],
39:[(0,389017414),(1,64170976),(3,45382586),(5,45382586),(7,45382586),(9,154617414),(11,200000000),(15,154617414),(17,154617414),(19,154617414)],
103:[(0,400000000),(9,200000000),(11,200000000),(17,200000000),(19,200000000)],
47:[(0,371487412),(11,200000000),(12,48656294),(15,200000000),(17,200000000),(19,200000000)]
}
edge_cut=F(637,100)
assert set(SHELF)=={m for m in masks if len(matr(m)[-1])*a>edge_cut}
assert len(masks)==len(set(masks))==64
mx=max((verify(m,SHELF[m]),m) for m in SHELF)
assert mx[0]<edge_cut
k=edge_cut//a
z=k*a*a+(edge_cut-k*a)**2
assert (2-F(3,40))**2>z
print('E32 q34 cut certificates',len(SHELF),'of',len(masks),'upper',mx,'square gap',(2-F(3,40))**2-z)
assert verify(488,SHELF[488])==F(17441813687911,2930000000000)<F(1191,200)
eps=F(39,500)
assert (2-eps)**2-z==F(3,125000)>0
Lmax=2*a-1
NX=((0,1,2,3),(3,),(0,1,2),(0,1,2),(0,1,2))
def squared_fill(caps,total):
 out=F(0)
 for c in sorted(caps,reverse=True):
  x=min(c,total);total-=x;out+=x*x
 return out
def inverse_bound(g):
 out=F(0)
 for s in (1,-1):
  gg=[max(s*x,0) for x in g]
  budget=F(1191,200); total=F(0)
  for mag,i in sorted(((x,i) for i,x in enumerate(gg)),reverse=True):
   mass=min(budget,a*(4 if i<3 else 2))
   budget-=mass;total+=mag*mass
  out+=squared_fill((a*sum(gg[i] for i in row) for row in NX),total)
 return sum(x*x for x in g)/2+out/(4*eps)
k0=F(9,14)
out=[]
for h in range(4):
 l0=Lmax*h/4;l1=Lmax*(h+1)/4
 ds=(2*l0,a*l1/(1+l1-3*a/2))
 for k,i,j in product((k0,F(1)),range(4),range(4)):
  for x,y in product(ds,repeat=2):
   if i==j and x!=y:continue
   g=[-(1-k)*a]*4;g[i]-=k*x;g[j]+=y
   out.append(inverse_bound(g))
assert len(out)==448 and max(out)==F(42848971368869,15288000000000)
assert 2*(1+k0*k0)-max(out)==F(363028631131,15288000000000)>0
print('E32 q34 ratio endpoints',len(out),k0,1/k0,'gap',2*(1+k0*k0)-max(out))
