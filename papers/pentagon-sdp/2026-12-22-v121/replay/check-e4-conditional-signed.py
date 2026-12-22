from fractions import Fraction as Q
G=(114,901,1034,404,1545,1793,1793,1034,106,114,244)
D=10**6; A=585787; C=222000
assert Q(A,D)**2-4*Q(A,D)+2<0
E=tuple((i,j) for i in range(11) for j in range(i+1,11) if G[i]>>j&1)
LOW={(0,4):460000,(2,10):380000,(4,9):460000,(4,10):490000,(5,8):380000,(5,10):490000,(6,8):380000,(6,10):490000,(7,10):380000}
HI={(3,8):353000}
def pd(M):
 k0=1;n=len(M)
 for k in range(n-1):
  d=M[k][k]
  if d<=0:return False
  for i in range(k+1,n):
   for j in range(i,n):
    q,r=divmod(d*M[i][j]-M[k][i]*M[k][j],k0);assert r==0
    M[i][j]=M[j][i]=q
  k0=d
 return M[-1][-1]>0
def opp(mask,i,j):return ((mask>>i)^(mask>>j))&1
def check(mask,z,L={},H={},c=0):
 J=[i for i in range(11)if i!=z];M=[[0]*11 for _ in range(11)]
 for i in range(11):M[i][i]=2*D
 for i,j in E:M[i][j]=M[j][i]=H.get((i,j),A) if opp(mask,i,j) else L.get((i,j),0)
 if not opp(mask,1,3):M[1][3]=M[3][1]=-c
 w=J[-1]
 return pd([[M[i][j]-M[i][w]-M[w][j]+2*D for j in J[:-1]]for i in J[:-1]])
P=(5,10,2,3,8,0,9,7,4,6,1)
assert all(((G[i]>>j)&1)==((G[P[i]]>>P[j])&1)for i in range(11)for j in range(11))
assert [m for m in range(1024) if not check(m,1)]==[244,246]
for mask in [244,246]:
 for ij,b in (LOW|{(3,4):380000}).items():
  assert opp(mask,*ij) and check(mask,1,H={ij:b})
 for ij,b in HI.items():
  assert not opp(mask,*ij) and check(mask,1,L={ij:b})
out={z:[m for m in range(1024)if not check(m,z,LOW,HI,C)]for z in [0,4,5,6,8,9,10]}
assert out=={0:[],4:[],5:[],6:[],8:[244,500],9:[],10:[122,901]}
for mask in out[8]:
 for ij in [(0,1),(1,9)]:
  assert not opp(mask,*ij) and check(mask,8,LOW|{ij:240000},HI,C)
for f,t,x in zip([240,260,280,300,320,340],[260,280,300,320,340,353],[524,535,546,556,567,577]):
 b,t,x=1000*f,1000*t,1000*x
 for mask in [244,246]:
  assert not opp(mask,3,8) and opp(mask,3,4)
  assert check(mask,1,L={(3,8):b},H={(3,4):x})
 for mask in out[10]:
  assert not opp(mask,3,4) and opp(mask,3,8)
  assert check(mask,10,LOW|{(3,4):x,(3,8):b},{(3,8):t},C)
a,b,p,q,r=Q(293,500),Q(353,1000),Q(23,50),Q(49,100),Q(19,50)
V=(a,a,b,0,0,0)
M=((0,2,0,q,p,0),(0,0,2,0,0,r),(r,q,0,2,0,q),(0,0,-a,-a,-a,-1),(1,0,0,0,0,0))
N=((0,2,0,0,p,0),(0,0,2,0,0,r),(0,0,-a,0,-a,-1),(-a,0,-a,0,-a,0),(1,0,0,0,0,0))
L=(Q(1739541,7185380),Q(834157,3592690),Q(2612681,12574415),Q(136551,718538),Q(637578841,1257441500))
R=(Q(293,1000),Q(24389,100000),Q(463391,5000000),Q(686609,5000000),Q(1666176437,2500000000))
assert min(L+R)>=0
assert all(sum(t*row[k]for t,row in zip(L,M))>=V[k] for k in range(6))
assert all(sum(t*row[k]for t,row in zip(R,N))==V[k] for k in range(6))
u=L[0]+L[1]+L[2]-L[3]+L[4];v=R[0]+R[1]-R[2]-R[3]+R[4]
assert u==Q(314064329,314360375)<1
assert v==Q(2433401437,2500000000)<1
assert 2*R[3]-2*(1-v)==Q(553411874,2500000000)<Q(C,D)
assert 2-3*a>Q(24,100) and a*(Q(1,2)+2/(2-Q(C,D)))<1
print('PASS E4 ordinary conditional signed deletions',out)
