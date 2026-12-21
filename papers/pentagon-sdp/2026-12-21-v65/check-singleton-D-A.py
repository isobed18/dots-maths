from itertools import product,combinations
from fractions import Fraction as Q
from math import lcm
from functools import lru_cache
A=(0,9);B=(1,5,6);C=(2,8);D=(3,10);F=(4,7)
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
I=list(range(11));J=[i for i in I if i not in (3,10)];index={i:j for j,i in enumerate(J)}
E=[(i,j) for i in I for j in range(i+1,11) if G[i]>>j&1 and 3 not in (i,j)]
AB=tuple(tuple(sorted(x)) for x in product((9,),B))
BC=tuple(tuple(sorted(x)) for x in product(B,C))
AF=tuple(tuple(sorted(x)) for x in product((9,),F))
a=Q(293,500);delta=2-3*a;cmin=(1-a)/a
def inverse(A):
 n=len(A)
 M=[list(row)+[Q(i==j) for j in range(n)] for i,row in enumerate(A)]
 for i in range(n):
  p=next((j for j in range(i,n) if M[j][i]),None)
  if p is None:return None
  M[i],M[p]=M[p],M[i]
  pv=M[i][i];M[i]=[v/pv for v in M[i]]
  for j in range(n):
   if j!=i and M[j][i]:
    m=M[j][i];M[j]=[v-m*w for v,w in zip(M[j],M[i])]
 return [x[n:] for x in M]
@lru_cache(None)
def verts(ws,ts):
 n=len(ws[0]);nr=len(ws)
 ret=set()
 for z in range(min(nr,n)+1):
  for ids in combinations(range(n),z):
   js=[j for j in range(n) if j not in ids]
   for act in combinations(range(nr),z):
    H=inverse([[ws[k][j] for j in ids] for k in act])
    if H is None:continue
    for ex in product((Q(0),a),repeat=n-z):
     rhs=[ts[k]-sum(ws[k][j]*v for j,v in zip(js,ex)) for k in act]
     y=[sum(u*v for u,v in zip(row,rhs)) for row in H]
     if any(v<0 or v>a for v in y):continue
     p=[Q(0)]*n
     for j,v in zip(js,ex):p[j]=v
     for j,v in zip(ids,y):p[j]=v
     if all(sum(u*v for u,v in zip(w,p))<=t for w,t in zip(ws,ts)):ret.add(tuple(p))
 return sorted(ret)
def prep(s):
 cross=lambda i,j:((s>>i)^(s>>j))&1
 af=tuple((i,j) for i,j in AF if cross(i,j))
 W=BC+AB+af; assert all(cross(i,j) for i,j in W)
 M=[[1000*(i==j) for j in I] for i in I]
 for i,j in E:
  w=0 if (i,j) in W else 293 if cross(i,j) else 121 if 10 in (i,j) else 0
  M[i][j]=M[j][i]=w
 H=[[M[i][j]-M[i][10]-M[10][j]+M[10][10] for j in J] for i in J]
 return H,[(index[i],index[j]) for i,j in W],len(af)
Ss={s:prep(s) for s in (773,789,901,917)}
def piv(H,scale):
 p=1;best=None
 for k in range(len(H)):
  d=H[k][k]
  if d<=0:return None
  v=Q(d,p*scale);best=v if best is None or v<best else best
  for j in range(k+1,len(H)):
   for l in range(j,len(H)):
    u,r=divmod(d*H[j][l]-H[j][k]*H[l][k],p);assert not r
    H[j][l]=H[l][j]=u
  p=d
 return best
def test(s,x0,x1,c0,c1):
 H,ee,n=Ss[s]
 m=(1-a*(c1+x1))/2;w=(1-a*x1)/2
 d=max(Q(0),cmin-3*m)
 assert m>0
 tc=min(4*(1-c0)/(1-a*(c0+x1)),(2*(1-c0)+4*a*d)/(m+d))
 cb=verts(((Q(1),)*6,),(tc,))
 ha=2*(c1-cmin)/x0 if x0 else 2*a
 ab=verts(((m,)*3+(w,)*n,(Q(0),)*3+(Q(1),)*n,(m+d,)*3+(w,)*n),(1-2*x0,ha,1-2*x0+2*a*d))
 assert cb and ab # zero always feasible in these shelves
 best=None;cnt=0
 for v,w in product(cb,ab):
  arr=v+w
  L=lcm(500,*(x.denominator for x in arr))
  M=[[x*(L//500) for x in row] for row in H]
  for (i,j),r in zip(ee,arr):
   z=r.numerator*(L//r.denominator)
   M[i][j]+=z;M[j][i]+=z
  z=piv(M,L)
  if z is None:return None,cnt+1
  cnt+=1;best=z if best is None or z<best else best
 return best,cnt
for s in Ss:
 todo=[(Q(0),Q(1,2),cmin,Q(1),0)]; leaves=0; dep=0; count=0; leaf_count=0; best=None; tree=[]
 while todo:
  x0,x1,c0,c1,k=todo.pop();r,ct=test(s,x0,x1,c0,c1);count+=ct
  if r is not None:
   best=r if best is None or r<best else best;leaves+=1;dep=max(dep,k);leaf_count+=ct;tree.append((x0,x1,c0,c1));continue
  assert k<10,(s,x0,x1,c0,c1,k)
  if (x1-x0)*2>=(c1-c0)/(1-cmin):
   x=(x0+x1)/2;todo.extend([(x0,x,c0,c1,k+1),(x,x1,c0,c1,k+1)])
  else:
   c=(c0+c1)/2;todo.extend([(x0,x1,c0,c,k+1),(x0,x1,c,c1,k+1)])
 print(s,'leaves',leaves,'strict',leaf_count,'encountered',count,'depth',dep,'min',best,flush=True)
