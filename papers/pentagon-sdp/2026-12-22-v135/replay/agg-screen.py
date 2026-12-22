from runpy import run_path
from pathlib import Path
z0=run_path(str(Path(__file__).resolve().with_name("screen.py")))
globals().update({k:z0[k]for k in ("a","cut","basis","eliminated","add","sub","screen")})
from fractions import Fraction
from runpy import run_path
from pathlib import Path
z=run_path(str(Path(__file__).with_name('eleven-cut-screen.py')))
mul,qdivide,sgn=[z[k]for k in ('mul','qdivide','sgn')]
I=tuple(range(12));F=(1<<12)-1
g=[1010,3077,234,3860,9,3077,3077,3077,9,9,234,234]
A=(0,);B=(1,5,6,7);C=(2,10,11);D=(3,);E=(4,8,9)
G=(A,B,C,D,E);aggs=(B,C,B+D,B+D+E,C+D+E)
def mkbasis(S=None):
 J=I if S is None else tuple(S)
 L=[i for i in B if i in J];R=[i for i in J if i not in B]
 if not L or not R:return None
 P=[(i,L[-1])for i in L[:-1]]+[(i,R[-1])for i in R[:-1]]+[(L[-1],R[-1])]
 return P
def mat(H, P):
 def c(i,j):return (2,0)if i==j else a if H[i]>>j&1 else(0,0)
 return [[add(sub(c(i,j),c(i,r)),sub(c(p,r),c(p,j)))for j,r in P]for i,p in P]
def sig(H):
 P=mkbasis();M=mat(H,P);L=eliminated(M,last=True);assert L and sgn(L[-1][-1])<=0
 y=[(0,0)]*(len(P)-1)+[(1,0)]
 for j in reversed(range(len(P)-1)):
  z=(0,0)
  for k in range(j+1,len(P)):
   z=sub(z,mul(L[j][k],y[k]))
  y[j]=qdivide(z,L[j][j])
 v=[(0,0)for _ in I]
 for (i,j),w in zip(P,y):
  v[i]=add(v[i],w);v[j]=sub(v[j],w)
 return tuple(sgn((sum(v[i][0]for i in S),sum(v[i][1]for i in S)))for S in aggs)
row=screen(g);print('full bad',row[1],row[6],flush=True)
def checkwall(H,S):
 J=[S,tuple(i for i in I if i not in S)]
 P=[(i,V[-1])for V in J for i in V[:-1]]
 return eliminated(mat(H,P))
for m in row[7]:
 H=cut(g,m)
 assert all(checkwall(H,S)for S in aggs)
groups={}
for m in row[7]:
 H=cut(g,m);s=sig(H)
 groups.setdefault(s,[]).append(m)
print('signatures',[(s,len(M))for s,M in groups.items()],flush=True)
