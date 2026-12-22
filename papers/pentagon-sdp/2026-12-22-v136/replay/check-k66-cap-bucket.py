from fractions import Fraction as F
from itertools import combinations,product
# q live x_A=4, y_core=4,l=1, omitted j; at least one omitted small site pays q; its l-link is zero.
# A rational outward cap, row/column budgets on active 4×4 core W.
A=586; D=1000; T=int(__import__("sys").argv[1]);R=int(__import__("sys").argv[2])
assert A==586 and D==1000
assert F(2)-F(A,D)>0 and (F(2)-F(A,D))**2<2
assert F(1)+F(707,1000)==F(1707,1000) and (2*F(1707,1000)-2)**2<2


assert 2*R>T
assert 9*A>T # extend to total T because at most one saturated row/column and ≥9 nonsaturated cells
I=tuple(range(16))
def det(A):
 B=[r[:]for r in A]
 d=1;sg=1
 for i in range(len(B)-1):
  if B[i][i]==0:
   j=next((j for j in range(i+1,len(B))if B[j][i]),None)
   if j is None:return 0
   B[i],B[j]=B[j],B[i];sg=-sg
  v=B[i][i]
  for j in range(i+1,len(B)):
   for k in range(i+1,len(B)):
    z=B[j][k]*v-B[j][i]*B[i][k]
    assert z%d==0
    B[j][k]=z//d
  for j in range(i+1,len(B)):B[j][i]=0
  d=v
 return sg*B[-1][-1]
def lin_solve(cols,rhs):
 n=len(cols);m=len(rhs)
 H=[[F(cols[j][i])for j in range(n)]+[F(rhs[i])]for i in range(m)]
 rank=0
 for j in range(n):
  k=next((i for i in range(rank,m)if H[i][j]),None)
  if k is None:return None
  H[rank],H[k]=H[k],H[rank];p=H[rank][j];H[rank]=[x/p for x in H[rank]]
  for i in range(m):
   if i!=rank:
    c=H[i][j];H[i]=[x-c*y for x,y in zip(H[i],H[rank])]
  rank+=1
 if any(H[i][-1]for i in range(rank,m)):return None
 vals=[H[i][-1]for i in range(n)]
 if not all(0<t<A for t in vals):return None
 assert all(t.denominator==1 for t in vals) # this specific TU 1,row,col matrix
 return tuple(int(t)for t in vals)
cache=set();counts=[];min_det=[None]*5
def verify(W):
 sums=[sum(W[4*i:4*i+4])for i in range(4)]
 cols=[sum(W[j::4])for j in range(4)]
 if max(sums+cols)>R:return False
 assert sum(W)==T
 G=[[sum(W[4*k+i]*W[4*k+j]for k in range(4))+2*A*A for j in range(4)]+[A*cols[i]]for i in range(4)]
 G.append([A*c+A*A for c in cols]+[5*A*A]); G=[G[i][:-1]+[G[i][-1]+A*A] for i in range(4)]+[G[-1]]
 key=tuple(tuple(r)for r in G)
 if key not in cache:
  cache.add(key)
  H=[[4*D*D*(i==j)-G[i][j]for j in range(5)]for i in range(5)]
  for n in range(1,6):
   v=det([r[:n]for r in H[:n]])
   if v<=0:
    print("FAIL",W,n,v);raise RuntimeError("not PD")
   min_det[n-1]=v if min_det[n-1] is None else min(v,min_det[n-1])
 return True
# Due row/col permutation invariance fix the unique saturated row/col at index zero when present.
for row,col in [(False,False),(True,False),(False,True),(True,True)]:
 attr={k:(1,)+((int(k//4==0),)if row else ())+((int(k%4==0),)if col else ())for k in I}
 groups=tuple(sorted(set(attr.values())))
 rhs=(T,)+((R,)if row else ())+((R,)if col else ())
 plans={}
 count=0
 for nfull in range(5):
  for full in combinations(I,nfull):
   r=tuple(t-A*sum(attr[k][j]for k in full)for j,t in enumerate(rhs))
   if min(r)<0:continue
   if not any(r):
    W=[A if k in full else 0 for k in I]
    if verify(W):count+=1
    continue
   # only one fractional per repeated attribute; two such variables transfer flow and preclude a vertex
   if r not in plans:
    P=[]
    for nf in range(1,len(rhs)+1):
     for choices in combinations(groups,nf):
      vals=lin_solve(choices,r)
      if vals is not None:P.append((choices,vals))
    plans[r]=P
   avail={g:[k for k in I if attr[k]==g and k not in full]for g in groups}
   for choices,vals in plans[r]:
    for frac in product(*(avail[g]for g in choices)):
     W=[0]*16
     for k in full:W[k]=A
     for k,t in zip(frac,vals):W[k]=t
     if verify(W):count+=1
 counts.append(count)
 print(row,col,count,"Gram matrices so far",len(cache),flush=True)
print("PASS",counts,len(cache),"min leading determinants",min_det)
