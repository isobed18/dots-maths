"""E15/E16 exact B-maximal support exclusions and E15 protected two-B rows."""
from fractions import Fraction as F
from itertools import combinations
from collections import Counter
I=tuple(range(11)); FULL=(1<<11)-1
GR={
 15:((242,1797,234,788,1033,1797,1797,1797,234,234,242),
     (226,772,1797,234,1805),(1,-1,-1,1,-1),348,83,(34,42,98,106,226,234)),
 16:((242,1797,234,1812,9,1797,1797,1797,234,234,234),
     (226,227,1796,1797,234,235,1804,1805),(1,1,-1,-1,1,1,-1,-1),432,85,(42,98,106,226,234)),
}
def bits(m): return tuple(i for i in I if m>>i&1)
def wall(A,blocks):
 K=[(i,g[-1]) for g in blocks for i in g[:-1]]
 return [[A[i][j]-A[i][t]-A[s][j]+A[s][t] for j,t in K]for i,s in K]
def pd(A):
 A=[row[:] for row in A];d=1
 for j in range(len(A)):
  t=A[j][j]
  if t<=0:return False
  for k in range(j+1,len(A)):
   for i in range(k,len(A)):
    z,r=divmod(t*A[k][i]-A[k][j]*A[i][j],d)
    assert r==0
    A[i][k]=A[k][i]=z
  d=t
 return True
def solve(A,b):
 M=[list(map(F,r))+[F(v)]for r,v in zip(A,b)]
 for i in range(len(M)):
  j=next(j for j in range(i,len(M)) if M[j][i])
  M[i],M[j]=M[j],M[i]
  p=M[i][i];M[i]=[v/p for v in M[i]]
  for j in range(len(M)):
   if j!=i and M[j][i]:
    z=M[j][i];M[j]=[x-z*y for x,y in zip(M[j],M[i])]
 return [r[-1] for r in M]
def main(t):
 G,agg,signs,expected,nexp,qs=GR[t]
 E=[(i,j)for i,j in combinations(I,2)if G[i]>>j&1]
 assert all(((G[i]>>j)&1)==((G[j]>>i)&1) for i,j in combinations(I,2))
 L=[int(i in bits(226))-int(10 in bits(226)) for i in I[:-1]]
 ori=[];ad=0
 for m in range(1024):
  A=[[1000 if i==j else 293 if (G[i]>>j&1) and ((m>>i^m>>j)&1) else 0 for j in I]for i in I]
  S=wall(A,(I,))
  if pd(S):continue
  ad+=2
  assert all(pd(wall(A,(bits(k),bits(k^FULL)))) for k in agg)
  v=solve([row+[-L[i]]for i,row in enumerate(S)]+[L+[0]],[0]*10+[1])
  assert v[-1]<=0
  v=v[:-1];v.append(-sum(v))
  assert all(s*sum(v[i] for i in bits(k))>0 for k,s in zip(agg,signs))
  force=[i for i in I if pd(wall(A,(tuple(j for j in I if j!=i),)))]
  assert all(v[i]!=0 for i in force)
  nori=len(ori)
  for s in (m,m^FULL):
   if any(bool(s>>i&1)!=(v[i]>0) for i in force):continue
   if not all(k&(s if sg>0 else s^FULL) for k,sg in zip(agg,signs)):continue
   ori.append(s)
  assert len(ori)==nori+1
 assert ad==expected and len(ori)==expected//2 and len(ori)==len(set(ori))
 supp=[o for o in range(2048) if 2<=o.bit_count()<=5 and all((G[i]&~o).bit_count()>=4 for i in bits(o))]
 assert len(supp)==nexp
 def lp(i,j,o):
  return ((o>>i)&1) and not ((o>>j)&1) and (G[i]&~o).bit_count()==4
 out={}
 for q in qs:
  assert q in supp
  pairs=[];allpos=0
  for x in supp:
   p=x&~q;n=q&~x;z=x&q
   hard=[(i,j) for i,j in E if lp(i,j,q) or lp(j,i,q) or lp(i,j,x) or lp(j,i,x)]
   for m in ori:
    if m&p!=p or m&n or m&z:continue
    if not all(k&~z&(m if s>0 else m^FULL) for k,s in zip(agg,signs)):continue
    A=[[1000*(i==j) for j in I]for i in I]
    for i,j in hard:A[i][j]=A[j][i]=121
    for i,j in E:
     if (m>>i^m>>j)&1:A[i][j]=A[j][i]=293
    if not pd(wall(A,(bits(FULL^z),))):
     pairs.append((x,m));allpos |= m&~z
  if q==34:
   assert len(pairs)==26 and len(set(x for x,_ in pairs))==26
   assert not any(G[i]&allpos for i in bits(q))
  else:
   assert not pairs
  out[q]=(len(pairs),allpos)
 print('E'+str(t),ad,len(ori),len(supp),out)
 return G,agg,signs,ori,supp
if __name__=='__main__':
 for t in GR:main(t)
a=F(293,500)
assert 2+2/(2+a)>F(5,2)
for k in (1,2):
 assert (4*a-6*a*a)/2-k*a**3/(4-k*a*a)>0
print('PASS')
