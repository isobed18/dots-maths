"""Independent exact affine cap-polytope replay for E32 q34."""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import lcm
a=F(293,500)
G={0,1,2,4}
perms=list(permutations(range(3)))
other=((0,3),(1,3),(2,3),(3,4),(4,5),(5,6),(5,7),(5,8))
def af_vertices(bound):
 k=bound//a; tail=bound-k*a
 bins=set()
 def put(caps,extra):
  xs=[0]*9
  for i in caps:xs[i]=2
  if extra is not None:xs[extra]=1
  bins.add(min(tuple(xs[3*r+c] for r in pi for c in pj) for pi,pj in product(perms,repeat=2)))
 for size in range(k+1):
  for caps in combinations(range(9),size):
   put(caps,None)
   if tail and size==k:
    for p in set(range(9))-set(caps):
     put(caps,p)
 return sorted(bins),tail
def check(bound,eta):
 bins,tail=af_vertices(bound)
 den=lcm(a.denominator,tail.denominator,eta.denominator)
 p,q=int(den*a),int(den*tail)
 use=(0,q,p)
 count=0
 for af in bins:
  base=[[int(den*(2-eta*(j in G))) if i==j else 0 for i in range(9)] for j in range(9)]
  for n,v in enumerate(af):
   i,j=n//3,6+n%3
   base[i][j]=base[j][i]=use[v]
  for bits in product((0,p),repeat=8):
   B=[r.copy() for r in base]
   for (i,j),v in zip(other,bits):
    B[i][j]=B[j][i]=v
   prev=1
   for j in range(9):
    d=B[j][j]; assert d>0,(af,bits,j,d)
    for i in range(j+1,9):
     for k in range(i,9):
      x=d*B[i][k]-B[i][j]*B[j][k]
      assert x%prev==0
      B[i][k]=B[k][i]=x//prev
    prev=d
   count+=1
 return len(bins),count
assert check(F(47,20),2*a*a)==(40,10240)
assert check(F(33,10),2*a*a-F(8,5)*a*(1-a))==(42,10752)
print('q34 exact affine vertex counts 40 x 256 and 42 x 256')
