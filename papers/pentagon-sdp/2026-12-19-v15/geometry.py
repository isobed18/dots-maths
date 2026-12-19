
# Release 14 addendum: nonadverse support cut intersected with any adverse test cut.
def cut(g,s):
 return tuple(g[i]&((4095^s) if s>>i&1 else s) for i in range(12))
from fractions import Fraction as F
g=(338,645,3082,788,3081,3392,673,1346,169,2122,180,564)
bad={677,685,692,693,701,948,949}
def pd(A):
 M=[r[:] for r in A];prev=1
 for i in range(len(M)):
  p=M[i][i]
  if p<=0:return False
  for j in range(i+1,len(M)):
   for k in range(j,len(M)):
    q,r=divmod(p*M[j][k]-M[i][k]*M[j][i],prev);assert r==0
    M[j][k]=M[k][j]=q
  prev=p
 return True
def proj(H):
 return [[1000*(1+(i==j))+293*((H[i]>>j&1)-(H[i]>>11&1)-(H[11]>>j&1)) for j in range(11)] for i in range(11)]
assert {s for s in range(2048) if not pd(proj(cut(g,s)))}==bad
charts=[cut(cut(g,s),t) for s in range(2048) if s not in bad for t in sorted(bad)]
assert len(charts)==14287 and len(set(charts))==12098
for H in set(charts):assert pd(proj(H))
print("PASS all 14287 intersections (12098 distinct tables); all PD on tangent")

U=(0,3,4,8); weak=set(U); P={2,5,7,9}; Q={1,6,10,11}
assert all(g[i].bit_count()==4 and not(g[i]>>i&1) for i in range(12))
assert all(bool(g[i]>>j&1)==bool(g[j]>>i&1) for i in range(12) for j in range(12))
assert all(not g[i]&g[j] for i in range(12) for j in range(12) if g[i]>>j&1)
assert {(i,j) for i in U for j in U if i<j and g[i]>>j&1}=={(0,4),(0,8),(3,4),(3,8)}
assert all(all(s>>i&1 for i in P) and all(not s>>j&1 for j in Q) for s in bad)
assert {tuple(s>>i&1 for i in U) for s in bad}=={
 (1,0,0,0),(1,1,0,0),(0,0,1,0),(1,0,1,0),(1,1,1,0),(0,0,1,1),(1,0,1,1)}
def restrict(H,O):
 I=[i for i in range(12) if i not in O]; k=I.pop()
 return [[1000*(1+(i==j))+293*((H[i]>>j&1)-(H[i]>>k&1)-(H[k]>>j&1)) for j in I] for i in I]
adverse={}
for s in sorted(bad):
 H=cut(g,s); assert all(pd(restrict(H,{i})) for i in P|Q)
 assert pd(restrict(H,{0,3})) and pd(restrict(H,{4,8}))
 adverse[s]=tuple(i for i in U if not pd(restrict(H,{i})))
assert adverse=={677:(3,4),685:(3,4),692:(0,8),693:(0,3,4,8),701:(3,4),948:(0,8),949:(0,8)}
for p in [(4,10,7,8,0,9,11,2,3,5,1,6),(3,9,6,0,8,10,2,11,4,1,5,7)]:
 assert set(p)==set(range(12))
 assert all((g[i]>>j&1)==(g[p[i]]>>p[j]&1) for i in range(12) for j in range(12))
assert {i for i in P if not g[3]>>i&1}=={5,7}
assert {i for i in Q if not g[0]>>i&1}=={10,11}
assert {(i,j) for i in (5,7) for j in (10,11) if not g[i]>>j&1}=={(7,11)}
assert (F(42426,30000))**2<2 # 3*sqrt(2)-4 > .2426
print("PASS stable and weak deletion screens, mask orientations, and exact automorphisms")


SLABS={(1,2):27,(5,11):27,(6,9):27,(7,10):27,
       (1,7):177,(2,10):177,(5,6):177,(9,11):177,(2,11):213,(6,7):213}
def slab_proj(s,r,e,u):
 I=[i for i in range(12) if i!=r]; k=I.pop()
 def wt(i,j):
  if g[i]>>j&1 and ((s>>i)^(s>>j))&1:
   return 1000*u if tuple(sorted((i,j)))==e else 585787
  return 0
 return [[2000000*(1+(i==j))+wt(i,j)-wt(i,k)-wt(k,j) for j in I] for i in I]
assert F(585787,10**6)**2-4*F(585787,10**6)+2<0
for e,u in SLABS.items():
 assert g[e[0]]>>e[1]&1
 C={i for s in bad for i in adverse[s] if not pd(slab_proj(s,i,e,u))}
 assert len(C)<=2 and all(g[i]>>j&1 for i,j in __import__('itertools').combinations(sorted(C),2))
print("PASS ten inherited one-edge slabs used by the case checker")

