from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm
A=(0,9);B=(1,5,6);C=(2,8);D=(3,10);F=(4,7)
G=(242,773,1130,404,1545,773,773,1545,1130,242,404)
I=list(range(11)); E=[(i,j) for i in I for j in range(i+1,11) if G[i]>>j&1]
Os=[o for o in range(1,2048) if all((G[i]&~o).bit_count()>=4 for i in I if o>>i&1)]
assert Counter(o.bit_count() for o in Os)=={1:11,2:31,3:31,4:13,5:2}
a=Q(293,500); de=2-3*a; m=(1-a)/(2-a*a)
def check(s,ch,o=0,T=None):
 T=T or {}; sc=lcm(500,*[Q(x).denominator for x in T.values()])
 J=[i for i in I if i!=ch];b=J.pop()
 M=[[2*sc*(i==j) for j in I] for i in I]
 for i,j in E:
  w=a if (s>>i^s>>j)&1 else de if (G[i].bit_count()==4 and o>>i&1) or (G[j].bit_count()==4 and o>>j&1) else 0
  t=T.get((i,j),w)*sc;assert Q(t).denominator==1;M[i][j]=M[j][i]=int(t)
 H=[[M[i][j]-M[i][b]-M[b][j]+M[b][b] for j in J] for i in J];p=1;best=None
 for k in range(9):
  d=H[k][k]
  if d<=0:return None
  z=Q(d,p*sc);best=z if best is None else min(best,z)
  for j in range(k+1,9):
   for l in range(j,9):
    r,y=divmod(d*H[j][l]-H[j][k]*H[l][k],p);assert not y;H[j][l]=H[l][j]=r
  p=d
 return best
expect={0:[404,788,900,916],1:[240,244,248,404,405,436,468,496,500,773,781,789,901,916,917],3:[98,114,226,242,246,498,773,789,901,917]}
critical={}
for i in expect:
 bad=[s for s in range(1024) if not s>>i&1 and check(s,i) is None];assert bad==expect[i]
 rr={}
 for o in Os:
  if not o>>i&1:continue
  z=o^(1<<i)
  hit=[s for s in bad if z&s and z&~s and check(s,i,o) is None]
  if hit:rr[o]=hit
 critical[i]=rr
assert critical[0]=={o:[404] for o in (517,769,773)}|{o:[788,900,916] for o in (521,1537,1545)}
assert not critical[1]
assert critical[3]=={o:[773,789,901,917] for o in (1033,1544,1545)}|{o:[98,114,226,242,246,498] for o in (1034,1064,1066,1096,1098,1128,1130)}
def verts(ws,L):
 n=len(ws);ans={v for v in product((0,a),repeat=n) if sum(w*x for w,x in zip(ws,v))<=L}
 for i,w in enumerate(ws):
  for rest in product((0,a),repeat=n-1):
   t=(L-sum(x*y for x,y in zip(rest,ws[:i]+ws[i+1:])))/w
   if 0<t<a:ans.add(rest[:i]+(t,)+rest[i:])
 return sorted(ans)
cv=verts([Q(1,2)]*3+[m]*2,Q(1));dv=verts([Q(1)]*6,Q(1001759,500000))
assert len(cv)==40 and len(dv)==102
assert 2-3*a*a/2-2*a*a/(2-a*a)>0
assert 4*(2*a-1)/a**2<Q(1001759,500000)
V=[tuple(sorted((b,c))) for b,c in product(B,C)]
U=[tuple(sorted((8,j))) for j in B+D]
parts=[]
for ch,os,sigs,cols,vs in (
 (0,(517,769,773),(404,),U,cv),
 (0,(521,1537,1545),(788,900,916),V,dv),
 (3,(1545,),(773,789,901,917),V,dv),
):
 pp=[]
 for o,s in product(os,sigs):
  assert all((s>>i^s>>j)&1 for i,j in cols)
  ans=[check(s,ch,o,dict(zip(cols,v))) for v in vs]
  assert all(t is not None and t>0 for t in ans)
  pp+=ans
 parts.append((len(pp),min(pp)))
assert parts==[(120,Q(2169464031417355390598913,9564486376038979455250000)),(918,Q(200101375643143414103119,292756837017801769000000)),(408,Q(546751789530445189084,20129505562872471304271))]
print('singleton deletion bare checks and critical omissions verified', {k:len(v) for k,v in critical.items()})
print('exact cap patch forms and least pivots',parts)
