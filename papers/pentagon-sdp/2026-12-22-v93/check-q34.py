from runpy import run_path
from pathlib import Path
from collections import Counter
from itertools import combinations,product
from fractions import Fraction as F
z=run_path(str(Path(__file__).with_name('order-base.py')));G,agg,signs,ori,supp=z['main'](16);I=z['I'];FULL=z['FULL'];bits=z['bits'];wall=z['wall'];pd=z['pd'];solve=z['solve'];A=1;B=226;C=1796;D=8;Ff=16;a=F(293,500)
E=[(i,j)for i in I for j in I if i<j and G[i]>>j&1]
def matrix(m,x,q):
 M=[[1000*(i==j) for j in I]for i in I]
 def f(i,j,o):return (o>>i&1) and not(o>>j&1) and (G[i]&~o).bit_count()==4
 for i,j in E:M[i][j]=M[j][i]=293 if (m>>i^m>>j)&1 else 121 if any(f(i,j,o)or f(j,i,o)for o in (x,q))else 0
 return M
def profile(o):return tuple((o&g).bit_count()for g in (A,B,C,D,Ff))
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def tangent(row,I):return [F(row[i]-row[I[-1]])for i in I[:-1]]
def minquad(H,L,rows):
 n=len(L);best=None
 for k in range(len(rows)+1):
  for active in combinations(rows,k):
   W=[L,*active];M=[list(H[i])+[-w[i]for w in W]for i in range(n)];M.extend([list(w)+[0]*len(W)for w in W])
   try:s=solve(M,[0]*n+[1]+[0]*k)
   except StopIteration:continue
   s=s[:n]
   if any(dot(r,s)<0 for r in rows):continue
   v=sum(x*dot(r,s)for r,x in zip(H,s));best=v if best is None else min(v,best)
 return best
q=34;Y=(B|D)&~q
# Full terminal q34 atlas; all its rising-A modes and common C nonincrease.
fullchart=[]
for x in supp:
 p=x&~q; n=q&~x; cm=x&q; L=bits(FULL^cm)
 for m in ori:
  if m&p!=p or m&n or m&cm:continue
  if not all(k&~cm&(m if s>0 else m^FULL)for k,s in zip(agg,signs)):continue
  if not pd(wall(matrix(m,x,q),(L,))):fullchart.append((x,m))
assert len(fullchart)==122
assert all(not(m&C) for x,m in fullchart)
assert sum(bool(m&A)for x,m in fullchart)==70
assert {m for x,m in fullchart if m&A}=={201,217}
assert all(m&D for x,m in fullchart if m&A)
for mark in (0,):
 stats=Counter();surv=[];minimum=None
 for x in supp:
  if not x&Y:continue
  if x.bit_count()==2 and x&(2|1<<mark):continue
  p=x&~q;n=q&~x;cm=x&q;live=FULL^cm;L=bits(live)
  for m in ori:
   if m&p!=p or m&n or m&cm:continue
   if not all(k&~cm&(m if s>0 else m^FULL)for k,s in zip(agg,signs)):continue
   if not m&A or m&Ff:continue
   M=matrix(m,x,q);H=wall(M,(L,));
   if pd(H):continue
   stats['charts']+=1
   banks={G[i]&~x for i in bits(x&Y)}
   if any((j&m)==j for j in banks):stats['componentwise']+=1;continue
   U=bits(live&B);V=bits(live&~B)
   if not U or not V or not pd(wall(M,(U,V))):M=matrix(m,0,0);H=wall(M,(L,))
   assert pd(wall(M,(U,V)))
   bform=tangent([int(B>>i&1)for i in I],L)
   cells=[]
   # Marked B must lower pressure (positive q-x pressure difference); q omitted B1, genuine contact bank A+C.
   J0=G[1]&~q; cap0=J0.bit_count()*a-2
   cells.append([tangent([a*(J0>>i&1)-cap0*(i==j)for i in I],L)for j in bits(J0)]+[tangent([a*(J0>>i&1)for i in I],L)])
   for J in banks:
    cap=J.bit_count()*a-2
    cells.append([tangent([cap*(i==j)-a*(J>>i&1)for i in I],L)for j in bits(J)]+[tangent([-a*(J>>i&1)for i in I],L)])
   feasible=False
   for rows in product(*cells):
    v=minquad(H,bform,rows)
    if v is not None:
     stats['feasible donor systems']+=1
     minimum=v if minimum is None else min(minimum,v)
     if v<=0:feasible=True;break
   if feasible:stats['open']+=1;surv.append((x,m))
   else:stats['pressure']+=1
 assert stats['charts']==26 and stats['pressure']==26 and stats['feasible donor systems']==3384 and not surv
 assert minimum==F(296428100031033173,1395555611858171)>0
 print('q34 mark',mark,stats,'exact minimum',minimum,'all live bridge omissions excluded',flush=True)
