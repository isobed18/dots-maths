#!/usr/bin/env python3
"""Exact replay of the 13-site sparse ordinary comparison theorem."""
from fractions import Fraction as F
from itertools import combinations
a=F(29289,50000); x=F(14,25); z=F(448711,956000)
lam=F(478,1681)
sizes=(3,3,1,1,1,4)
names=(0,)*3+(1,)*3+(2,3,4)+(5,)*4
edges={(0,3):x,(0,4):x,(1,4):a,(1,5):z,(2,4):a,(2,5):a,(3,5):a}
def pair(a,b): return tuple(sorted((a,b)))
def M(i,j):return F(2) if i==j else edges.get(pair(names[i],names[j]),F(0))
N=len(names)
K=[[M(i,j)-lam for j in range(N)] for i in range(N)]
L={(0,1),(0,2),(0,5),(1,2),(1,3),(2,3),(3,4),(4,5)}
long={(i,j) for i,j in combinations(range(N),2) if names[i]==names[j] or pair(names[i],names[j]) in L}
paid={(i,j) for i,j in combinations(range(N),2) if pair(names[i],names[j]) in {(0,4),(1,5)}}
assert len(long)==48 and len(paid)==15 and not long&paid
def dot(x,y):return sum(a*b for a,b in zip(x,y))
def solve(A,b):
 rows=[list(a)+[v] for a,v in zip(A,b)]; n=len(b)
 for j in range(n):
  r=next((i for i in range(j,n) if rows[i][j]),None)
  if r is None:return None
  rows[r],rows[j]=rows[j],rows[r]
  p=rows[j][j]; rows[j]=[a/p for a in rows[j]]
  for i in range(n):
   if i!=j and rows[i][j]:
    k=rows[i][j]; rows[i]=[a-k*b for a,b in zip(rows[i],rows[j])]
 return [r[-1] for r in rows]
def psd(A):
 A=[r[:] for r in A]; piv=[]
 for i in range(len(A)):
  p=A[i][i]; piv.append(p); assert p>=0
  if not p:
   assert all(not A[j][i] for j in range(i+1,len(A)))
   continue
  for j in range(i+1,len(A)):
   for k in range(i+1,len(A)):
    A[j][k]-=A[j][i]*A[i][k]/p
 return piv
def check(G,freed):
 assert all(G[i][i]==K[i][i] for i in range(N))
 assert all(G[i][j]<=K[i][j] for i,j in (long|paid)-{pair(*freed)})
 assert G[freed[0]][freed[1]]>K[freed[0]][freed[1]]
 return psd(G)

Coarse=[[F(2,sizes[i]) if i==j else edges.get(pair(i,j),F(0)) for j in range(6)] for i in range(6)]
assert x<a and z<a and (2-a)**2>2
values=[]
for n in range(1,7):
 for I in combinations(range(6),n):
  vec=solve([[Coarse[i][j] for j in I]+[-F(1)] for i in I]+[[F(1)]*n+[F(0)]],[F(0)]*n+[F(1)])
  if vec and min(vec[:-1])>0 and all(dot([Coarse[i][j] for j in I],vec[:-1])>=vec[-1] for i in range(6)):
   values.append(vec[-1])
assert min(values)==lam
beta=F(25,239); j=F(675,478)
u=[j,F(3,2),F(1,2),beta,0,0]; r=[j,0,0,0,beta,2]
v=[-3,-3,0,F(1,6),1,0]; s=[(300/beta)*ri+(i==1) for i,ri in enumerate(r)]
D=[[v[i]*v[j_]+u[i]*u[j_]/(2*j*beta)+s[i]*s[j_]/100 for j_ in range(6)] for i in range(6)]
W=[[D[names[i]][names[j_]]/(sizes[names[i]]*sizes[names[j_]]) for j_ in range(N)] for i in range(N)]
assert min(min(row) for row in W)>=0 and psd(W)
assert {(i,j) for i,j in combinations(range(N),2) if W[i][j]}==long|paid
assert all(not W[i][j] for i,j in combinations(range(N),2) if (i,j) not in long|paid)
obj=sum(W[i][j]*K[i][j] for i in range(N) for j in range(N))
assert obj==-F(6860843,378225000)
print("sparse rank <=3 pairing",obj)

# Free one selected I-B cap. Build the residual after pivoting J.
g=F(239,482); U=F(4,25); V=F(1,2)-g; c=g*U/V
d=3*x*x/2; h=-(d+g*U*U)/(c*c); t=2*h-(z-g); delta=t-(z-g)
# Residual first eight sites A^4, B^4.
theta=[t,z-g,z-g,t]
AB=[[theta[i]+(delta*(3 if j==0 else -1) if i==0 else 0) for j in range(4)] for i in range(4)]
H=[[2*(i==j)-g for j in range(4)] for i in range(4)]
A=[H[i]+AB[i] for i in range(4)]+[[AB[j][i] for j in range(4)]+H[i] for i in range(4)]
ic=psd([[H[i][j]-theta[i]*theta[j]/V-(6*delta*delta if i==j==0 else 0) for j in range(4)] for i in range(4)]); assert min(ic)>0; print("IB residual pivots", tuple(round(float(p),6) for p in ic))
# Extend using P=-c Amean and Q=-c Bmean.
aidx=(3,4,5,6,9,10,11,12)
rows=[[F(i==j) for j in range(8)] for i in range(8)]+[[-c/4]*4+[F(0)]*4,[F(0)]*4+[-c/4]*4]
ids=aidx+(7,8)
G=[r[:] for r in K]
for i,w in zip(ids,rows):
 for j,y in zip(ids,rows):
  G[i][j]=sum(w[k]*A[k][m]*y[m] for k in range(8) for m in range(8))+3*K[0][i]*K[0][j]/(2-3*lam)
assert all(G[i][j]==K[i][j] for i,j in long)
assert all(G[i][j]<=K[i][j] for i,j in combinations(range(N),2) if (i,j)!=(3,9))
piv=check(G,(3,9))
print("one I-B cap removed; exact long matches",sum(p>0 for p in piv))

# Free one J-Q cap, analytically and preserving all long equalities.
theta0=z-g
mean=6*V*theta0/(1+6*V)
theta=[theta0]*3+[4*mean-3*theta0]
assert 6*theta0*theta0/(1+6*V)<V
A=[H[i]+[theta[i]]*4 for i in range(4)]+[theta+H[i] for i in range(4)]
new_x=[x]*3;new_y=[F(22,25),x,x]
assert sum(new_y)==2
R=[[F(0)]*10 for _ in range(10)]
for i in range(8):
 for j in range(8):
  R[i][j]=A[i][j]
tq=F(7,239)
for i in range(8):
 R[8][i]=R[i][8]=-c*sum(A[a][i] for a in range(4))/4
 R[9][i]=R[i][9]=tq if i<4 else F(0)
R[8][8]=c*c*V;R[9][9]=F(812,625);R[8][9]=R[9][8]=-c*tq
S=[[H[i][j]-theta[i]*theta[j]/V for j in range(4)] for i in range(4)]
qcost=dot([tq]*4,solve(S,[tq]*4))
assert R[9][9]-qcost==F(25203706463981989223,41862763590763236875)>0
G=[r[:] for r in K]
for i in range(3):
 G[i][7]=G[7][i]=new_x[i]-lam
 G[i][8]=G[8][i]=new_y[i]-lam
Ainv=lambda i,j:F(i==j,2)+lam/(2*(2-3*lam))
for q,i in enumerate(ids):
 for r,j in enumerate(ids):
  G[i][j]=R[q][r]+sum(G[a][i]*Ainv(a,b)*G[b][j] for a in range(3) for b in range(3))
assert all(G[i][j]==K[i][j] for i,j in long)
assert all(G[i][j]<=K[i][j] for i,j in combinations(range(N),2) if (i,j)!=(0,8))
piv=check(G,(0,8)); assert sum(p>0 for p in piv)==12
print("one J-Q cap removed; exact long matches and all other short caps",sum(p>0 for p in piv))

# A second rank-three dual also drops the three I-P long constraints.
j=F(675,478); r=[j,0,0,0,beta,2]
v=[-2*j,-3,0,F(1,8),1,0]
T=[(i==1)+3000*r[i]/beta for i in range(6)]
D=[[v[i]*v[j]+u[i]*u[j]/(4*beta)+T[i]*T[j]*F(1,1000) for j in range(6)] for i in range(6)]
W=[[D[names[i]][names[j]]/(sizes[names[i]]*sizes[names[j]]) for j in range(N)] for i in range(N)]
assert min(min(row) for row in W)>=0 and psd(W)
assert {(i,j) for i,j in combinations(range(N),2) if W[i][j]}==(long|paid)-{(i,7) for i in (3,4,5)}
assert sum(W[i][j]*K[i][j] for i in range(N) for j in range(N))==-F(48986274227,14403060150000)
print("three long caps also uncharged, 60 nonzero off-diagonal pair weights")
ind=(0,1,2,3,4,5,8,9,10,11,12)
Rsub=[[K[i][j] for j in ind] for i in ind]
assert min(psd(Rsub))==0
assert 1/lam-F(3,2)>2
print("independent J append permits the smaller support comparison")

# The eleven additional deletion-orbit repairs, and explicit PQ repair.
# Lump tuples: (original group, fine member labels). Split deleted endpoints first.
DATA=[
((0,1),(0,2,5,6,7,8,9,10,11,12,13,14,15,18,19,20,21,22,27),(22837937,-22608819,-126446492,27288442,-30911985,-8739111)),
((0,2),(0,1,4,5,6,7,9,10,11,13,14,20),(21950461,-38410011,-35809642,-55039377,-4312929,-88595588,-1655523)),
((0,4),(0,1,2,3,5,6,7,8,10,11,12,14,15),(27513109,-25186565,-20575783,-66495585,-19272374,-29570355)),
((0,5),(0,1,2,3,7,8,9,10,11,12,13,14,17,18,25,26,27),(-9096174,-15824457,-25296350,-28629417,26034221,-69892228,2124294,-5381917)),
((1,2),(0,1,4,5,6,9,10,13,14,20),(75615969,-34321433,-28435950,-36139517,-29168974,-65279251,23492038,-47727274,-11495908)),
((1,5),(0,1,2,3,4,5,6,7,8,9,13,14,15,16,17,18,22,25,26,27),(8645571,28496915,-13108604)),
((2,3),(0,3,4,7,8,14),(-28683073,-44610880,70176373,-170363115,29154563,-81512398,-8155586)),
((4,5),(0,1,2,4,5,6,7,9,10,11,20),(-12863895,-24878316,-68694523,-8607956,-22828056,-1426317,-28437521)),
((0,0),(1,5,6,7,11,12,16,17,27),(163807900,-29099181,-28651344,27001379,-29107160,-28622847,26993194,-28966072,-28467472,27105752,-29013109,-28835746,-21467499,13262877,-28461855,-11861303,12021191,-37997051,-5950325)),
((1,1),(0,1,2,3,5,6,8,9,11,12,13,16,17,18,20,21,22,25,27),(153128505,-28437114,-28435472,-28437170,-28437561,27494655,-9544475)),
((5,5),(0,1,2,4,5,6,7,8,10,11,12,13,15,16,17,26,27),(-19120170,-9312104,-53382625,-28660053,-28666836,-28445842,154262471))]
def completion(orbit,tight,digits):
    loose=[]
    parts=[]
    orig=[]
    for G in range(6):
        fine=[i for i in range(N) if names[i]==G]
        for _ in range(orbit.count(G)):
            e=fine.pop(0); loose.append(e); parts.append([e]); orig.append(G)
        if fine: parts.append(fine); orig.append(G)
    nl=len(parts); keys=list(combinations(range(nl),2)); kn=len(keys)
    S=[F(2,len(S))-lam for S in parts]
    B={(i,j):edges.get(pair(orig[i],orig[j]),F(0))-lam for i,j in keys}
    equations=[]
    for law in ([j,F(3,2),F(1,2),beta,0,0],[j,0,0,0,beta,2]):
        if all(law[k]>0 for k in orbit):continue
        w=[F(law[orig[i]])*len(parts[i])/sizes[orig[i]] for i in range(nl)]
        for a in range(nl):
            equations.append([(w[h] if i==a else w[i] if h==a else F(0)) for i,h in keys]+[-S[a]*w[a]])
    for q in tight:
        equations.append([F(k==q) for k in range(kn)]+[B[keys[q]]])
    piv=[]
    for p in range(kn):
        n=len(piv); idx=next((i for i in range(n,len(equations)) if equations[i][p]),None)
        if idx is None:continue
        equations[n],equations[idx]=equations[idx],equations[n]
        row=equations[n]; d=row[p]; row[:]=[x/d for x in row]
        for i,other in enumerate(equations):
            if i!=n and other[p]:
                c=other[p];other[:]=[x-c*y for x,y in zip(other,row)]
        piv.append(p)
    assert all(not any(a) for a in equations[len(piv):])
    free=[i for i in range(kn) if i not in piv];assert len(free)==len(digits)
    x=[F(0)]*kn
    for i,z in zip(free,digits):x[i]=F(z,10**8)
    for i,p in enumerate(piv):
        row=equations[i];x[p]=row[-1]-sum(row[k]*x[k] for k in free)
    raw=dict(zip(keys,x))
    finepart={i:k for k,L in enumerate(parts) for i in L}
    G=[[K[i][i] if i==h else -lam if finepart[i]==finepart[h] else raw[pair(finepart[i],finepart[h])] for h in range(N)] for i in range(N)]
    omitted=pair(*loose)
    assert all(G[i][h]<=K[i][h] for i,h in combinations(range(N),2) if (i,h)!=omitted)
    pp=psd(G);assert len(pp)==N
    return sum(a>0 for a in pp)
# PQ is repaired by gluing over J+I, equivalently by these four raw edits.
C={(2,4):-F(17176213,12350000),(2,5):F(565867,988000),
 (3,4):F(19132787,77187500),(3,5):F(565867,6175000)}
G=[[C[pair(names[i],names[h])]-lam if pair(names[i],names[h]) in C else K[i][h] for h in range(N)] for i in range(N)]
assert all(G[i][h]<=K[i][h] for i,h in combinations(range(N),2) if (i,h)!=(7,8))
assert len(psd(G))==N
repaired={orbit for orbit,*_ in DATA}|{(3,4)}
assert repaired=={pair(names[i],names[h]) for i,h in long|paid if (i,h) not in {(3,7),(4,7),(5,7)}}
for orbit,tight,digits in DATA:print("deletion orbit",orbit,"rank",completion(orbit,tight,digits))
assert sum(pair(names[i],names[h]) in repaired for i,h in combinations(range(N),2))==60
print("unique 60-pair core: all twelve deletion orbits verified at full fine order")

