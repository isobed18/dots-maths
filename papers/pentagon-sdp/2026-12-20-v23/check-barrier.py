from fractions import Fraction as F
from itertools import combinations
m=11
R=tuple(range(4));C=R[1:];d,e=4,5;B=tuple(range(6,m+6));I=tuple(range(m+6))
edges={tuple(sorted(k))for k in [(i,j)for i in R for j in B]+[(i,d)for i in C]+[(d,e),(0,e)]}
b=F(29289,50000)
assert 0<b<2 and (2-b)**2>2
def mat(typ,eps):
 p,c,dd,ee,k=typ
 S=set(C[:c]+B[:k]+((0,)if p else())+((d,)if dd else())+((e,)if ee else()))
 W=[[F(2)if i==j else (b if (i in S)!=(j in S)else eps)if tuple(sorted((i,j)))in edges else F(0)for j in I]for i in I]
 return [[W[i][j]-W[i][-1]-W[-1][j]+W[-1][-1]for j in I[:-1]]for i in I[:-1]]
cols=[[F(i==0)for i in I],[F(i in C)for i in I],[F(i==d)for i in I],[F(i==e)for i in I]]
pairs=list(combinations(C,2))+list(combinations(B,2))
cols.extend([[F(i==a)-F(i==b)for i in I]for a,b in pairs])
Z=[[c[i]-c[-1]for c in cols]for i in I[:-1]]
def filt(A,X):
 n=len(A);T=[r[:]+v[:] for r,v in zip(A,X)];piv=[]
 for i in range(n):
  z=T[i][i];assert z
  piv.append(z)
  for j in range(i+1,n):
   v=T[j][i]/z
   if v:T[j]=[a-v*b for a,b in zip(T[j],T[i])]
 if not X[0]:return piv
 for i in range(n-1,-1,-1):
  v=T[i][i];T[i]=[t/v for t in T[i]]
  for j in range(i):
   v=T[j][i]
   if v:T[j]=[a-v*b for a,b in zip(T[j],T[i])]
 return piv,[r[n:]for r in T]
def shrink(A):
 P,Y=filt(A,Z)
 assert sum(z<0 for z in P)==1
 K=[[sum(r[i]*s[j]for r,s in zip(Z,Y))for j in range(4)]for i in range(4)]
 D=[sum(r[j]*s[j]for r,s in zip(Z,Y))for j in range(4,len(cols))]
 return K,sum(D[:3])/3,sum(D[3:])/len(D[3:])
for eps in (F(0),F(1,10**6)):
 L,C1,B1=shrink(mat((0,0,1,1,9),eps));R,C2,B2=shrink(mat((0,2,0,1,6),eps))
 P=filt([[F(17,20)*L[i][j]+F(3,20)*R[i][j]for j in range(4)]for i in range(4)],[[]for i in range(4)])
 print("pivots",list(map(float,P)))
 assert min(P)>F(1,8)

 CC=(17*C1+3*C2)/20
 BB=(17*B1+3*B2)/20
 assert CC>F(2,5) and BB>F(4,5)
 print("averaged contrast energies",float(CC),float(BB))
