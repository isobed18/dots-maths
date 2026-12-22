"""Exact arithmetic for two-sided pure-law transportation region and example."""
from fractions import Fraction as F
a=F(293,500)
assert (2-a)**2<2 and 4-5*a>0
margin=2-2*a*a-F(4,5)-a*a/(4-5*a)
assert margin>0
print('uniform n=0 lower PSD margin',margin)
u=F(14,25); p=1-u;D=2-u*u;d=u*u;t=p/D; k=p*t;mu=3+k;lam=1/mu
eps=F(1,100);dw=[-eps,eps,0,0];dc=[0,-eps,eps,0];w=[t+x for x in dw];c=[t+x for x in dc]
z0=(1-t*t)/2
Z=[[z0-t*(dw[i]+dc[j])/2+F(1,1000)*((i==0)-(i==1))*((j==2)-(j==3))for j in range(4)]for i in range(4)]
assert sum(w)==2*(p+d*t)==sum(c)
assert all(sum(Z[i])==2*(1-t*w[i]) for i in range(4))
assert all(sum(Z[i][j]for i in range(4))==2*(1-t*c[j]) for j in range(4))
W=[[v+F(1,1000)for v in row]for row in Z]
w0=[v+F(1,1000)for v in w];c0=[v+F(1,1000)for v in c]
assert all(0<=v and (2-v)**2>2 for v in [u]+w0+c0+sum(W,[]))
assert min(w0)<t and min(c0)<t
rs=[sum(W[i])-2*(1-t*w[i]) for i in range(4)]
cs=[sum(W[i][j]for i in range(4))-2*(1-t*c[j])for j in range(4)]
assert min(rs+cs)>0 and sum(rs)==sum(cs)
assert all(W[i][j]-rs[i]*cs[j]/sum(rs)==Z[i][j]for i in range(4)for j in range(4))
# Explicit fine raw comparator and two law checks; symmetric PSD by exact LDL
M=[[F(2)*(i==j) for j in range(12)]for i in range(12)]
R=[row[:] for row in M]
def setv(X,i,j,v):X[i][j]=X[j][i]=v
for i in range(4):
 for j in range(4):
  setv(M,i,j+4,W[i][j]);setv(R,i,j+4,Z[i][j])
 setv(M,i,11,w0[i]);setv(R,i,11,w[i])
 setv(M,i+4,8,c0[i]);setv(R,i+4,8,c[i])
for j in (9,10):
 for i in (8,11):setv(M,i,j,u);setv(R,i,j,u)
j=(1-t*u)/2
q=[F(1,2)]*4+[F(0)]*4+[t,j,j,F(0)]
x=[F(0)]*4+[F(1,2)]*4+[F(0),j,j,t]
dot=lambda a,b:sum(u*v for u,v in zip(a,b))
assert sum(q)==mu==sum(x)
assert all(dot(row,q)==1 and dot(row,x)==1 for row in R)
assert all(R[i][j]<=M[i][j]for i in range(12)for j in range(12))
assert all(M[i][k]==R[i][k] for law in(q,x)for i in range(12)for k in range(12)if law[i]and law[k])
K=[[v-lam for v in row]for row in R]
# PSD elimination with exact zero pivot; PSD iff zero pivot has zero row.
def psd(m):
 m=[r[:] for r in m]
 for i in range(len(m)):
  p=m[i][i]
  if p<0:return False
  if p==0:
   if any(m[i][k] for k in range(i+1,len(m))):return False
  else:
   for j in range(i+1,len(m)):
    for k in range(j,len(m)):
     m[j][k]=m[k][j]=m[j][k]-m[j][i]*m[i][k]/p
 return True
assert psd(R) and psd(K)
print('example lambda',lam,'PB and AQ min',min(c0),min(w0),'old uniform threshold',t)
print('Exact fine raw and centered PSD, both contacts and all pair bounds PASS')
