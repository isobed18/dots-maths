"""True q773 law with a negative raw residual wall, but ordinary comparison."""
from fractions import Fraction as F
k=F(117,200); g=2-k*k; d=(1-k)/g; f=(1-k*d)/2
q=[F(1,2)]*4+[d,f,f]; Q=sum(q)
dot=lambda x,y:sum(u*v for u,v in zip(x,y))
def G(x,y):
 u=x[4]-k*(x[5]+x[6])/2; v=y[4]-k*(y[5]+y[6])/2
 return (sum(x[i]*y[i]for i in (0,1,2,3,5,6)))/2+u*v/g
E=[2*(1-k*d)-2*k,k,k,F(0),k,F(0),F(0)]
A=[k]*4+[F(0),k,F(0)]
rA=dot(A,q)-1; s=F(1,100); rC=s*rA
C=[F(x,10**6)for x in (501157,533986,545312,0)]+[k,F(0),F(0)]
C[3]=2*(1+rC-k*d)-sum(C[:3])
AA=[F(x,10**6)for x in (507984,508863,460932,574525,0,569978,-17278)]
AA[4]=(1-dot(AA,q))/d
CC=C[:];CC[4]-=rC/d
assert 0<rA and all(0<=x<=k for v in (E,A,C) for x in v) and (2-k)**2>2
assert dot(E,q)==dot(AA,q)==dot(CC,q)==1 and dot(C,q)==1+rC
assert all(x<=y for u,v in ((AA,A),(CC,C)) for x,y in zip(u,v))
p=1-G(E,E);assert p>0
GE=lambda u,v:G(u,v)+G(E,u)*G(E,v)/p
det=(2-GE(AA,AA))*(2-GE(CC,CC))-GE(AA,CC)**2
assert min(2-GE(AA,AA),2-GE(CC,CC),det)>0
y=[u-s*v for u,v in zip(C,A)]
wall=2*(1+s*s)-GE(y,y)
assert det>F(3,100000) and wall<-F(9,1000)
assert 2*d+2*k*f==2*f+k*d==1
print('q773 method counterexample',rA,rC,'exact axes pivot',p)
print('strict calibrated determinant > 3/100000; raw residual wall < -9/1000')

basis=[[F(i==j)/q[j]for i in range(7)]for j in range(7)]
nu=[GE(CC,b) for b in basis]
gap=nu[4]-max(nu[:4]+nu[5:])
slack=2-GE(CC,CC)
assert gap>0 and 0<slack<2*rC*gap/100
# Any common debit has positive calibrated exact-C pairing.
eta=G(E,C)-rC*max(G(E,b)for b in basis)
assert eta>0
# If 99% of pressure debit is on D, A already fails the singleton Schur test.
Dmin=rA*F(99,100)/d+k*k/2-k*rA/(200*f)
assert Dmin>0 and Dmin*Dmin/g>2
print('no common debit yields COP: C forces >99% on D; A then fails singleton')
assert gap>2 and eta>F(1,2) and Dmin*Dmin/g-2>F(1,100)
print('rational margins: C donor gap >2, mixed exact-C >1/2, A singleton < -1/100')
