from fractions import Fraction as F
from itertools import product
m=11
a=F(29289,50000)
assert 0<a<2 and (2-a)**2>2
edges=list(product(range(6,m+6),range(4)))+[(4,c) for c in range(1,4)]+[(0,5),(4,5)]
u=[-8]+[-9]*3+[2,0]+[3]*m
v=[-5]+[1]*3+[-6,8]+[0]*m
assert sum(u)==sum(v)==0
def dot(x,y):
    return sum(a*b for a,b in zip(x,y))
def raw(x,y):
    return 2*dot(x,y)+a*sum(x[i]*y[j]+x[j]*y[i] for i,j in edges)
g11,g12,g22=dot(u,u),dot(u,v),dot(v,v)
h11,h12,h22=raw(u,u),raw(u,v),raw(v,v)
den=g11*g22-g12*g12
trace=(g22*h11+g11*h22-2*g12*h12)/den
assert den>0 and trace<-F(2,5)
print("Gram and unnormalized compression",g11,g12,g22,h11,h12,h22)
print("orthogonal compression trace",trace)
