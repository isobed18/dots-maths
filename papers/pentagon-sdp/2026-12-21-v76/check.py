#!/usr/bin/env python3
"""Exact arithmetic for the E32 weak-coupling comparison and Schur obstruction."""
from fractions import Fraction as F

a, w = F(293, 500), F(127, 250)
ell = 4+a*w
assert a*ell < 4 and 7*a < ell < 8*a
T = 7*a*a+(ell-7*a)**2+w*w
assert T < 4
V = (4*a)**2+(ell-4*a)**2+w*w
G = 2*a*a+a*a*V/(2*(4-T))
D = 2*a*a+(a**4+a*a*w*w/2)/(4-T)
C = max(0, 2*a*a*w/(4-T)-(2-3*a)**2/2)
assert min(2-G,2-D)>0 and (2-G)*(2-D)>C*C
print('positive determinant margin:', (2-G)*(2-D)-C*C)

# Labels: A0, Aother(2), C, Fpair(2), Fother, Blive(2), Bext, D.
sizes = [1,2,1,2,1,2,1,1]
pairs = [(0,3),(0,4),(0,5),(1,5),(2,5),(0,6),(1,6),
         (2,6),(2,7),(3,7),(4,7)]
entries = [55430,5770,49953,58578,56481,58578,58578,
           58578,58578,58578,58578]
M = [[F(2,sizes[i]) if i==j else F(0) for j in range(8)] for i in range(8)]
for (i,j),num in zip(pairs,entries):
    w0=F(num,100000)
    assert 0<w0<2 and (2-w0)**2>2
    M[i][j]=M[j][i]=w0

def dot(x,y):
    return sum(u*v for u,v in zip(x,y))

def solve(A,b):
    n=len(b)
    X=[r[:]+[s] for r,s in zip(A,b)]
    for i in range(n):
        j=next(j for j in range(i,n) if X[j][i])
        X[i],X[j]=X[j],X[i]
        d=X[i][i]
        X[i]=[t/d for t in X[i]]
        for j in range(n):
            if j!=i and X[j][i]:
                f=X[j][i]
                X[j]=[v-f*u for u,v in zip(X[i],X[j])]
    return [r[-1] for r in X]

def positive(A):
    T=[r[:] for r in A]
    for i in range(len(T)):
        d=T[i][i]
        assert d>0
        for j in range(i+1,len(T)):
            for k in range(i+1,len(T)):
                T[j][k]-=T[j][i]*T[i][k]/d

P=[r[:6] for r in M[:6]]
positive(P)
q=solve(P,[F(1)]*6)
u,v=[[M[i][j] for i in range(6)] for j in (6,7)]
r,s=dot(q,u)-1,dot(q,v)-1
assert min(q)>0 and min(r,s)>0
assert sum(q)==F(7342157060985496967,2366172129624618683)
L=[s*x-r*y for x,y in zip(u,v)]
energy=2*(r*r+s*s)-dot(L,solve(P,L))
assert F(-102,10**6)<energy<F(-101,10**6)

# Two downward edits preserve q's pressures and give an SPD raw matrix.
u[0]-=r/q[0]
v[2]-=s/q[2]
assert min(u+v)>=0 and dot(q,u)==dot(q,v)==1
Ru,Rv=solve(P,u),solve(P,v)
d0,d1,cross=2-dot(u,Ru),2-dot(v,Rv),-dot(u,Rv)
assert d0>0 and d1>0 and d0*d1>cross**2
print('negative opposing energy:', energy)
print('two-entry repair Schur determinant:', d0*d1-cross**2)
