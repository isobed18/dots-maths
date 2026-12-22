"""E16 q773 optimized residual split for weak live DF."""
from fractions import Fraction as F
a=F(293,500); R=5*a/2-1; x0=2*a-1
B=a/(1-a/2); c=B-a; B0=a*(2-2*a)/2-x0*B
e=F(1,30); T=a/(1-(a+e)/2); f=a/(1-e/2); k=T-a
cc=a*(2-a)/2-x0*T-k*R
fd=a*(2-a)/2-R*(f+T-a)
bd=B0-(k-F(2,7)*x0)*R
deriv=k-F(2,7)*(x0+k*R/c)
assert min(cc,fd,bd,deriv,c-F(2,7)*R)>0
print('q773 DF <= 1/30',cc,fd,bd,deriv)
