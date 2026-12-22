"""E16 q773: raw Schur pair signs and balanced four-charge wall."""
from fractions import Fraction as F
a=F(293,500); d=5*a-2
g=2-a*a/2; h=2-2*a*a-a*a/g
assert min(g,h,4-6*a*a)>0
pair=(4*a-6*a*a)/2-a**3/(2*g)*(1+(2*a*a+a*a/g)/h)
assert pair>0
b=F(481,500)
assert b*b>2*(a*a+(d-a)**2)
for p in (1,2,3):
 def f(s):
  B=b+2*a*(s-1); Ff=a*s; D=(a+a*a/2)*s
  L=(a*d+4*a*a*(s-1))/2+a*D/g
  return 2*(s*s/p+F(1,4-p))-B*B/2-Ff*Ff/2-D*D/g-L*L/h
 q2=(f(2)-2*f(1)+f(0))/2; q1=f(1)-f(0)-q2
 E=[F(1),F(31,20)]
 if q2>0 and E[0]<-q1/(2*q2)<E[1]:E.append(-q1/(2*q2))
 v=min(map(f,E))
 assert v>0
 print('q773 ratio wall',p,v)
print('q773 mixed inverse pair',pair)
AA=2*a*a+a**4/(4*g)+a*a/2+4*a**4/h
assert AA<2
for p in (1,2):
 def f(s):
  B=b+2*a*(s-1); D=a*s; P=(a*d+4*a*a*(s-1))/2
  L=P+a*D/g
  AC=P+a**3*s/(2*g)+2*a*a*L/h
  return 2*(s*s/p+F(1,3-p))-B*B/2-D*D/g-L*L/h-AC*AC/(2-AA)
 q2=(f(2)-2*f(1)+f(0))/2; q1=f(1)-f(0)-q2
 E=[F(1),F(7,5)]
 if q2>0 and E[0]<-q1/(2*q2)<E[1]:E.append(-q1/(2*q2))
 v=min(map(f,E)); assert v>0
 print('q773 exact A ratio wall',p,v)
