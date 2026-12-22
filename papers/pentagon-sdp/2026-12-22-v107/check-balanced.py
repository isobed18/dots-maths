from fractions import Fraction as F
a=F(293,500); d=5*a-2; B=F(481,500)
assert a<d<2*a and B*B>2*(a*a+(d-a)**2)
lo,hi=F(1),F(8,5)
def H(s):
 return (B+2*a*(s-1))**2/2+a*a*(2*(s*s+1)+2*a*s)/(4-a*a)
def wall(s,p):return 2*(s*s/p+F(1,5-p))-H(s)
def pair(s):return (s+1)**2/3-H(s)
def check(f):
 c=f(F(0)); A=(f(F(2))-2*f(F(1))+c)/2; b=f(F(1))-A-c
 xx=[lo,hi]
 if A>0 and lo<-b/(2*A)<hi:xx.append(-b/(2*A))
 m=min(f(s)for s in xx);assert m>0;return m
print('wall margins',*[check(lambda s:wall(s,p))for p in range(1,5)])
print('pair margin',check(pair))
